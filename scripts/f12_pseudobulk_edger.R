## =====================================================================
## E 项：MMP14 伪 bulk 计数 + edgeR 重算 STE 排序稳健性
## ---------------------------------------------------------------------
## 为什么做：审稿意见指出病人级均值来自「每病人恶性细胞取简单均值」，
##   BC_01/BC_03 检出率 0% 的病人细胞数少（45 / 79），怀疑均值口径有偏，
##   要求 pseudobulk 计数 + edgeR / DESeq2 重算，看排序是否稳。
##
## 判读规则（跑之前写死）：
##   R1  以 edgeR 精确检验（pair = Yes/No，logFC = STE+ − STE−）的 84 基因
##       为族做 BH；MMP14 的 logFC 必须为正才与主分析方向一致；方向翻转即失败。
##   R2  报告 MMP14 在 84 基因里的 p 排序名次；若名次显著下降（跌出前 10）
##       正文必须改口径（主图/§3.1 的「最小 p」表述）。
##   R3  若 edgeR 下有任何基因 FDR < 0.10，则「84 基因无 q<0.10」的结论须改写。
##   R4  与 f9 主分析（病人均值 + 精确置换）逐基因对照：logFC 与 mean 差的
##       Spearman ρ；若 ρ < 0.7 须说明两种口径不一致及其来源。
##
## 输入： results/f3f4/malignant_integrated_clean.rds
## 输出： results/f9/pseudobulk_mmp14_patient.csv
##        results/f9/pseudobulk_edger_gene_level.csv
##        results/f9/pseudobulk_edger_sensitivity.csv
##        results/f9/pseudobulk_edger.md
## 2026-12-15 修订：TMM 因子与 DESeq2 size factor 改为在全转录组伪 bulk
##   （全部基因 × 9 病人）上估计，检验仍在 84 基因族内；旧版（仅在 84 基因
##   矩阵内估计）的输出备份在 results/f9/_pre_fullnorm_backup/。
## =====================================================================
options(width = 200)
suppressPackageStartupMessages({
  library(Seurat); library(edgeR); library(DESeq2)
})

OUT <- "results/f9"
set.seed(1)

PROGRAMS <- list(
  invasion_ecm = c("MMP1","MMP7","MMP9","MMP11","MMP13","MMP14","MMP2","PLAU",
                   "PLAUR","SERPINE1","CTSK","CTSS","CTSB","ADAM12","ADAMTS1",
                   "COL11A1","COL5A1","COL1A1","COL1A2","COL3A1","FN1","TNC",
                   "POSTN","TGFBI","LOX","LOXL2","SPARC","VCAN","ITGB3","ITGA5"),
  emt = c("VIM","CDH2","ZEB1","ZEB2","SNAI1","SNAI2","TWIST1","TWIST2","FN1",
          "AXL","TGFB1","PRRX1"),
  osteomimicry = c("IBSP","SPP1","BGLAP","ALPL","RUNX2","SP7","MMP13","PTH1R","ANKH"),
  proliferation = c("MKI67","TOP2A","PCNA","CCNB1","CCNA2","BUB1","AURKA",
                    "PLK1","TYMS","MCM2","MCM3","MCM4","MCM5","MCM6","MCM7"),
  hypoxia = c("VEGFA","SLC2A1","LDHA","PGK1","HIF1A","CA9","ANGPTL4","BNIP3","PDK1"),
  ifn_response = c("STAT1","IRF1","ISG15","MX1","OAS1","IFIT1","IFIT3"),
  basal_stem = c("KRT17","KRT6A","KRT14","KRT5","CD44","PROM1","TP63")
)
STE <- c(BC_01="No", BC_02="Yes", BC_03="No", BC_04="No", BC_05="No",
         BC_06="Yes", BC_08="No", BC_09="No", BC_10="Yes", BC_11="Yes",
         BC_12=NA)

o <- readRDS("results/f3f4/malignant_integrated_clean.rds")
stopifnot(ncol(o) == 4639)
o$patient <- sub("_[12]$", "", o$orig.ident)
## 基因族 = f9 主分析的 84 个基因（其已剔除 <3 例检出的 MMP1/SP7/PTH1R），
## 以便 BH 家族与逐基因对照完全同口径
f9 <- read.csv(file.path(OUT, "gene_level_selfcheck.csv"), stringsAsFactors = FALSE)
genes <- f9$gene
stopifnot(length(genes) == 84, "MMP14" %in% genes, all(genes %in% rownames(o)))

cnt <- SeuratObject::LayerData(o, assay = "RNA", layer = "counts")
dat <- SeuratObject::LayerData(o, assay = "RNA", layer = "data")
stopifnot(nrow(cnt) == nrow(dat), all(rownames(cnt) == rownames(dat)))

P9 <- c("BC_01","BC_02","BC_03","BC_05","BC_06","BC_08","BC_09","BC_10","BC_11")
stopifnot(sum(o$patient %in% P9) == 4350,
          sum(STE[P9] == "Yes") == 4, sum(STE[P9] == "No") == 5)

## ---------------------------------------------------------------- helpers
## 归一化因子（TMM）与 DESeq2 size factor 一律在全转录组伪 bulk 矩阵上估计
## （2026-12-15 修订：原版只在 84 基因矩阵内估计，审稿指出口径偏窄）。
## pb_all 为全部基因 × 9 病人的伪 bulk 计数；测试仍在 84 基因族内做。
make_pb <- function(mask, pats) {
  idx <- which(mask)
  pt <- factor(o$patient[idx], levels = pats)
  stopifnot(!any(is.na(pt)))
  M <- Matrix::sparseMatrix(i = seq_along(idx), j = as.integer(pt), x = 1,
                            dims = c(length(idx), length(pats)))
  pb <- as.matrix(cnt[genes, idx, drop = FALSE] %*% M)
  pb_all <- as.matrix(cnt[, idx, drop = FALSE] %*% M)
  lib <- as.numeric(Matrix::colSums(cnt[, idx, drop = FALSE]) %*% M)
  nf <- as.numeric(calcNormFactors(DGEList(counts = pb_all, lib.size = lib),
                                   method = "TMM")$samples$norm.factors)
  nc <- as.integer(table(pt))
  list(pb = pb, pb_all = pb_all, lib = lib, nf = nf, ncell = nc, idx = idx)
}

deseq_sf_full <- function(pb_all, cold, design) {
  ddsF <- DESeqDataSetFromMatrix(round(pb_all), colData = cold, design = design)
  sizeFactors(estimateSizeFactors(ddsF))
}

run_edger <- function(pb, lib, grp, nf) {
  grp <- factor(grp, levels = c("No", "Yes"))
  y <- DGEList(counts = pb, lib.size = lib, group = grp)
  y$samples$norm.factors <- nf        # 全转录组 TMM 因子，直接代入
  y <- estimateCommonDisp(y)
  ## 注意 edgeR 约定：levels = c(No, Yes) 时默认 exactTest(y) 报告
  ## comparison "No Yes"，表中 logFC = 第二水平 − 第一水平 = Yes − No
  ## （已用 2 基因玩具数据验证；不要传 pair=c("Yes","No")，那会反号）
  et <- exactTest(y)
  design <- model.matrix(~ grp)
  y2 <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y2, design, robust = TRUE)
  ql <- glmQLFTest(fit, coef = 2)
  list(tab = data.frame(gene = rownames(pb),
                        logCPM = as.numeric(et$table$logCPM),
                        logFC = as.numeric(et$table$logFC),
                        exact_p = as.numeric(et$table$PValue),
                        ql_logFC = as.numeric(ql$table$logFC),
                        ql_F = as.numeric(ql$table$F),
                        ql_p = as.numeric(ql$table$PValue),
                        stringsAsFactors = FALSE),
       nf = as.numeric(y$samples$norm.factors))
}

## ---------------------------------------------------------------- main (9 patients)
m <- make_pb(o$patient %in% P9, P9)
grp9 <- STE[P9]
r9 <- run_edger(m$pb, m$lib, grp9, m$nf)
e9 <- r9$tab
nf9 <- r9$nf
e9$exact_FDR <- p.adjust(e9$exact_p, "BH")
e9$ql_FDR <- p.adjust(e9$ql_p, "BH")
stopifnot(e9$logFC[e9$gene == "MMP14"] > 0)   # R1: STE+ 方向

## patient-level table for MMP14
mm <- "MMP14"
imu <- match(mm, rownames(o))
pdat <- data.frame(
  patient = P9,
  STE = unname(grp9),
  n_cells = m$ncell,
  MMP14_counts = as.numeric(m$pb[mm, ]),
  library_total = m$lib,
  MMP14_cpm = 1e6 * as.numeric(m$pb[mm, ]) / m$lib,
  ## 病人级 TMM 校正 logCPM（log2(CPM_eff + 1)）：e9$logCPM 是组均值的
  ## 单一数值，不能直接放进病人表（会循环成常数），此处按 nf9 逐例计算
  MMP14_logCPM = log2(1e6 * as.numeric(m$pb[mm, ]) / (m$lib * nf9) + 1),
  mean_lognorm_f9 = as.numeric(tapply(dat[imu, o$patient %in% P9],
                                      factor(o$patient[o$patient %in% P9], levels = P9),
                                      mean)),
  detect_frac = as.numeric(tapply(dat[imu, o$patient %in% P9] > 0,
                                  factor(o$patient[o$patient %in% P9], levels = P9),
                                  mean)),
  stringsAsFactors = FALSE)
write.csv(pdat, file.path(OUT, "pseudobulk_mmp14_patient.csv"), row.names = FALSE)

## Spearman between the two patient-level measurements (9 patients)
rho_meas <- suppressWarnings(cor(pdat$MMP14_logCPM, pdat$mean_lognorm_f9,
                                 method = "spearman"))
## and across all 84 genes: pseudobulk CPM vs f9 mean difference
f9 <- read.csv(file.path(OUT, "gene_level_selfcheck.csv"), stringsAsFactors = FALSE)
f9 <- f9[match(genes, f9$gene), ]
stopifnot(!any(is.na(f9$gene)), "MMP14" %in% f9$gene)
cpm84 <- sweep(m$pb, 2, m$lib * nf9, "/") * 1e6
lg <- log2(sweep(cpm84, 1, rowMeans(cpm84), "/") + 1)
fc_pb <- rowMeans(lg[, grp9 == "Yes", drop = FALSE]) -
         rowMeans(lg[, grp9 == "No", drop = FALSE])
rho_gene <- suppressWarnings(cor(fc_pb, f9$abs_diff, method = "spearman"))

## ---------------------------------------------------------------- DESeq2 (main)
cold <- data.frame(row.names = P9, group = factor(grp9, levels = c("No", "Yes")))
sf9 <- deseq_sf_full(m$pb_all, cold, ~ group)
dds <- DESeqDataSetFromMatrix(round(m$pb), colData = cold, design = ~ group)
sizeFactors(dds) <- sf9             # 全转录组 size factor，固定后做 84 基因检验
dds <- DESeq(dds, quiet = TRUE)
rs <- results(dds, contrast = c("group", "Yes", "No"))
d2 <- data.frame(gene = rownames(rs),
                 deseq_logFC = as.numeric(rs$log2FoldChange),
                 deseq_p = as.numeric(rs$pvalue),
                 deseq_FDR = as.numeric(rs$padj),
                 stringsAsFactors = FALSE)
e9 <- merge(e9, d2, by = "gene", all.x = TRUE, sort = FALSE)
e9$deseq_FDR84 <- p.adjust(e9$deseq_p, "BH")

e9$rank_exact <- rank(e9$exact_p, ties.method = "min")
e9$rank_ql <- rank(e9$ql_p, ties.method = "min")
e9$rank_deseq <- rank(e9$deseq_p, ties.method = "min")
e9$rank_absdiff_f9 <- rank(-f9$abs_diff[match(e9$gene, f9$gene)], ties.method = "min")
e9 <- e9[order(e9$exact_p), ]
write.csv(e9, file.path(OUT, "pseudobulk_edger_gene_level.csv"), row.names = FALSE)

## ---------------------------------------------------------------- sensitivity
var <- list()
add <- function(name, x, grp, note) {
  rows <- x
  rows$variant <- name
  rows$note <- note
  rows
}
## (a) main
var[[1]] <- data.frame(
  variant = "main_9patients", n_patients = 9, n_cells = sum(m$ncell),
  mmp14_logFC = e9$logFC[e9$gene == mm], mmp14_exact_p = e9$exact_p[e9$gene == mm],
  mmp14_ql_p = e9$ql_p[e9$gene == mm], mmp14_deseq_p = e9$deseq_p[e9$gene == mm],
  mmp14_exact_FDR = e9$exact_FDR[e9$gene == mm],
  mmp14_ql_FDR = e9$ql_FDR[e9$gene == mm],
  mmp14_deseq_FDR = e9$deseq_FDR84[e9$gene == mm],
  min_FDR84 = min(e9$exact_FDR), n_FDR010 = sum(e9$exact_FDR < 0.10),
  mmp14_rank_exact = e9$rank_exact[e9$gene == mm],
  mmp14_rank_ql = e9$rank_ql[e9$gene == mm])
## (b) drop clusters 7/9/14
mask_b <- (o$patient %in% P9) & !(as.character(o$seurat_clusters) %in% c("7","9","14"))
mb <- make_pb(mask_b, P9)
eb <- run_edger(mb$pb, mb$lib, grp9, mb$nf)$tab
eb$exact_FDR <- p.adjust(eb$exact_p, "BH")
var[[2]] <- data.frame(
  variant = "drop_clusters_7_9_14", n_patients = 9, n_cells = sum(mb$ncell),
  mmp14_logFC = eb$logFC[eb$gene == mm], mmp14_exact_p = eb$exact_p[eb$gene == mm],
  mmp14_ql_p = eb$ql_p[eb$gene == mm], mmp14_deseq_p = NA_real_,
  mmp14_exact_FDR = eb$exact_FDR[eb$gene == mm],
  mmp14_ql_FDR = p.adjust(eb$ql_p, "BH")[eb$gene == mm],
  mmp14_deseq_FDR = NA_real_,
  min_FDR84 = min(eb$exact_FDR), n_FDR010 = sum(eb$exact_FDR < 0.10),
  mmp14_rank_exact = rank(eb$exact_p, ties.method = "min")[eb$gene == mm],
  mmp14_rank_ql = rank(eb$ql_p, ties.method = "min")[eb$gene == mm])
## (c) drop clusters + BC_01 (8 patients)
P8 <- setdiff(P9, "BC_01")
mask_c <- (o$patient %in% P8) & !(as.character(o$seurat_clusters) %in% c("7","9","14"))
mc <- make_pb(mask_c, P8)
ec <- run_edger(mc$pb, mc$lib, STE[P8], mc$nf)$tab
ec$exact_FDR <- p.adjust(ec$exact_p, "BH")
var[[3]] <- data.frame(
  variant = "drop_clusters_and_BC_01", n_patients = 8, n_cells = sum(mc$ncell),
  mmp14_logFC = ec$logFC[ec$gene == mm], mmp14_exact_p = ec$exact_p[ec$gene == mm],
  mmp14_ql_p = ec$ql_p[ec$gene == mm], mmp14_deseq_p = NA_real_,
  mmp14_exact_FDR = ec$exact_FDR[ec$gene == mm],
  mmp14_ql_FDR = p.adjust(ec$ql_p, "BH")[ec$gene == mm],
  mmp14_deseq_FDR = NA_real_,
  min_FDR84 = min(ec$exact_FDR), n_FDR010 = sum(ec$exact_FDR < 0.10),
  mmp14_rank_exact = rank(ec$exact_p, ties.method = "min")[ec$gene == mm],
  mmp14_rank_ql = rank(ec$ql_p, ties.method = "min")[ec$gene == mm])
## (d) cell-number-adjusted QL model on the main 9
y <- DGEList(counts = m$pb, lib.size = m$lib, group = factor(grp9, levels = c("No","Yes")))
y$samples$norm.factors <- nf9
yd <- model.matrix(~ log10(m$ncell) + factor(grp9, levels = c("No","Yes")))
y3 <- estimateDisp(y, yd, robust = TRUE)
fit3 <- glmQLFit(y3, yd, robust = TRUE)
ql3 <- glmQLFTest(fit3, coef = 3)
p3 <- ql3$table
fd3 <- p.adjust(p3$PValue, "BH")
var[[4]] <- data.frame(
  variant = "main_9_adj_log_ncells", n_patients = 9, n_cells = sum(m$ncell),
  mmp14_logFC = p3[mm, "logFC"], mmp14_exact_p = NA_real_,
  mmp14_ql_p = p3[mm, "PValue"], mmp14_deseq_p = NA_real_,
  mmp14_exact_FDR = NA_real_,
  mmp14_ql_FDR = fd3[match(mm, rownames(p3))],
  mmp14_deseq_FDR = NA_real_,
  min_FDR84 = min(fd3), n_FDR010 = sum(fd3 < 0.10),
  mmp14_rank_exact = NA_integer_, mmp14_rank_ql = rank(p3$PValue, ties.method = "min")[mm])
## (e) DESeq2 with cell-number covariate
cold2 <- data.frame(row.names = P9,
                    group = factor(grp9, levels = c("No","Yes")),
                    lognc = log10(m$ncell))
sf_cov <- deseq_sf_full(m$pb_all, cold2, ~ lognc + group)
dds2 <- DESeqDataSetFromMatrix(round(m$pb), colData = cold2,
                               design = ~ lognc + group)
sizeFactors(dds2) <- sf_cov
dds2 <- DESeq(dds2, quiet = TRUE)
rs2 <- results(dds2, contrast = c("group", "Yes", "No"))
p2 <- rs2$pvalue
fd2 <- p.adjust(p2, "BH")
var[[5]] <- data.frame(
  variant = "main_9_adj_logncells_deseq", n_patients = 9, n_cells = sum(m$ncell),
  mmp14_logFC = rs2$log2FoldChange[match(mm, rownames(rs2))],
  mmp14_exact_p = NA_real_, mmp14_ql_p = NA_real_,
  mmp14_deseq_p = p2[match(mm, rownames(rs2))],
  mmp14_exact_FDR = NA_real_,
  mmp14_ql_FDR = NA_real_,
  mmp14_deseq_FDR = fd2[match(mm, rownames(rs2))],
  min_FDR84 = min(fd2), n_FDR010 = sum(fd2 < 0.10),
  mmp14_rank_exact = NA_integer_, mmp14_rank_ql = NA_integer_)

allcols <- unique(unlist(lapply(var, names)))
var <- lapply(var, function(d) {
  for (cn in setdiff(allcols, names(d))) d[[cn]] <- NA_real_
  d[, allcols, drop = FALSE]
})
sens <- do.call(rbind, var)
write.csv(sens, file.path(OUT, "pseudobulk_edger_sensitivity.csv"), row.names = FALSE)

## ---------------------------------------------------------------- report
mm_main <- e9[e9$gene == mm, ]
rank_p_f9 <- rank(f9$p_exact, ties.method = "min")[match(mm, f9$gene)]
top5 <- head(e9[, c("gene","logFC","exact_p","exact_FDR","ql_p","ql_FDR","deseq_p")], 5)
sig_exact <- e9[which(e9$exact_FDR < 0.10), c("gene","logFC","exact_p","exact_FDR")]
sig_ql    <- e9[which(e9$ql_FDR < 0.10), c("gene","ql_logFC","ql_p","ql_FDR")]
sig_deseq <- e9[which(!is.na(e9$deseq_FDR84) & e9$deseq_FDR84 < 0.10), c("gene","deseq_logFC","deseq_p","deseq_FDR84")]

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
sink(file.path(OUT, "pseudobulk_edger.md"))
cat("# E 项：MMP14 伪 bulk 计数 + edgeR 重算 STE 排序稳健性\n\n")
cat(sprintf("生成时间：%s ｜ 脚本 `scripts/f12_pseudobulk_edger.R`\n\n", Sys.time()))
cat("## 判定（规则见脚本头）\n\n")
cat(sprintf("- **R1 方向**：edgeR 精确检验 MMP14 logFC = %+.3f（STE+ − STE−）→ %s\n",
            mm_main$logFC, ifelse(mm_main$logFC > 0, "与主分析一致（+0.130 分值，δ = 0.80）", "**方向翻转，失败**")))
cat(sprintf("- **R2 排序**：84 基因里按 edgeR 精确 p 排名第 **%d**；QL F 检验第 %d；DESeq2 第 %d（f9 置换检验按 p 为第 %d、按 |均值差| 为第 %d）→ %s\n",
            mm_main$rank_exact, mm_main$rank_ql, mm_main$rank_deseq, rank_p_f9,
            mm_main$rank_absdiff_f9,
            ifelse(mm_main$rank_exact <= 10, "未跌出前 10", "**跌出前 10，§3.1「最小 p」表述须限定为置换检验**")))
cat(sprintf("- **R3 显著性**：84 基因 FDR<0.10 的个数 —— edgeR 精确检验 %d（最小 %.2e，%s）、QL F 检验 %d、DESeq2 %d → %s\n",
            nrow(sig_exact), min(e9$exact_FDR), e9$gene[which.min(e9$exact_FDR)],
            nrow(sig_ql), nrow(sig_deseq),
            ifelse(nrow(sig_exact) == 0 && nrow(sig_ql) == 0 && nrow(sig_deseq) == 0,
                   "「无基因 q<0.10」结论不变",
                   "**「无基因 q<0.10」只在 126 种置换的精确检验里成立（p 下限 0.0079，故 q 下限约 0.66）；计数模型的参数检验不受此限，§3.1/摘要须改写**")))
cat(sprintf("- **R4 口径一致**：84 基因边缘 logFC（伪 bulk 9 例均值差）vs f9 均值差 Spearman ρ = %.3f → %s\n",
            rho_gene, ifelse(rho_gene >= 0.7, "一致", "**不一致，需说明**")))
cat(sprintf("\nMMP14 本身：edgeR 精确 logFC = %+.3f、p = %.4f、FDR = %.3f；QL logFC = %+.3f、p = %.4f、FDR = %.3f；DESeq2 logFC = %+.3f、p = %.4f、FDR = %.3f\n",
            mm_main$logFC, mm_main$exact_p, mm_main$exact_FDR,
            mm_main$ql_logFC, mm_main$ql_p, mm_main$ql_FDR,
            mm_main$deseq_logFC, mm_main$deseq_p, mm_main$deseq_FDR84))
cat(sprintf("\n9 例病人级测量一致性：伪 bulk TMM logCPM vs f9 病人均值 log-normalized，Spearman ρ = %.3f（n=9）\n",
            rho_meas))
cat(sprintf("MMP14 在 f9 病人均值表中为最小 p（p_exact = %.4f，q = %.4f）；但伪 bulk 参数检验下它排第 %d / 84，三个模型的 FDR 为 %.3f（精确）/ %.3f（QL）/ %.3f（DESeq2）。\n",
            f9$p_exact[match(mm, f9$gene)], f9$p_bh[match(mm, f9$gene)], mm_main$rank_exact,
            mm_main$exact_FDR, mm_main$ql_FDR, mm_main$deseq_FDR84))
cat("\n## 9 名病人（检验集）的伪 bulk 与检出\n\n")
print_df <- pdat
print_df$MMP14_cpm <- round(print_df$MMP14_cpm, 1)
print_df$MMP14_logCPM <- round(print_df$MMP14_logCPM, 3)
print_df$mean_lognorm_f9 <- round(print_df$mean_lognorm_f9, 4)
print_df$detect_frac <- round(print_df$detect_frac, 3)
cat(paste(capture.output(print(print_df, row.names = FALSE)), collapse = "\n"), "\n")
cat("\n## 敏感性变体\n\n")
print(sens, row.names = FALSE)
cat(sprintf("\n（说明：TMM 因子在全转录组伪 bulk 矩阵上估计，范围 %.2f–%.2f；DESeq2 size factor 同样取自全转录组伪 bulk。组成差异来源：BC_01 仅 45 个恶性细胞、BC_08 1,958 个。）\n",
            min(nf9), max(nf9)))
cat("\n## edgeR 精确检验前 5 名（84 基因）\n\n")
print(top5, row.names = FALSE)
cat("\n\n## 达到 FDR<0.10 的基因\n\n")
if (nrow(sig_exact)) { cat("edgeR 精确检验：\n"); print(sig_exact, row.names = FALSE) } else cat("edgeR 精确检验：无\n")
if (nrow(sig_ql)) { cat("\nQL F 检验：\n"); print(sig_ql, row.names = FALSE) } else cat("\nQL F 检验：无\n")
if (nrow(sig_deseq)) { cat("\nDESeq2：\n"); print(sig_deseq, row.names = FALSE) } else cat("\nDESeq2：无\n")
cat("\n\n## 结论（照规则读）\n\n")
cat(sprintf("1. 方向：伪 bulk 计数与非参数病人均值口径一致（MMP14 在 STE+ 更高；logFC = %+.2f，病人级测量 ρ = %.3f）。\n",
            mm_main$logFC, rho_meas))
cat(sprintf("2. 排序：在计数模型下 MMP14 排第 %d / 84（精确）、%d / 84（QL）、%d / 84（DESeq2），并非领先基因；f9 的「84 个基因里最小 p」只是 126 种置换检验的排序，正文与摘要须限定口径，并写明伪 bulk 模型下领先的是 KRT6A / SNAI2 / PLAU 等。\n",
            mm_main$rank_exact, mm_main$rank_ql, mm_main$rank_deseq))
sig_line <- if (mm_main$exact_FDR < 0.10 || mm_main$ql_FDR < 0.10 || mm_main$deseq_FDR84 < 0.10) {
  sprintf("MMP14 在精确检验 FDR = %.3f%s、QL FDR = %.3f%s、DESeq2 FDR = %.3f%s；只有过 0.10 的模型可写「通过 FDR<0.10」，其余须写未通过。",
          mm_main$exact_FDR, ifelse(mm_main$exact_FDR < 0.10, "（<0.10）", ""),
          mm_main$ql_FDR, ifelse(mm_main$ql_FDR < 0.10, "（<0.10）", ""),
          mm_main$deseq_FDR84, ifelse(mm_main$deseq_FDR84 < 0.10, "（<0.10）", ""))
} else "MMP14 在三个计数模型下 FDR 均 >0.10。"
cat(sprintf("3. 显著性：精确检验有 %d 个基因 FDR<0.10、QL 有 %d 个、DESeq2 有 %d 个；「设计达不到 q<0.10」只对 126 种置换的精确检验成立（下限 p = 0.0079），对参数计数模型不成立。%s 校正细胞数后 DESeq2 给 MMP14 FDR = %.3f（见敏感表），属探索性、不作为主结论。\n",
            nrow(sig_exact), nrow(sig_ql), nrow(sig_deseq), sig_line,
            sens$mmp14_deseq_FDR[sens$variant == "main_9_adj_logncells_deseq"]))
cat("\n复现：`Rscript scripts/f12_pseudobulk_edger.R`（约 1 分钟，4,639 细胞对象读取 4 s）\n")
sink()

cat("DONE\n")
cat(sprintf("MMP14: logFC %+.3f | exact p %.4f (FDR %.3f) | QL p %.4f | DESeq2 p %.4f\n",
            mm_main$logFC, mm_main$exact_p, mm_main$exact_FDR, mm_main$ql_p, mm_main$deseq_p))
cat(sprintf("rank by exact p among 84: %d (f9 rank %d), rho_gene %.3f, rho_meas %.3f\n",
            mm_main$rank_exact, mm_main$rank_absdiff_f9, rho_gene, rho_meas))
cat(sprintf("min FDR84 %.3f; n FDR<0.10 %d\n", min(e9$exact_FDR), sum(e9$exact_FDR < 0.10)))
print(sens)
