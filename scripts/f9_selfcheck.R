## =====================================================================
## F9  自查包（第 1 部分）：FDR、精确置换、病人级 bootstrap
## ---------------------------------------------------------------------
## 为什么做这一轮：
##   F5 报的 MMP14 p=0.026 是在 27 个程序基因、7 套程序、2 个终点上挑出来的，
##   从未做过多重检验校正；而 4 vs 5 的分组只有 choose(9,4)=126 种排列，
##   能报出的最小 p 就是 1/126=0.0079。这一轮把这两件事补上，
##   并给效应量加上按病人重采样的置信区间。
##
## 输出：
##   results/f9/gene_level_selfcheck.csv     基因水平
##   results/f9/program_level_selfcheck.csv  程序水平
##   results/f9/F9_selfcheck_report.txt      判定与说明
## 判定规则在跑之前写死（见文件末尾），跑完只许照规则读，不许改规则。
## =====================================================================
options(width = 200)   # keep the printed tables on one line
suppressMessages({ library(Seurat) })

OUT <- "results/f9"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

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

## ---------- 病人级基因表达 ----------
## 与 F4/F5 同一口径：log-normalized 表达，在恶性细胞内取病人均值。
## BC_08 两个样本按病人合并；BC_07 已在 clean 对象中剔除。
o <- readRDS("results/f3f4/malignant_integrated_clean.rds")
o$patient <- sub("_[12]$", "", o$orig.ident)          # BC_08_1 / BC_08_2 -> BC_08
genes <- unique(unlist(PROGRAMS))
genes <- intersect(genes, rownames(o))
cat("program genes present:", length(genes), "\n")

expr <- as.matrix(SeuratObject::LayerData(o, assay = "RNA", layer = "data")[genes, , drop = FALSE])
pm <- t(sapply(genes, function(g) tapply(expr[g, ], o$patient, mean)))
det <- t(sapply(genes, function(g) tapply(expr[g, ], o$patient, function(v) mean(v > 0))))

## STE 标签（与 f4_programs.R 一致），BC_12 无记录、BC_04 细胞过少
STE <- c(BC_01="No", BC_02="Yes", BC_03="No", BC_04="No", BC_05="No",
         BC_06="Yes", BC_08="No", BC_09="No", BC_10="Yes", BC_11="Yes",
         BC_12=NA)
keep <- intersect(names(STE)[!is.na(STE)], colnames(pm))
keep <- setdiff(keep, "BC_04")                        # F4 的同一排除
grp <- STE[keep]
cat("patients in test:", length(keep), " | STE+", sum(grp == "Yes"),
    " STE-", sum(grp == "No"), "\n")
cat(size <- sprintf(" C(%d,%d) = %d permutations\n", length(keep),
                    sum(grp == "Yes"), choose(length(keep), sum(grp == "Yes"))))

## ---------- 精确置换 + Cliff's delta + bootstrap CI ----------
n1 <- sum(grp == "Yes")
combos <- combn(length(keep), n1)                     # 全部 126 种分组，穷举
nperm <- ncol(combos)

cliff <- function(a, b) {                             # a: STE+, b: STE-
  s <- outer(a, b, "-"); (sum(s > 0) - sum(s < 0)) / (length(a) * length(b))
}

stat_fun <- function(x, idx1) {
  a <- x[idx1]; b <- x[-idx1]
  c(diff = mean(a) - mean(b), cliff = cliff(a, b))
}

test_one <- function(x, B = 5000, seed = 1) {
  idx1 <- which(grp == "Yes")
  obs <- stat_fun(x, idx1)
  perm <- vapply(seq_len(nperm), function(j) stat_fun(x, combos[, j])[1], numeric(1))
  p_exact <- mean(abs(perm) >= abs(obs["diff"]) - 1e-12)
  set.seed(seed)
  boot <- vapply(seq_len(B), function(b) {
    a <- x[sample(idx1, n1, TRUE)]
    bb <- x[sample(setdiff(seq_along(x), idx1), length(x) - n1, TRUE)]
    c(mean(a) - mean(bb), cliff(a, bb))
  }, numeric(2))
  c(obs, p_exact = p_exact,
    diff_lo = unname(quantile(boot[1, ], 0.025)), diff_hi = unname(quantile(boot[1, ], 0.975)),
    cliff_lo = unname(quantile(boot[2, ], 0.025)), cliff_hi = unname(quantile(boot[2, ], 0.975)),
    n_perm = nperm)
}

## ---------- 基因水平 ----------
gene_rows <- list()
for (g in genes) {
  x <- pm[g, keep]
  if (sum(x > 0) < 3) next                                # 少于 3 个病人检出，不做检验
  r <- test_one(x)
  gene_rows[[g]] <- data.frame(
    gene = g, n_yes = n1, n_no = length(keep) - n1,
    mean_yes = round(r["diff"] * 0 + mean(x[grp == "Yes"]), 4),
    mean_no  = round(mean(x[grp == "No"]), 4),
    abs_diff = round(r["diff"], 4),
    fold = round((mean(x[grp == "Yes"]) + 1e-9) / (mean(x[grp == "No"]) + 1e-9), 2),
    cliff = round(r["cliff"], 3),
    cliff_lo = round(r["cliff_lo"], 3), cliff_hi = round(r["cliff_hi"], 3),
    abs_diff_lo = round(r["diff_lo"], 4), abs_diff_hi = round(r["diff_hi"], 4),
    p_exact = round(r["p_exact"], 4),
    n_yes_detected = sum(pm[g, keep][grp == "Yes"] > 0),
    n_no_detected  = sum(pm[g, keep][grp == "No"] > 0),
    row.names = NULL)
}
genes_df <- do.call(rbind, gene_rows)
genes_df$p_bh <- round(p.adjust(genes_df$p_exact, method = "BH"), 4)
genes_df <- genes_df[order(genes_df$p_exact), ]
write.csv(genes_df, file.path(OUT, "gene_level_selfcheck.csv"), row.names = FALSE)

## ---------- 程序水平 ----------
sc <- read.csv("results/f3f4/program_scores_by_patient.csv", stringsAsFactors = FALSE)
## 该表的 tag 是样本名（BC_01_1 …），需折回病人名；BC_08 已是合并行
rownames(sc) <- sub("_[12]$", "", sc$tag)
sc <- sc[rownames(sc) %in% keep, ]
prog_rows <- list()
for (pn in names(PROGRAMS)) {
  col <- paste0("score_", pn)
  if (!col %in% colnames(sc)) next
  x <- sc[[col]][match(keep, rownames(sc))]
  if (any(!is.finite(x))) { cat("  [skip]", pn, "has non-finite values\n"); next }
  r <- test_one(x)
  prog_rows[[pn]] <- data.frame(
    program = pn, n_yes = n1, n_no = length(keep) - n1,
    mean_yes = round(mean(x[grp == "Yes"]), 4), mean_no = round(mean(x[grp == "No"]), 4),
    abs_diff = round(r["diff"], 4), cliff = round(r["cliff"], 3),
    cliff_lo = round(r["cliff_lo"], 3), cliff_hi = round(r["cliff_hi"], 3),
    p_exact = round(r["p_exact"], 4), row.names = NULL)
}
prog_df <- do.call(rbind, prog_rows)
prog_df$p_bh <- round(p.adjust(prog_df$p_exact, method = "BH"), 4)
prog_df <- prog_df[order(prog_df$p_exact), ]
write.csv(prog_df, file.path(OUT, "program_level_selfcheck.csv"), row.names = FALSE)

## ---------- 报告 ----------
sink(file.path(OUT, "F9_selfcheck_report.txt"))
cat(strrep("=", 78), "\n", sep = "")
cat("F9  自查包：FDR 校正、精确置换、病人级 bootstrap\n")
cat(strrep("=", 78), "\n", sep = "")
cat(sprintf("病人数 %d（STE+ %d / STE- %d）｜精确置换枚举 %d 种｜bootstrap 5000 次\n",
            length(keep), n1, length(keep) - n1, nperm))
cat(sprintf("可报出的最小单侧 p = 1/%d = %.4f；两位小数以下的 p 值在本设计里无意义。\n\n",
            nperm, 1 / nperm))

cat("-- 基因水平（按 p 排序，p_bh 为全家族 BH 校正）--\n")
print(genes_df[, c("gene","mean_yes","mean_no","abs_diff","fold","cliff",
                   "cliff_lo","cliff_hi","p_exact","p_bh")], row.names = FALSE)

cat("\n-- 程序水平 --\n")
print(prog_df, row.names = FALSE)

cat("\n-- 关键读法 --\n")
mm <- genes_df[genes_df$gene == "MMP14", ]
if (nrow(mm) == 1) {
  cat(sprintf("  MMP14：绝对差 %.3f（95%% CI %.3f 至 %.3f），Cliff δ %.2f（%.2f 至 %.2f）\n",
              mm$abs_diff, mm$abs_diff_lo, mm$abs_diff_hi, mm$cliff, mm$cliff_lo, mm$cliff_hi))
  cat(sprintf("  精确置换 p = %.4f（= %d/126）；BH 校正后 q = %.4f\n",
              mm$p_exact, round(mm$p_exact * nperm), mm$p_bh))
  cat(sprintf("  检出病人数：STE+ %d/4、STE- %d/5\n", mm$n_yes_detected, mm$n_no_detected))
  cat(sprintf("  倍数 %.2f 的分母是 %.4f（近零）→ 倍数不可单独引用，须与绝对差并列\n",
              mm$fold, mm$mean_no))
}

cat("\n-- 预先写死的判定规则（跑之前定，跑完只照规则读）--\n")
cat("  R1  若 MMP14 的 BH q < 0.10，视为在多重检验下仍成立；否则视为筛选噪声。\n")
cat("  R2  若 MMP14 的 Cliff δ 的 95% CI 不跨 0 且下界 > 0.5，视为大效应；\n")
cat("      若下界 < 0.3，效应量不稳健，只能报为提示性。\n")
cat("  R3  若 invasion_ecm 的 BH q < 0.10，程序层结论成立；否则程序层也降为提示性。\n")
cat("  R4  结合 F9-b 的克隆层结果：\n")
cat("       R4a  MMP14 q<0.10 且 克隆层富集显著 → 走「靶点驱动」叙事；\n")
cat("       R4b  只有一项成立 → 走「表型锚定 + 化学缺口」叙事（本课题当前默认）；\n")
cat("       R4c  两项都不成立 → 生物层证据不足，转以化学信息学为主体成文。\n")
sink()

cat(readLines(file.path(OUT, "F9_selfcheck_report.txt")), sep = "\n")
cat("\n")
