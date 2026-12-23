## =====================================================================
## F10  Reviewer-requested sensitivity analysis: drop the three clusters that
##      the lineage audit flagged as mixed (#7, #9, #14; 396 cells, 8.5%).
## ---------------------------------------------------------------------
## Why this exists: the lineage audit (scripts/f3b_lineage_audit.R) marks an
## epithelial cluster "mixed" when a non-epithelial lineage panel exceeds 0.4.
## Clusters 7, 9 and 14 are the three flagged ones, and clusters 9 and 14 are
## themselves enriched for MMP14 (see results/f3f4/program_scores_by_cluster.csv).
## A reviewer asked whether the STE contrast (Cliff δ = 0.80 for MMP14, §3.1)
## could therefore be a stromal / CAF artefact carried by those cells.
##
## This script answers the question in three parts:
##   (1) what the second lineage in #7/#9/#14 actually is (immune, not CAF);
##   (2) the STE contrast recomputed after removing the 396 cells, at gene and
##       programme level, with the same exact permutation + bootstrap as f9;
##   (3) the same after ALSO dropping BC_01, which keeps only 8 cells once the
##       exclusion is applied.
##
## Usage: Rscript scripts/f10_cluster_exclusion_sensitivity.R
## Output: results/f9/cluster_exclusion_gene_level.csv
##         results/f9/cluster_exclusion_program_level.csv
##         results/f9/cluster_exclusion_sensitivity.md
## =====================================================================

suppressPackageStartupMessages({ library(Seurat) })
options(width = 200)

OUT <- file.path("results", "f9")
DROP <- c("7", "9", "14")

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

## same panels as scripts/f3b_lineage_audit.R; fibroblast is the one that matters
PANELS <- list(
  epithelial = c("EPCAM","KRT8","KRT18","KRT19","KRT7","CDH1","ELF3","GRHL2"),
  fibroblast = c("COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRA","PDGFRB",
                 "FAP","THY1"),
  tcell      = c("CD3D","CD3E","CD2","CD3G","IL7R","LCK","ITK","THEMIS"),
  myeloid    = c("LYZ","CD68","CD14","AIF1","C1QA","FPR1","MSR1","P2RY13",
                 "FCGR3A","S100A8","S100A9"),
  bcells     = c("MS4A1","CD79A","MZB1","JCHAIN","IGHG1","IGKC")
)

STE <- c(BC_01="No", BC_02="Yes", BC_03="No", BC_04="No", BC_05="No",
         BC_06="Yes", BC_08="No", BC_09="No", BC_10="Yes", BC_11="Yes",
         BC_12=NA)

cliff <- function(a, b) {
  s <- outer(a, b, "-"); (sum(s > 0) - sum(s < 0)) / (length(a) * length(b))
}

## exact (enumeration-based) permutation p + patient bootstrap, identical to
## scripts/f9_selfcheck.R so the numbers are directly comparable
test_one <- function(x, grp, B = 5000, seed = 1) {
  n1 <- sum(grp == "Yes"); n <- length(x)
  combos <- combn(n, n1)
  idx1 <- which(grp == "Yes")
  obs <- c(diff = mean(x[idx1]) - mean(x[-idx1]), cliff = cliff(x[idx1], x[-idx1]))
  perm <- apply(combos, 2, function(j) mean(x[j]) - mean(x[-j]))
  p_exact <- mean(abs(perm) >= abs(obs["diff"]) - 1e-12)
  set.seed(seed)
  boot <- replicate(B, {
    a <- x[sample(idx1, n1, TRUE)]
    b <- x[sample(setdiff(seq_len(n), idx1), n - n1, TRUE)]
    c(mean(a) - mean(b), cliff(a, b))
  })
  c(obs, p_exact = p_exact,
    diff_lo = unname(quantile(boot[1, ], .025)), diff_hi = unname(quantile(boot[1, ], .975)),
    cliff_lo = unname(quantile(boot[2, ], .025)), cliff_hi = unname(quantile(boot[2, ], .975)))
}

## ---------- (1) what is the second lineage in #7/#9/#14 ----------
o <- readRDS("results/f3f4/malignant_integrated_clean.rds")
o$patient <- sub("_[12]$", "", o$orig.ident)
cl <- as.character(o$seurat_clusters)
dat <- SeuratObject::LayerData(o, assay = "RNA", layer = "data")
## keep the cluster names: as.numeric() would strip them and silently shift
## every row by one position when the table is indexed by rownames
lin <- sapply(PANELS, function(p) {
  g <- intersect(p, rownames(dat))
  tapply(Matrix::colMeans(as.matrix(dat[g, , drop = FALSE])), cl, mean)
})
lin <- as.data.frame(lin)
lin$cluster <- rownames(lin)
lin$n <- as.integer(table(cl)[rownames(lin)])
lin$dropped <- lin$cluster %in% DROP
## keep the cluster as a plain string for the CSV (rownames are lost otherwise)
lin$cluster <- as.character(lin$cluster)
lin <- lin[, c("cluster", setdiff(names(lin), "cluster"))]
rownames(lin) <- NULL
write.csv(lin, file.path(OUT, "cluster_exclusion_lineage.csv"), row.names = FALSE)
cat("-- lineage panel means by cluster (dropped clusters in bold) --\n")
print(lin[order(lin$dropped, -lin$n), ], digits = 3, row.names = FALSE)

## patient-level fraction of cells in the dropped clusters, by STE group
frac <- tapply(cl %in% DROP, o$patient, mean)
cat("\n-- fraction of malignant cells in clusters 7/9/14, per patient --\n")
print(round(frac, 3))
grp_pat <- STE[names(frac)]
cat("all labelled (incl. BC_04): STE+", round(mean(frac[!is.na(grp_pat) & grp_pat == "Yes"]), 3),
    "| STE-", round(mean(frac[!is.na(grp_pat) & grp_pat == "No"]), 3), "\n")
tp <- setdiff(names(frac)[!is.na(grp_pat)], "BC_04")
gp <- grp_pat[tp]
cat("test set (BC_04 excluded):  STE+", round(mean(frac[tp][gp == "Yes"]), 3),
    "| STE-", round(mean(frac[tp][gp == "No"]), 3), "\n")

## ---------- cell counts after the exclusion ----------
keep <- !(cl %in% DROP)
cat("\ncells:", sum(keep), "of", length(cl), "kept (dropped", sum(!keep), ")\n")
cnt <- data.frame(patient = names(table(o$patient)),
                  n_full = as.integer(table(o$patient)),
                  n_drop = as.integer(table(o$patient[keep])))
cnt$STE <- STE[cnt$patient]
cnt$frac_dropped <- round(1 - cnt$n_drop / cnt$n_full, 3)
write.csv(cnt, file.path(OUT, "cluster_exclusion_cellcounts.csv"), row.names = FALSE)
print(cnt, row.names = FALSE)

## ---------- (2) gene-level contrast on the reduced object ----------
genes <- intersect(unique(unlist(PROGRAMS)), rownames(o))
expr <- as.matrix(SeuratObject::LayerData(o, assay = "RNA", layer = "data")[genes, , drop = FALSE])

per_patient <- function(idx) {
  pat <- o$patient[idx]
  pm <- t(sapply(genes, function(g) tapply(expr[g, idx], pat, mean)))
  det <- t(sapply(genes, function(g) tapply(expr[g, idx], pat, function(v) mean(v > 0))))
  list(pm = pm, det = det)
}

run_genes <- function(idx, label) {
  pp <- per_patient(idx)
  keep_pat <- intersect(names(STE)[!is.na(STE)], colnames(pp$pm))
  keep_pat <- setdiff(keep_pat, "BC_04")
  grp <- STE[keep_pat]
  rows <- list()
  for (g in genes) {
    x <- pp$pm[g, keep_pat]
    if (sum(x > 0) < 3) next
    r <- test_one(x, grp)
    rows[[g]] <- data.frame(gene = g, mean_yes = mean(x[grp == "Yes"]),
                            mean_no = mean(x[grp == "No"]),
                            abs_diff = r["diff"], cliff = r["cliff"],
                            cliff_lo = r["cliff_lo"], cliff_hi = r["cliff_hi"],
                            p_exact = r["p_exact"], n_yes_det = sum(x[grp == "Yes"] > 0),
                            n_no_det = sum(x[grp == "No"] > 0))
  }
  d <- do.call(rbind, rows)
  d$p_bh <- p.adjust(round(d$p_exact, 4), method = "BH")  # as in f9_selfcheck.R
  d$analysis <- label
  d$n_genes <- nrow(d)
  d[order(d$p_exact), ]
}

g_full <- run_genes(seq_along(cl), "full_4639")
g_drop <- run_genes(which(keep), "drop_7_9_14")

## cross-check the full-object numbers against the stored f9 table
stored <- read.csv(file.path(OUT, "gene_level_selfcheck.csv"), stringsAsFactors = FALSE)
mm_s <- stored[stored$gene == "MMP14", ]
mm_f <- g_full[g_full$gene == "MMP14", ]
cat(sprintf("\ncheck vs f9_selfcheck.csv: stored cliff %.3f p %.4f | recomputed cliff %.3f p %.4f\n",
            mm_s$cliff, mm_s$p_exact, mm_f$cliff, mm_f$p_exact))

## secondary: also drop BC_01 (8 cells left after the exclusion)
idx2 <- which(keep & o$patient != "BC_01")
g_drop2 <- run_genes(idx2, "drop_7_9_14_BC01")

gene_out <- rbind(g_full, g_drop, g_drop2)
write.csv(gene_out, file.path(OUT, "cluster_exclusion_gene_level.csv"), row.names = FALSE)

## ---------- programme-level contrast (cell scores from results/f9) ----------
cs <- read.csv(file.path(OUT, "cell_program_scores.csv"), stringsAsFactors = FALSE,
               check.names = FALSE)
cs$cluster <- as.character(cs$cluster)
sc_cols <- grep("^sc_", names(cs), value = TRUE)

run_prog <- function(sub, label) {
  pp <- aggregate(sub[, sc_cols], by = list(patient = sub$patient), FUN = mean)
  keep_pat <- intersect(names(STE)[!is.na(STE)], pp$patient)
  keep_pat <- setdiff(keep_pat, "BC_04")
  pp <- pp[match(keep_pat, pp$patient), ]
  grp <- STE[keep_pat]
  rows <- list()
  for (cc in sc_cols) {
    x <- pp[[cc]]
    r <- test_one(x, grp)
    rows[[cc]] <- data.frame(program = sub("^sc_", "", cc),
                             mean_yes = mean(x[grp == "Yes"]),
                             mean_no = mean(x[grp == "No"]),
                             abs_diff = r["diff"], cliff = r["cliff"],
                             cliff_lo = r["cliff_lo"], cliff_hi = r["cliff_hi"],
                             p_exact = r["p_exact"], analysis = label)
  }
  d <- do.call(rbind, rows)
  d$p_bh <- p.adjust(round(d$p_exact, 4), method = "BH")
  d[order(d$p_exact), ]
}

p_full <- run_prog(cs, "full_4639")
p_drop <- run_prog(cs[!(cs$cluster %in% DROP), ], "drop_7_9_14")
p_drop2 <- run_prog(cs[!(cs$cluster %in% DROP) & cs$patient != "BC_01", ],
                    "drop_7_9_14_BC01")
prog_out <- rbind(p_full, p_drop, p_drop2)
write.csv(prog_out, file.path(OUT, "cluster_exclusion_program_level.csv"), row.names = FALSE)

## ---------- printed summary (the .md write-up is built from the CSVs) ----------
cat("\n================ gene level ================\n")
for (lab in unique(gene_out$analysis)) {
  d <- gene_out[gene_out$analysis == lab, ]
  m <- d[d$gene == "MMP14", ]
  cat(sprintf("%-16s n_genes=%2d  MMP14: mean %.4f vs %.4f  diff %.4f  delta %.2f (%.2f-%.2f)  p=%.4f  q=%.4f  min_q=%.4f  n_q<0.1=%d  n_p<0.05=%d\n",
              lab, d$n_genes[1], m$mean_yes, m$mean_no, m$abs_diff,
              m$cliff, m$cliff_lo, m$cliff_hi, m$p_exact, m$p_bh,
              min(d$p_bh), sum(d$p_bh < 0.10), sum(d$p_exact < 0.05)))
  top <- d[order(d$p_exact), ][1:5, c("gene","abs_diff","cliff","p_exact","p_bh")]
  print(top, row.names = FALSE, digits = 3)
}

cat("\n================ programme level ================\n")
for (lab in unique(prog_out$analysis)) {
  d <- prog_out[prog_out$analysis == lab, ]
  cat("\n--", lab, "--\n")
  print(d[, c("program","abs_diff","cliff","cliff_lo","cliff_hi","p_exact","p_bh")],
        row.names = FALSE, digits = 3)
}
cat("\nF10 done\n")
