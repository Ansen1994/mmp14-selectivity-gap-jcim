## F5 step 1: rank candidate genes by how tightly they track the bone-invasion
## program INSIDE malignant cells, then hand a short list to the druggability
## filters (ChEMBL IC50 records, PDB co-crystal).
##
## Two design choices matter:
##   * The score used is the a priori invasion_ecm program, so genes are ranked by
##     co-regulation with an axis defined before looking at the data, not by
##     post-hoc cluster markers.
##   * Correlation is computed WITHIN each sample and then averaged, because
##     samples are batches: a gene that merely marks sample identity would look
##     strongly correlated in the pooled object. Within-sample averaging removes
##     that artefact.
##
## Usage: Rscript scripts/f5_candidates.R
## Output: results/f5/candidate_genes.csv

suppressPackageStartupMessages({ library(Seurat); library(dplyr) })

outdir <- file.path("results", "f5")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
obj <- readRDS(file.path("results", "f3f4", "malignant_integrated_clean.rds"))

INVASION <- c("MMP1","MMP7","MMP9","MMP11","MMP13","MMP14","MMP2","PLAU",
              "PLAUR","SERPINE1","CTSK","CTSS","CTSB","ADAM12","ADAMTS1",
              "COL11A1","COL5A1","COL1A1","COL1A2","COL3A1","FN1","TNC",
              "POSTN","TGFBI","LOX","LOXL2","SPARC","VCAN","ITGB3","ITGA5")
HYPOXIA <- c("VEGFA","SLC2A1","LDHA","PGK1","HIF1A","CA9","ANGPTL4","BNIP3","PDK1")

PROGS <- list(invasion_ecm = INVASION, hypoxia = HYPOXIA)
for (pn in names(PROGS)) {
  g <- intersect(PROGS[[pn]], rownames(obj))
  obj <- AddModuleScore(obj, features = list(g), name = pn, seed = 1)
}

dat <- GetAssayData(obj, assay = "RNA", layer = "data")
## drop non-informative or non-coding features: they cannot be drug targets
keep_g <- rownames(dat)[
  !grepl("^ENSG", rownames(dat)) &
  !grepl("^LINC|^AC[0-9]{6}|^AL[0-9]{6}|^AP[0-9]{6}|-AS[0-9]*$|-DT$", rownames(dat)) &
  !grepl("^MT-|^RP[SL]|^HB[AB]|^MALAT1$|^XIST$", rownames(dat))]
pct <- Matrix::rowMeans(dat[keep_g, ] > 0)
keep_g <- keep_g[pct >= 0.10]
cat("genes tested:", length(keep_g), "\n")

X <- as.matrix(dat[keep_g, , drop = FALSE])
rm(dat); invisible(gc())

cor_vec <- function(X, s) {
  X <- X - rowMeans(X)
  s <- s - mean(s)
  den <- sqrt(rowSums(X^2) * sum(s^2))
  den[den == 0] <- NA
  as.vector(X %*% s) / den
}

sc_all <- obj$invasion_ecm1
r_pooled <- cor_vec(X, sc_all)

## within-sample correlation, averaged over samples with enough cells.
## Accumulate a per-gene sum and count instead of adding to an NA-initialised
## vector (that silently makes every value NA).
samp <- obj$orig.ident
rsum <- numeric(length(keep_g)); cnt <- integer(length(keep_g))
ok_samp <- names(which(table(samp) >= 50))
for (s in ok_samp) {
  idx <- which(samp == s)
  rv <- cor_vec(X[, idx, drop = FALSE], sc_all[idx])
  ok <- is.finite(rv)
  rsum[ok] <- rsum[ok] + rv[ok]
  cnt[ok] <- cnt[ok] + 1L
}
r_within <- ifelse(cnt > 0, rsum / pmax(cnt, 1L), NA_real_)
cat("within-sample averaging over", length(ok_samp), "samples; genes with a value:",
    sum(cnt > 0), "\n")

## high vs low invasion decile, within the pooled object
hi <- which(sc_all >= quantile(sc_all, 0.9))
lo <- which(sc_all <= quantile(sc_all, 0.1))
d_hi_lo <- rowMeans(X[, hi, drop = FALSE]) - rowMeans(X[, lo, drop = FALSE])
pct_hi <- rowMeans(X[, hi, drop = FALSE] > 0)

res <- data.frame(gene = keep_g, r_pooled = r_pooled, r_within = r_within,
                  d_hi_lo = d_hi_lo, pct_high = pct_hi, pct_all = pct[keep_g],
                  in_invasion = keep_g %in% INVASION,
                  in_hypoxia = keep_g %in% HYPOXIA, stringsAsFactors = FALSE)
res$program <- ifelse(res$in_invasion & res$in_hypoxia, "both",
               ifelse(res$in_invasion, "invasion",
               ifelse(res$in_hypoxia, "hypoxia", "")))

## cluster 5 = the high-invasion / basal / hypoxic cluster found in F3
mk <- read.csv(file.path("results", "f3f4", "malignant_cluster_markers.csv"))
mk5 <- mk[mk$cluster == 5, c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")]
res <- merge(res, mk5, by = "gene", all.x = TRUE)
names(res)[names(res) == "avg_log2FC"] <- "cl5_log2FC"
res$cl5_log2FC[is.na(res$cl5_log2FC)] <- 0
res$cl5_marker <- ifelse(res$cl5_log2FC > 0.5, "是", "")

res <- res[order(-res$r_within), ]
write.csv(res, file.path(outdir, "candidate_genes.csv"), row.names = FALSE)

cat("\n-- top 25 by within-sample correlation with the invasion program --\n")
print(head(res[, c("gene", "program", "r_within", "r_pooled", "d_hi_lo",
                   "pct_all", "cl5_log2FC", "cl5_marker")], 25), digits = 3)

cat("\n-- a priori program genes, ranked --\n")
print(res[res$program != "", c("gene", "program", "r_within", "d_hi_lo",
                               "pct_all", "cl5_log2FC")], digits = 3,
      row.names = FALSE)

short <- res[res$program != "" & res$r_within > 0.2 & res$cl5_marker == "是", ]
cat("\n-- shortlist (program gene & r_within>0.2 & cluster5 marker):",
    nrow(short), "--\n")
print(short[order(-short$r_within), c("gene", "program", "r_within", "d_hi_lo",
                                      "cl5_log2FC", "pct_all")], digits = 3,
      row.names = FALSE)
write.csv(short[order(-short$r_within), ], file.path(outdir, "shortlist_stage1.csv"),
          row.names = FALSE)
cat("\nF5 step1 done\n")
