## F3b: lineage audit of the integrated "malignant" clusters.
##
## Why this step exists: CopyKAT calls aneuploid/diploid per cell, and a few
## percent of reference (immune/stromal) cells are called aneuploid in every
## sample. After merging 12 samples those false positives can form clusters of
## their own (T cells, erythroid, myeloid, fibroblast), which would then be
## scored as tumour. This script measures, per cluster, the expression of
## lineage-defining panels and flags clusters that are not epithelial.
##
## The audit is quantitative and reported in full (results/f3f4/cluster_lineage_audit.csv)
## so the call is auditable rather than a judgement.
##
## Usage: Rscript scripts/f3b_lineage_audit.R
## Output: results/f3f4/cluster_lineage_audit.csv   (per-cluster evidence)
##         results/f3f4/malignant_integrated_clean.rds (epithelial clusters only)

suppressPackageStartupMessages({ library(Seurat); library(dplyr) })

outdir <- file.path("results", "f3f4")
obj <- readRDS(file.path(outdir, "malignant_integrated.rds"))

PANELS <- list(
  epithelial = c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "CDH1", "ELF3", "GRHL2"),
  breast     = c("ESR1", "PGR", "GATA3", "FOXA1", "TFF1", "TFF3", "SCGB2A2",
                 "SCGB1D2", "ANKRD30A", "CPB1"),
  tcell      = c("CD3D", "CD3E", "CD2", "CD3G", "IL7R", "LCK", "ITK", "THEMIS"),
  bcells     = c("MS4A1", "CD79A", "MZB1", "JCHAIN", "IGHG1", "IGKC"),
  myeloid    = c("LYZ", "CD68", "CD14", "AIF1", "C1QA", "FPR1", "MSR1", "P2RY13",
                 "FCGR3A", "S100A8", "S100A9"),
  erythroid  = c("HBB", "HBA1", "HBA2", "KLF1", "AHSP", "SPTA1", "ALAS2"),
  fibroblast = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "PDGFRB",
                 "FAP", "THY1"),
  endothelial= c("PECAM1", "VWF", "CDH5", "PLVAP", "CLDN5"),
  pdc        = c("LILRA4", "CLEC4C", "SPIB", "TCF4", "IL3RA")
)

dat <- GetAssayData(obj, assay = "RNA", layer = "data")
cl  <- as.character(obj$seurat_clusters)

audit <- data.frame(cluster = levels(obj$seurat_clusters), n = 0)
for (p in names(PANELS)) {
  g <- intersect(PANELS[[p]], rownames(dat))
  m <- Matrix::colMeans(as.matrix(dat[g, , drop = FALSE]))
  audit[[p]] <- as.numeric(tapply(m, cl, mean)[audit$cluster])
}
audit$n <- as.numeric(table(cl)[audit$cluster])
n_by_samp <- as.data.frame.matrix(table(cl, obj$orig.ident))
## table() sorts character row names lexicographically ("0","1","10","11",...),
## which does not match audit$cluster; align explicitly or top_sample is wrong
n_by_samp <- n_by_samp[audit$cluster, , drop = FALSE]
audit$top_sample <- colnames(n_by_samp)[apply(n_by_samp, 1, which.max)]
audit$top_sample_frac <- round(apply(n_by_samp, 1, max) / rowSums(n_by_samp), 2)
audit$n_samples <- apply(n_by_samp, 1, function(v) sum(v > 0))

## rule: epithelial only if the epithelial panel wins over every non-epithelial
## panel; otherwise the cluster belongs to whichever lineage panel is highest
nonepi <- setdiff(names(PANELS), c("epithelial", "breast"))
audit$lineage <- apply(audit[, c("epithelial", nonepi)], 1, function(v)
  names(v)[which.max(v)])
audit$verdict <- ifelse(audit$lineage == "epithelial", "epithelial", "reject")
## a cluster with weak epithelial signal overall is also rejected even if it wins
audit$verdict[audit$epithelial < 0.05] <- "reject"

## flagged but kept: epithelial cluster with a substantial second lineage signal.
## This is ambient RNA / heterotypic doublets, which cannot be removed by cluster
## level filtering; it is reported so the contamination is visible.
audit$mixed <- ifelse(
  audit$verdict == "epithelial" &
    apply(audit[, nonepi], 1, max) > 0.4,
  "是", "")

audit <- audit[order(-audit$n), ]
write.csv(audit, file.path(outdir, "cluster_lineage_audit.csv"), row.names = FALSE)
print(audit[, c("cluster", "n", "n_samples", "top_sample", "top_sample_frac",
                "epithelial", "breast", "lineage", "verdict", "mixed")], digits = 3)

keep <- audit$cluster[audit$verdict == "epithelial"]
cat("\nkeeping", length(keep), "clusters,", sum(audit$n[audit$verdict == "epithelial"]),
    "of", sum(audit$n), "cells\n")
if (!length(keep)) stop("no epithelial cluster survived the audit")

clean <- subset(obj, subset = seurat_clusters %in% keep)
clean <- droplevels(clean)
saveRDS(clean, file.path(outdir, "malignant_integrated_clean.rds"))
cat("saved malignant_integrated_clean.rds:", ncol(clean), "cells\n")

## per-sample attrition: a sample whose "malignant" cells were mostly rejected
## had poor epithelial purity in the first place, and its scores are less trustworthy
before <- table(obj$orig.ident)
after <- table(factor(clean$orig.ident, levels = names(before)))
samp_keep <- data.frame(
  sample = names(before),
  n_integrated = as.integer(before),
  n_after_audit = as.integer(after),
  keep_frac = round(as.integer(after) / as.integer(before), 2))
write.csv(samp_keep, file.path(outdir, "sample_cells_after_audit.csv"), row.names = FALSE)
print(samp_keep, row.names = FALSE)
print(table(clean$orig.ident))
