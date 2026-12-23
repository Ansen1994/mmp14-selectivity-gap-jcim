## F3: integrate the CopyKAT-aneuploid (malignant) cells across samples.
##
## Split from the F4 scoring step on purpose: this environment kills a single
## background command at ~10 minutes, so the pipeline is chunked into stages that
## each finish inside that window. Stage output (the .rds) is the hand-off.
##
## Design choices that matter for review:
##   * Only CopyKAT-aneuploid cells enter, so every downstream score is
##     tumour-intrinsic and not contaminated by immune/stromal cells.
##   * BC_07_1 is excluded: it has no discrete epithelial cluster at all, so its
##     34 aneuploid calls sit in stromal cells and are false positives.
##   * Harmony is keyed on orig.ident (sample), because the 13 samples were
##     processed separately and batch is the dominant structure.
##
## Usage: Rscript scripts/f3_integrate.R E:/gse_data
## Output: results/f3f4/malignant_integrated.rds
##         results/f3f4/malignant_summary_integration.csv
##         results/f3f4/malignant_cluster_markers.csv

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(harmony)
})

root <- commandArgs(trailingOnly = TRUE)[1]
cnvdir <- file.path("results", "cnv")
outdir <- file.path("results", "f3f4")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

TAGS <- c("BC_01_1", "BC_02_1", "BC_03_1", "BC_04_1", "BC_05_1", "BC_06_1",
          "BC_07_1", "BC_08_1", "BC_08_2", "BC_09_1", "BC_10_1", "BC_11_1",
          "BC_12_1")

## see header: no epithelial cluster -> no tumour cells to integrate
EXCLUDE <- c("BC_07_1")

find_one <- function(d, sufs) {
  fs <- list.files(d, full.names = TRUE)
  for (s in sufs) {
    hit <- fs[basename(fs) == s | endsWith(basename(fs), paste0("_", s))]
    if (length(hit)) return(hit[1])
  }
  NULL
}

read_counts <- function(d) {
  m <- ReadMtx(mtx = find_one(d, c("matrix.mtx.gz", "matrix.mtx")),
               cells = find_one(d, c("barcodes.tsv.gz", "barcodes.tsv")),
               features = find_one(d, c("features.tsv.gz", "features.tsv")),
               feature.column = 2, cell.column = 1)
  m[!grepl("^CMO[0-9]+$", rownames(m)), , drop = FALSE]
}

## ---------- collect per-sample malignant cells ----------
objs <- list(); rows <- list()
for (tag in TAGS) {
  if (tag %in% EXCLUDE) { cat(tag, ": excluded (no epithelial cluster)\n"); next }
  pf <- file.path(cnvdir, paste0(tag, "_prediction.csv"))
  if (!file.exists(pf)) { cat("no prediction for", tag, "- skipped\n"); next }
  pred <- read.csv(pf, check.names = FALSE)
  if (!"type" %in% names(pred))
    cat("WARNING:", tag, "has no type column - lineage not verified for its calls\n")
  mal <- pred$cell.names[pred$copykat.pred == "aneuploid"]
  m <- tryCatch(read_counts(file.path(root, tag)), error = function(e) NULL)
  if (is.null(m)) { cat("read failed:", tag, "\n"); next }
  mal <- intersect(mal, colnames(m))
  rows[[tag]] <- data.frame(tag = tag, n_cells_total = ncol(m),
                            n_malignant = length(mal),
                            frac_malignant = length(mal) / ncol(m))
  if (length(mal) < 10) {
    cat(tag, ": only", length(mal), "malignant cells, excluded from integration\n")
    rm(m); invisible(gc()); next
  }
  objs[[tag]] <- CreateSeuratObject(m[, mal, drop = FALSE], project = tag,
                                    min.cells = 3, min.features = 200)
  cat(tag, ": malignant cells =", length(mal), "\n")
  rm(m); invisible(gc())
}
if (!length(objs)) stop("no malignant cells collected")

summary_tab <- do.call(rbind, rows)
## NOT named malignant_summary.csv: that file belongs to scripts/cnv_table.py
write.csv(summary_tab, file.path(outdir, "malignant_summary_integration.csv"),
          row.names = FALSE)
print(summary_tab[order(-summary_tab$frac_malignant), ])

## ---------- integration ----------
obj <- if (length(objs) == 1) objs[[1]] else merge(objs[[1]], objs[-1])
rm(objs); invisible(gc())
## REQUIRED in Seurat v5: merge() keeps one layer per sample, and both
## FindAllMarkers and AddModuleScore silently fail or see only one layer until
## the layers are joined. Without this the marker table comes back empty
## ("No DE genes identified ... data layers are not joined").
obj <- JoinLayers(obj)
cat("\nmerged cells:", ncol(obj), "\n")

obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
## theta = 3 (default 2) because each sample is its own batch and one patient
## (BC_08) supplies 41% of all cells, which otherwise forms private clusters
obj <- RunHarmony(obj, group.by.vars = "orig.ident", theta = 3, verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:20, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.6, verbose = FALSE)
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:20, verbose = FALSE)
cat("clusters:", nlevels(obj$seurat_clusters), "\n")
print(table(obj$orig.ident, obj$seurat_clusters))

## marker table: this is what tells us whether the clusters are biologically
## coherent (e.g. a distinct ECM-high cluster) or just sample-driven
Idents(obj) <- "seurat_clusters"
mk <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25,
                     logfc.threshold = 0.3, verbose = FALSE)
write.csv(mk, file.path(outdir, "malignant_cluster_markers.csv"), row.names = FALSE)
if (nrow(mk)) {
  top <- mk %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 15) %>% ungroup()
  for (cl in unique(top$cluster))
    cat("\n[cluster", cl, "]", paste(top$gene[top$cluster == cl], collapse = ", "), "\n")
}

saveRDS(obj, file.path(outdir, "malignant_integrated.rds"))
cat("\nF3 done:", ncol(obj), "cells,", nlevels(obj$seurat_clusters), "clusters\n")
