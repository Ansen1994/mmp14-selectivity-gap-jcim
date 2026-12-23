## F2: per-sample malignant-cell calling with CopyKAT.
##
## Why CopyKAT: it is already installed here (v1.2.5) and needs no JAGS, unlike
## inferCNV's HMM mode. It infers arm-level CNV from the expression matrix and
## labels each cell aneuploid / diploid.
##
## Design decisions worth keeping:
##   * Cell-hashing tags (CMO*) are dropped from the count matrix.
##   * Immune + stromal clusters (identified by markers, not by assumption) are
##     supplied as the diploid reference via norm.cell.names. Without an explicit
##     reference CopyKAT guesses, which is unsafe when tumour content is ~1%.
##   * Genes are pre-filtered to those detected in >=5% of cells before calling
##     CopyKAT, because CopyKAT runs apply(MARGIN = 1) internally and is
##     prohibitively slow on the full 25k x 7k matrix.
##
## Usage: Rscript scripts/cnv_malignancy.R <root> <tag> [<tag> ...]
## Output: results/cnv/<tag>_prediction.csv  +  console summary

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(copykat)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
root <- args[1]
tags <- args[-1]
outdir <- file.path("results", "cnv")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## CopyKAT cost scales with cell number and is single-core on Windows, and each
## run builds dense matrices, so memory is the real constraint here (~20 GB of
## the 32 GB is taken by the IDE). We therefore cap BOTH the epithelial cells and
## the diploid reference. Capping the epithelial cells does not bias the malignant
## FRACTION, only its precision, because the cap is applied by random sampling.
EPI_CAP <- as.integer(Sys.getenv("EPI_CAP", "1000"))
REF_CAP <- as.integer(Sys.getenv("REF_CAP", "300"))
GENE_DET <- as.numeric(Sys.getenv("GENE_DET", "0.10"))

find_one <- function(d, sufs) {
  fs <- list.files(d, full.names = TRUE)
  for (s in sufs) {
    hit <- fs[basename(fs) == s | endsWith(basename(fs), paste0("_", s))]
    if (length(hit)) return(hit[1])
  }
  NULL
}

IMMUNE <- c("PTPRC", "CD3D", "CD3E", "CD2", "MS4A1", "CD79A", "MZB1", "JCHAIN",
            "CD68", "CD14", "LYZ", "AIF1", "C1QA", "NKG7", "GNLY", "TPSB2", "CPA3")
STROMAL <- c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "THY1",
             "PECAM1", "VWF", "CDH5", "PLVAP")
EPI <- c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "CDH1")

read_sample <- function(d) {
  mtx <- find_one(d, c("matrix.mtx.gz", "matrix.mtx"))
  bar <- find_one(d, c("barcodes.tsv.gz", "barcodes.tsv"))
  fea <- find_one(d, c("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"))
  m <- ReadMtx(mtx = mtx, cells = bar, features = fea,
               feature.column = 2, cell.column = 1)
  m[!grepl("^CMO[0-9]+$", rownames(m)), , drop = FALSE]
}

for (tag in tags) {
  cat("\n====================", tag, "====================\n")
  ## idempotent: a rerun must not redo finished samples
  if (file.exists(file.path(outdir, paste0(tag, "_prediction.csv")))) {
    cat("already done, skip\n"); next
  }
  d <- file.path(root, tag)
  m <- tryCatch(read_sample(d), error = function(e) NULL)
  if (is.null(m)) { cat("READ FAILED\n"); next }

  obj <- CreateSeuratObject(m, project = tag, min.cells = 3, min.features = 200)
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj <- subset(obj, subset = nCount_RNA >= 500 & percent.mt < 25)
  cat("cells after QC:", ncol(obj), "\n")
  if (ncol(obj) < 150) { cat("TOO FEW CELLS, skip\n"); next }

  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = 1:20, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.8, verbose = FALSE)

  p <- function(g) g[g %in% rownames(obj)]
  obj <- AddModuleScore(obj, features = list(p(IMMUNE)), name = "ImmScore", seed = 1)
  obj <- AddModuleScore(obj, features = list(p(STROMAL)), name = "StrScore", seed = 1)
  obj <- AddModuleScore(obj, features = list(p(EPI)), name = "EpiScore", seed = 1)

  cl <- obj@meta.data %>%
    group_by(seurat_clusters) %>%
    summarise(n = n(), Imm = mean(ImmScore1), Str = mean(StrScore1),
              Epi = mean(EpiScore1), .groups = "drop") %>%
    mutate(type = case_when(
      Epi > 0.05 & Epi > Imm & Epi > Str ~ "epithelial",
      Imm >= Str ~ "immune",
      TRUE ~ "stromal"))
  print(as.data.frame(cl))

  ref <- colnames(obj)[obj$seurat_clusters %in%
                         cl$seurat_clusters[cl$type %in% c("immune", "stromal")]]
  cat("diploid reference cells supplied:", length(ref), "\n")

  ## cap both compartments; capping epithelial cells by RANDOM sampling keeps the
  ## malignant fraction unbiased, only its precision drops
  epi_cells <- colnames(obj)[obj$seurat_clusters %in%
                               cl$seurat_clusters[cl$type == "epithelial"]]
  if (!length(epi_cells)) {
    ## no discrete epithelial cluster: fall back to the top cells by epithelial
    ## score, capped, instead of passing the whole object (memory blow-up)
    epi_cells <- head(colnames(obj)[order(-obj$EpiScore1)], 800)
    cat("no discrete epithelial cluster; using top 800 cells by epithelial score\n")
  }
  n_epi_all <- length(epi_cells)
  if (n_epi_all > EPI_CAP) epi_cells <- sample(epi_cells, EPI_CAP)
  ref <- setdiff(ref, epi_cells)
  if (length(ref) > REF_CAP) ref <- sample(ref, REF_CAP)
  use_cells <- union(epi_cells, ref)
  norm_arg <- if (length(ref) >= 50) ref else ""
  if (!nzchar(norm_arg[1])) cat("REFERENCE TOO SMALL, CopyKAT will infer its own\n")
  cat(sprintf("epithelial: %d available, %d used | reference: %d | total passed: %d\n",
              n_epi_all, length(epi_cells), length(ref), length(use_cells)))
  if (length(use_cells) < 150) { cat("TOO FEW CELLS FOR COPYKAT, skip\n"); next }

  raw <- GetAssayData(obj, layer = "counts")
  raw <- raw[, use_cells, drop = FALSE]
  det <- Matrix::rowMeans(raw > 0)
  raw <- raw[det >= GENE_DET, , drop = FALSE]
  cat("genes passed detection filter:", nrow(raw), "\n")

  wd0 <- getwd()
  sdir <- file.path(outdir, tag)
  dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
  setwd(sdir)
  ck <- tryCatch(
    copykat(rawmat = raw, id.type = "S", cell.line = "no", ngene.chr = 5,
            min.gene.per.cell = 200, norm.cell.names = norm_arg, KS.cut = 0.1,
            sam.name = tag, genome = "hg20", n.cores = 1,
            plot.genes = "FALSE", output.seg = "FALSE"),
    error = function(e) { cat("COPYKAT FAILED:", conditionMessage(e), "\n"); NULL })
  setwd(wd0)
  if (is.null(ck)) next

  pred <- ck$prediction
  pred$cluster <- obj$seurat_clusters[match(pred$cell.names, colnames(obj))]
  pred$type <- cl$type[match(pred$cluster, cl$seurat_clusters)]
  write.csv(pred, file.path(outdir, paste0(tag, "_prediction.csv")), row.names = FALSE)

  cat("\n-- CopyKAT calls --\n")
  print(table(pred$copykat.pred, useNA = "ifany"))
  cat("\n-- aneuploid cells by Seurat cluster type --\n")
  print(table(pred$type, pred$copykat.pred))
  frac <- mean(pred$copykat.pred == "aneuploid", na.rm = TRUE)
  cat(sprintf("\n%s: %d / %d aneuploid (%.1f%%)\n", tag,
              sum(pred$copykat.pred == "aneuploid", na.rm = TRUE),
              nrow(pred), 100 * frac))

  ## release memory before the next sample: several large dense matrices are
  ## created per sample and the machine only has ~30 GB
  rm(list = intersect(c("obj", "raw", "ck", "pred", "m", "cl"), ls()))
  invisible(gc())
}
