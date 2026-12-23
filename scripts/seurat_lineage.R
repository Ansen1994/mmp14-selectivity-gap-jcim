## Per-sample Seurat pipeline for GSE266330 lineage verification.
## For each sample: cluster -> pick the epithelial cluster -> report its top markers.
## The marker list of the epithelial cluster is what identifies the tissue of origin;
## panel means over all cells are useless here because tumour content is 5-25%.
##
## Usage: Rscript scripts/seurat_lineage.R <samples_root> <TAG> [<TAG> ...]

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
root <- args[1]
tags <- args[-1]

find_one <- function(d, sufs) {
  fs <- list.files(d, full.names = TRUE)
  for (s in sufs) {
    hit <- fs[basename(fs) == s | endsWith(basename(fs), paste0("_", s))]
    if (length(hit)) return(hit[1])
  }
  NULL
}

read_sample <- function(d) {
  mtx <- find_one(d, c("matrix.mtx.gz", "matrix.mtx"))
  bar <- find_one(d, c("barcodes.tsv.gz", "barcodes.tsv"))
  fea <- find_one(d, c("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"))
  m <- ReadMtx(mtx = mtx, cells = bar, features = fea,
               feature.column = 2, cell.column = 1)
  ## cell-hashing tags are not genes; drop them or they dominate the depth
  keep <- !grepl("^CMO[0-9]+$", rownames(m))
  m <- m[keep, , drop = FALSE]
  m
}

EPI <- c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "CDH1")
STROMA <- c("PTPRC", "COL1A1", "PECAM1", "MZB1", "JCHAIN", "CD68")
LINEAGE <- c("ESR1","PGR","GATA3","FOXA1","TFF1","TFF3","PRLR","CPB1","AGR3",
             "SCGB2A2","SCGB1D2","MUCL1","ANKRD30A","GABRP","ERBB2",
             "NKX2-1","NAPSA","SFTPB","SFTPC","SLC34A2","SCGB3A2","CEACAM6",
             "ASCL1","INSM1","NCAM1","CHGA","SYP","DLL3","RESP18",
             "PAX8","PAX2","CA9","NDUFA4L2","KLK3","NKX3-1","TG","TPO",
             "CDX2","KRT20","CEACAM5","SOX2","KRT5","KRT14","TP63","KRT17")

for (tag in tags) {
  d <- file.path(root, tag)
  cat("\n================", tag, "================\n")
  m <- tryCatch(read_sample(d), error = function(e) {
    cat("READ FAILED:", conditionMessage(e), "\n"); NULL })
  if (is.null(m)) next

  obj <- CreateSeuratObject(m, project = tag, min.cells = 3, min.features = 200)
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj <- subset(obj, subset = nCount_RNA >= 500 & percent.mt < 25)
  cat("cells after QC:", ncol(obj), " genes:", nrow(obj), "\n")
  if (ncol(obj) < 200) { cat("TOO FEW CELLS\n"); next }

  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = 1:20, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.5, verbose = FALSE)
  obj <- RunUMAP(obj, dims = 1:20, verbose = FALSE)

  present <- function(g) g[g %in% rownames(obj)]
  epi <- present(EPI); str <- present(STROMA)
  obj <- AddModuleScore(obj, features = list(epi), name = "EpiScore", seed = 1)
  obj <- AddModuleScore(obj, features = list(str), name = "StrScore", seed = 1)

  md <- obj@meta.data
  tab <- md %>%
    group_by(seurat_clusters) %>%
    summarise(n = n(),
              Epi = round(mean(EpiScore1), 3),
              Str = round(mean(StrScore1), 3),
              EPCAM = round(mean(expm1(GetAssayData(obj, layer = "data")["EPCAM", ])), 2),
              .groups = "drop") %>%
    arrange(desc(Epi))
  print(as.data.frame(tab))

  ## epithelial cluster(s): high epithelial score, low stromal score
  thr_epi <- median(tab$Epi)
  thr_str <- median(tab$Str)
  cand <- tab$seurat_clusters[tab$Epi > thr_epi & tab$Str <= thr_str]
  if (!length(cand)) cand <- tab$seurat_clusters[1]
  cat("epithelial candidate cluster(s):", paste(cand, collapse = ","), "\n")

  sub <- subset(obj, seurat_clusters %in% cand)
  cat("cells in epithelial cluster(s):", ncol(sub), "\n")
  Idents(sub) <- "seurat_clusters"
  mk <- FindAllMarkers(sub, only.pos = TRUE, min.pct = 0.15,
                       logfc.threshold = 0.25, verbose = FALSE)
  if (nrow(mk)) {
    top <- mk %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 30) %>% ungroup()
    for (cl in unique(top$cluster)) {
      cat("\n-- top markers of epithelial cluster", cl, "--\n")
      cat(paste(top$gene[top$cluster == cl], collapse = ", "), "\n")
    }
  }

  lin <- present(LINEAGE)
  dm <- GetAssayData(obj, layer = "data")[lin, colnames(sub), drop = FALSE]
  linmean <- sort(round(Matrix::rowMeans(expm1(dm)), 2), decreasing = TRUE)
  cat("\n-- lineage gene mean expression in epithelial cluster(s) --\n")
  print(linmean[linmean > 0.02])
}
