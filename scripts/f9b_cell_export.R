## F9-b step 1: export per-cell program scores + MMP14 expression for the
## malignant cells, so the clone-level (CopyKAT) analysis can be joined in python.
##
## Usage: Rscript scripts/f9b_cell_export.R
## Input : results/f3f4/malignant_integrated_clean.rds
## Output: results/f9/cell_program_scores.csv
##
## Why this file exists: F4 only ever wrote SAMPLE-level means. The clone-level
## question ("is the invasion program restricted to particular subclones, or is it
## a cell-state property?") needs one row per cell. Scoring is identical to F4
## (AddModuleScore, same gene sets, seed 1) so the numbers stay comparable.

suppressPackageStartupMessages({ library(Seurat); library(dplyr) })

rds <- file.path("results", "f3f4", "malignant_integrated_clean.rds")
obj <- readRDS(rds)
cat("loaded:", ncol(obj), "cells x", nrow(obj), "genes\n")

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
for (pn in names(PROGRAMS)) {
  g <- intersect(PROGRAMS[[pn]], rownames(obj))
  obj <- AddModuleScore(obj, features = list(g), name = pn, seed = 1)
}
score_cols <- paste0(names(PROGRAMS), "1")

## MMP14 raw normalised expression (log-normalised data layer), per cell
expr <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
mmp14 <- as.numeric(expr["MMP14", ])

md <- obj@meta.data
df <- data.frame(
  cell      = colnames(obj),
  tag       = md$orig.ident,                                   # BC_01_1 ...
  patient   = sub("_[12]$", "", md$orig.ident),                # BC_01 ...
  ## Seurat: AATGACCAGCTATCTG-1_12 ; CopyKAT bin file: AATGACCAGCTATCTG.1
  ## The suffix after "-1" is the SAMPLE index (1..12, so two digits for BC_10..12),
  ## not a per-patient replicate number -- strip the whole "-<n>_<n>" tail.
  barcode   = sub("-[0-9]+_[0-9]+$", "", colnames(obj)),
  cluster   = md$seurat_clusters,
  MMP14     = mmp14,
  md[, score_cols, drop = FALSE],
  stringsAsFactors = FALSE
)
names(df) <- c("cell","tag","patient","barcode","cluster","MMP14",
               paste0("sc_", names(PROGRAMS)))

cat("\ncells per sample:\n"); print(table(df$tag))
cat("\nrows:", nrow(df), " cols:", ncol(df), "\n")
write.csv(df, file.path("results","f9","cell_program_scores.csv"), row.names = FALSE)
cat("written results/f9/cell_program_scores.csv\n")
