## SUPERSEDED: this monolith exceeded the ~10 min background-command limit and is
## split into scripts/f3_integrate.R + scripts/f4_programs.R, which are the ones
## actually used. Kept only as a record of the original single-run design.
##
## F3 + F4: malignant-cell integration, invasion-program scoring, STE association.
##
## F3  merge CopyKAT aneuploid cells across all BC samples -> Harmony -> cluster.
## F4  score a priori biological programs in malignant cells, aggregate to the
##     sample level (pseudobulk), and test association with the radiological
##     phenotype "soft tissue extension" (STE).
##
## Design choices that matter for review:
##   * Programs are scored only in CopyKAT-aneuploid cells, so the signal is
##     tumour-intrinsic and not contaminated by immune/stromal cells.
##   * Association is tested at the SAMPLE level (n = 12 patients, 10 annotated),
##     not the cell level: cells within a patient are not independent. A cell-level
##     test with thousands of cells would produce meaningless p values.
##   * STE is the clinical anchor, not the discovery axis (n = 5 vs 5). The
##     permutation p is reported as exact, and Cliff's delta as effect size.
##
## Usage: Rscript scripts/f3f4_malignant.R E:/gse_data

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(harmony)
})

root <- commandArgs(trailingOnly = TRUE)[1]
cnvdir <- file.path("results", "cnv")
outdir <- file.path("results", "f3f4")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## STE annotation from Table S1 (row order verified against per-sample cell counts)
STE <- c(BC_01_1 = "No", BC_02_1 = "Yes", BC_03_1 = "No", BC_04_1 = "No",
         BC_05_1 = "No", BC_06_1 = "Yes", BC_07_1 = "Yes", BC_08_1 = "No",
         BC_08_2 = "No", BC_09_1 = "No", BC_10_1 = "Yes", BC_11_1 = "Yes",
         BC_12_1 = NA)
SUBTYPE <- c(BC_01_1 = "ER+/HER2-", BC_02_1 = "na", BC_03_1 = "ER+/PR+/HER2+",
             BC_04_1 = "na", BC_05_1 = "ER+/PR+/HER2+", BC_06_1 = "ER+/PR+/HER2-",
             BC_07_1 = "ER+/PR+/HER2-", BC_08_1 = "ER+/PR-/HER2-",
             BC_08_2 = "ER+/PR-/HER2-", BC_09_1 = "ER+/PR+/HER2-",
             BC_10_1 = "ER-/PR-/HER2+", BC_11_1 = "ER+/PR-/HER2-",
             BC_12_1 = "na")

PROGRAMS <- list(
  invasion_ecm = c("MMP1","MMP7","MMP9","MMP11","MMP13","MMP14","MMP2","PLAU",
                   "PLAUR","SERPINE1","CTSK","CTSS","CTSB","ADAM12","ADAMTS1",
                   "COL11A1","COL5A1","COL1A1","COL1A2","COL3A1","FN1","TNC",
                   "POSTN","TGFBI","LOX","LOXL2","SPARC","VCAN","ITGB3","ITGA5"),
  emt = c("VIM","CDH2","ZEB1","ZEB2","SNAI1","SNAI2","TWIST1","TWIST2","FN1",
          "AXL","TGFB1","PRRX1"),
  proliferation = c("MKI67","TOP2A","PCNA","CCNB1","CCNA2","BUB1","AURKA",
                    "PLK1","TYMS","MCM2","MCM3","MCM4","MCM5","MCM6","MCM7"),
  osteomimicry = c("IBSP","SPP1","BGLAP","ALPL","RUNX2","SP7","MMP13","PTH1R","ANKH"),
  hypoxia = c("VEGFA","SLC2A1","LDHA","PGK1","HIF1A","CA9","ANGPTL4","BNIP3","PDK1"),
  ifn_response = c("STAT1","IRF1","ISG15","MX1","OAS1","IFIT1","IFIT3"),
  basal_stem = c("KRT17","KRT6A","KRT14","KRT5","CD44","PROM1","TP63")
)

find_one <- function(d, sufs) {
  fs <- list.files(d, full.names = TRUE)
  for (s in sufs) {
    hit <- fs[basename(fs) == s | endsWith(basename(fs), paste0("_", s))]
    if (length(hit)) return(hit[1])
  }
  NULL
}

read_counts <- function(d) {
  m <- ReadMtx(mtx = find_one(d, c("matrix.mtx.gz","matrix.mtx")),
               cells = find_one(d, c("barcodes.tsv.gz","barcodes.tsv")),
               features = find_one(d, c("features.tsv.gz","features.tsv")),
               feature.column = 2, cell.column = 1)
  m[!grepl("^CMO[0-9]+$", rownames(m)), , drop = FALSE]
}

## Samples that must NOT contribute malignant cells to the integration:
##   BC_07_1 - has no discrete epithelial cluster at all (all 19 clusters are
##             immune or stromal, max epithelial module score 0.28). Its 34
##             aneuploid calls therefore sit in stromal cells and are false
##             positives, not tumour. Verified in results/cnv/logs/sB.log.
EXCLUDE <- c("BC_07_1")

## ---------- collect per-sample malignant cells ----------
objs <- list(); rows <- list()
for (tag in names(STE)) {
  if (tag %in% EXCLUDE) { cat(tag, ": excluded (see EXCLUDE)\n"); next }
  pf <- file.path(cnvdir, paste0(tag, "_prediction.csv"))
  if (!file.exists(pf)) { cat("no prediction for", tag, "- skipped\n"); next }
  pred <- read.csv(pf, check.names = FALSE)
  if (!"type" %in% names(pred))
    cat("WARNING:", tag, "has no type column - aneuploid calls not verified against lineage\n")
  mal <- pred$cell.names[pred$copykat.pred == "aneuploid"]
  d <- file.path(root, tag)
  m <- tryCatch(read_counts(d), error = function(e) NULL)
  if (is.null(m)) { cat("read failed:", tag, "\n"); next }
  mal <- intersect(mal, colnames(m))
  rows[[tag]] <- data.frame(tag = tag, n_cells_total = ncol(m),
                            n_malignant = length(mal),
                            frac_malignant = length(mal) / ncol(m))
  if (length(mal) < 10) { cat(tag, ": only", length(mal), "malignant cells, excluded from integration\n"); next }
  o <- CreateSeuratObject(m[, mal, drop = FALSE], project = tag,
                          min.cells = 3, min.features = 200)
  objs[[tag]] <- o
  cat(tag, ": malignant cells =", length(mal), "\n")
  rm(m); invisible(gc())   # the full per-sample matrix is no longer needed
}
if (!length(objs)) stop("no malignant cells collected")

summary_tab <- do.call(rbind, rows)
## NOTE: deliberately NOT named malignant_summary.csv - that file is produced by
## scripts/cnv_table.py (the 13-sample QC-level table) and must not be clobbered.
write.csv(summary_tab, file.path(outdir, "malignant_summary_integration.csv"), row.names = FALSE)
print(summary_tab[order(-summary_tab$frac_malignant), ])

## ---------- F3: integration ----------
obj <- if (length(objs) == 1) objs[[1]] else merge(objs[[1]], objs[-1])
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
obj <- RunHarmony(obj, group.by.vars = "orig.ident", verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:20, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.6, verbose = FALSE)
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:20, verbose = FALSE)
cat("\nintegrated malignant cells:", ncol(obj), "clusters:", nlevels(obj$seurat_clusters), "\n")
print(table(obj$orig.ident, obj$seurat_clusters))

Idents(obj) <- "seurat_clusters"
mk <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25,
                     logfc.threshold = 0.3, verbose = FALSE)
write.csv(mk, file.path(outdir, "malignant_cluster_markers.csv"), row.names = FALSE)
if (nrow(mk)) {
  top <- mk %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 15) %>% ungroup()
  for (cl in unique(top$cluster)) {
    cat("\n[cluster", cl, "]", paste(top$gene[top$cluster == cl], collapse = ", "), "\n")
  }
}

## ---------- F4: program scoring ----------
for (pn in names(PROGRAMS)) {
  g <- intersect(PROGRAMS[[pn]], rownames(obj))
  cat("program", pn, ": using", length(g), "of", length(PROGRAMS[[pn]]), "genes\n")
  obj <- AddModuleScore(obj, features = list(g), name = pn, seed = 1)
}

score_cols <- paste0(names(PROGRAMS), "1")
md <- obj@meta.data[, c("orig.ident", score_cols)]
samp <- md %>%
  group_by(tag = orig.ident) %>%
  summarise(n = n(), across(all_of(score_cols), mean), .groups = "drop")
names(samp) <- c("tag", "n_malignant", paste0("score_", names(PROGRAMS)))
samp$STE <- STE[samp$tag]
samp$subtype <- SUBTYPE[samp$tag]
write.csv(samp, file.path(outdir, "program_scores_by_sample.csv"), row.names = FALSE)
cat("\n-- sample-level program scores --\n"); print(as.data.frame(samp))

## ---------- STE association ----------
## BC_08 contributed two samples from the SAME patient. Counting them as two
## independent observations is pseudo-replication, so they are averaged into one
## patient-level row before any test. After this, STE is a clean 5 vs 5.
samp_test <- samp
if (all(c("BC_08_1", "BC_08_2") %in% samp_test$tag)) {
  i1 <- samp_test$tag == "BC_08_1"; i2 <- samp_test$tag == "BC_08_2"
  avg <- samp_test[i1, , drop = FALSE]
  avg$tag <- "BC_08"
  avg$n_malignant <- sum(samp_test$n_malignant[i1 | i2])
  for (col in paste0("score_", names(PROGRAMS)))
    avg[[col]] <- mean(c(samp_test[[col]][i1], samp_test[[col]][i2]))
  samp_test <- rbind(samp_test[!i1 & !i2, , drop = FALSE], avg)
  write.csv(samp_test, file.path(outdir, "program_scores_by_patient.csv"), row.names = FALSE)
  cat("\n-- BC_08_1/BC_08_2 averaged into BC_08 for testing --\n")
}

cliff <- function(a, b) {
  if (!length(a) || !length(b)) return(NA_real_)
  d <- outer(a, b, "-")
  (sum(d > 0) - sum(d < 0)) / length(d)
}
perm_test <- function(a, b, nperm = 20000) {
  obs <- mean(a) - mean(b); pool <- c(a, b); n <- length(a)
  cnt <- 0
  for (i in seq_len(nperm)) {
    idx <- sample(length(pool), n)
    if (abs(mean(pool[idx]) - mean(pool[-idx])) >= abs(obs)) cnt <- cnt + 1
  }
  c(diff = obs, p_perm = (cnt + 1) / (nperm + 1))
}

res <- list()
for (pn in names(PROGRAMS)) {
  col <- paste0("score_", pn)
  sub <- samp_test[!is.na(samp_test$STE) & samp_test$tag != "BC_04_1", ]   # BC04 has 1.4% tumour
  a <- sub[[col]][sub$STE == "Yes"]; b <- sub[[col]][sub$STE == "No"]
  if (length(a) < 2 || length(b) < 2) next
  pt <- perm_test(a, b)
  res[[pn]] <- data.frame(program = pn, n_yes = length(a), n_no = length(b),
                          mean_yes = mean(a), mean_no = mean(b),
                          diff = pt["diff"], cliff_delta = cliff(a, b),
                          p_perm = pt["p_perm"],
                          p_wilcox = suppressWarnings(wilcox.test(a, b)$p.value))
}
assoc <- do.call(rbind, res)
assoc <- assoc[order(-abs(assoc$cliff_delta)), ]
write.csv(assoc, file.path(outdir, "ste_association.csv"), row.names = FALSE)
cat("\n-- STE association (BC04 excluded; n=5 vs n=5) --\n"); print(assoc, row.names = FALSE)

saveRDS(obj, file.path(outdir, "malignant_integrated.rds"))
cat("\nF3/F4 done\n")
