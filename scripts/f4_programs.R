## F4: score a priori biological programs in the malignant cells and test their
## association with the radiological phenotype STE (soft tissue extension).
##
## Usage: Rscript scripts/f4_programs.R
## Input : results/f3f4/malignant_integrated.rds  (from scripts/f3_integrate.R)
## Output: results/f3f4/program_scores_by_sample.csv
##         results/f3f4/program_scores_by_patient.csv
##         results/f3f4/program_scores_by_cluster.csv
##         results/f3f4/ste_association.csv
##
## Design choices that matter for review:
##   * Association is tested at the SAMPLE level, never the cell level: thousands
##     of cells from 9 patients are not independent observations, and a cell-level
##     test would return meaningless p values.
##   * BC_04_1 is excluded from the test (tumour content 1.4%, only 29 malignant
##     cells) but kept in the integration and in the descriptive tables.
##   * BC_08_1 and BC_08_2 are two samples from ONE patient, so they are averaged
##     into one patient-level row before testing (no pseudo-replication).
##   * Program scores are module scores on the tumour cells only. They are
##     descriptive axes, not validated signatures; the STE test is an anchor, not
##     a discovery claim, because after exclusions n is 4 vs 5.

suppressPackageStartupMessages({
  library(Seurat); library(dplyr)
})

outdir <- file.path("results", "f3f4")
## prefer the lineage-audited object (scripts/f3b_lineage_audit.R removes the
## erythroid / fibroblast / pDC clusters that CopyKAT mis-called as aneuploid)
rds <- file.path(outdir, "malignant_integrated_clean.rds")
if (!file.exists(rds)) rds <- file.path(outdir, "malignant_integrated.rds")
cat("using", basename(rds), "\n")
obj <- readRDS(rds)
cat("loaded:", ncol(obj), "malignant cells from",
    length(unique(obj$orig.ident)), "samples\n")

STE <- c(BC_01_1 = "No", BC_02_1 = "Yes", BC_03_1 = "No", BC_04_1 = "No",
         BC_05_1 = "No", BC_06_1 = "Yes", BC_07_1 = "Yes", BC_08_1 = "No",
         BC_08_2 = "No", BC_09_1 = "No", BC_10_1 = "Yes", BC_11_1 = "Yes",
         BC_12_1 = NA)
SUBTYPE <- c(BC_01_1 = "ER+/HER2-", BC_02_1 = "NA", BC_03_1 = "ER+/PR+/HER2+",
             BC_04_1 = "NA", BC_05_1 = "ER+/PR+/HER2+", BC_06_1 = "ER+/PR+/HER2-",
             BC_07_1 = "ER+/PR+/HER2-", BC_08_1 = "ER+/PR-/HER2-",
             BC_08_2 = "ER+/PR-/HER2-", BC_09_1 = "ER+/PR+/HER2-",
             BC_10_1 = "ER-/PR-/HER2+", BC_11_1 = "ER+/PR-/HER2-",
             BC_12_1 = "NA")

PROGRAMS <- list(
  ## bone-relevant: cortical breakthrough / matrix degradation
  invasion_ecm = c("MMP1","MMP7","MMP9","MMP11","MMP13","MMP14","MMP2","PLAU",
                   "PLAUR","SERPINE1","CTSK","CTSS","CTSB","ADAM12","ADAMTS1",
                   "COL11A1","COL5A1","COL1A1","COL1A2","COL3A1","FN1","TNC",
                   "POSTN","TGFBI","LOX","LOXL2","SPARC","VCAN","ITGB3","ITGA5"),
  emt = c("VIM","CDH2","ZEB1","ZEB2","SNAI1","SNAI2","TWIST1","TWIST2","FN1",
          "AXL","TGFB1","PRRX1"),
  osteomimicry = c("IBSP","SPP1","BGLAP","ALPL","RUNX2","SP7","MMP13","PTH1R","ANKH"),
  ## controls / alternative explanations
  proliferation = c("MKI67","TOP2A","PCNA","CCNB1","CCNA2","BUB1","AURKA",
                    "PLK1","TYMS","MCM2","MCM3","MCM4","MCM5","MCM6","MCM7"),
  hypoxia = c("VEGFA","SLC2A1","LDHA","PGK1","HIF1A","CA9","ANGPTL4","BNIP3","PDK1"),
  ifn_response = c("STAT1","IRF1","ISG15","MX1","OAS1","IFIT1","IFIT3"),
  basal_stem = c("KRT17","KRT6A","KRT14","KRT5","CD44","PROM1","TP63")
)

for (pn in names(PROGRAMS)) {
  g <- intersect(PROGRAMS[[pn]], rownames(obj))
  cat(sprintf("program %-14s using %2d/%2d genes\n", pn, length(g),
              length(PROGRAMS[[pn]])))
  obj <- AddModuleScore(obj, features = list(g), name = pn, seed = 1)
}
score_cols <- paste0(names(PROGRAMS), "1")

## ---------- sample level ----------
md <- obj@meta.data[, c("orig.ident", "seurat_clusters", score_cols)]
samp <- md %>%
  group_by(tag = orig.ident) %>%
  summarise(n_malignant = n(), across(all_of(score_cols), mean), .groups = "drop")
names(samp) <- c("tag", "n_malignant", paste0("score_", names(PROGRAMS)))
samp$STE <- STE[samp$tag]
samp$subtype <- SUBTYPE[samp$tag]
write.csv(samp, file.path(outdir, "program_scores_by_sample.csv"), row.names = FALSE)
cat("\n-- sample-level program scores --\n")
print(as.data.frame(samp[, c("tag", "STE", "n_malignant",
                             paste0("score_", names(PROGRAMS)))]), digits = 3)

## ---------- cluster level (descriptive, for the F4 figure) ----------
clu <- md %>%
  group_by(cluster = seurat_clusters) %>%
  summarise(n = n(), across(all_of(score_cols), mean), .groups = "drop")
names(clu) <- c("cluster", "n", paste0("score_", names(PROGRAMS)))
n_by_samp <- as.data.frame.matrix(table(md$seurat_clusters, md$orig.ident))
## table() sorts row names lexicographically; align to clu$cluster explicitly
n_by_samp <- n_by_samp[as.character(clu$cluster), , drop = FALSE]
clu$n_samples_present <- apply(n_by_samp, 1, function(v) sum(v > 0))
clu$top_sample <- colnames(n_by_samp)[apply(n_by_samp, 1, which.max)]
clu$top_sample_frac <- apply(n_by_samp, 1, max) / rowSums(n_by_samp)
write.csv(clu, file.path(outdir, "program_scores_by_cluster.csv"), row.names = FALSE)
cat("\n-- cluster-level program scores --\n")
print(as.data.frame(clu), digits = 3)

## ---------- patient level: collapse the two BC_08 samples ----------
samp_test <- samp
if (all(c("BC_08_1", "BC_08_2") %in% samp_test$tag)) {
  i1 <- samp_test$tag == "BC_08_1"; i2 <- samp_test$tag == "BC_08_2"
  avg <- samp_test[i1, , drop = FALSE]
  avg$tag <- "BC_08"
  avg$n_malignant <- sum(samp_test$n_malignant[i1 | i2])
  for (col in paste0("score_", names(PROGRAMS)))
    avg[[col]] <- mean(c(samp_test[[col]][i1], samp_test[[col]][i2]))
  samp_test <- rbind(samp_test[!i1 & !i2, , drop = FALSE], avg)
  write.csv(samp_test, file.path(outdir, "program_scores_by_patient.csv"),
            row.names = FALSE)
  cat("\nBC_08_1/BC_08_2 averaged into one patient row\n")
}

## ---------- STE association ----------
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

sub <- samp_test[!is.na(samp_test$STE) & samp_test$tag != "BC_04_1", ]
cat("\ntest set:", nrow(sub), "patients;",
    sum(sub$STE == "Yes"), "STE+ vs", sum(sub$STE == "No"), "STE-\n")

res <- list()
for (pn in names(PROGRAMS)) {
  col <- paste0("score_", pn)
  a <- sub[[col]][sub$STE == "Yes"]; b <- sub[[col]][sub$STE == "No"]
  if (length(a) < 2 || length(b) < 2) next
  pt <- perm_test(a, b)
  res[[pn]] <- data.frame(program = pn, n_yes = length(a), n_no = length(b),
                          mean_yes = mean(a), mean_no = mean(b),
                          diff = pt["diff"], cliff_delta = cliff(a, b),
                          p_perm = pt["p_perm"],
                          p_wilcox = suppressWarnings(
                            wilcox.test(a, b)$p.value))
}
assoc <- do.call(rbind, res)
assoc <- assoc[order(-abs(assoc$cliff_delta)), ]
rownames(assoc) <- NULL
write.csv(assoc, file.path(outdir, "ste_association.csv"), row.names = FALSE)
cat("\n-- STE association (BC_04 excluded, BC_08 collapsed) --\n")
print(assoc, digits = 3, row.names = FALSE)
cat("\nF4 done\n")
