## F9-i: run the second-cohort statistic inside the discovery cohort itself.
##
## Why. f9h reports, for GSE176078, a patient-level r of about 0.54 between MMP14
## and the 29-gene invasion score -- lower than the 0.758 of GSE20685 and far
## lower than the 0.95 of the bulk arm of the same cohort. Before that difference
## is written up as a cohort effect, the pipeline has to be shown to reproduce the
## known answer where the answer is known. If this file also returns about 0.5,
## the number is a property of patient-level pseudobulk with eleven tumours and
## says nothing about GSE176078; if it returns 0.8 or more, the GSE176078 value is
## a genuine difference in that cohort and must be discussed as such.
##
## Deliberately the same statistic as f9h:
##   pseudobulk = mean of the log-normalised value over a patient's malignant cells
##   score      = mean of per-gene z-scores across patients, MMP14 excluded
##   test       = Spearman across patients
##
## Usage: Rscript scripts/f9i_discovery_replication.R
## Output: results/f9/discovery_pipeline_control.csv / .txt

suppressPackageStartupMessages({
  library(Seurat)
})

OBJ <- "results/f3f4/malignant_integrated_clean.rds"
OUT <- file.path("results", "f9")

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

obj <- readRDS(OBJ)
obj <- JoinLayers(obj)
cat(sprintf("object: %d genes x %d cells, %d samples\n",
            nrow(obj), ncol(obj), length(unique(obj$orig.ident))))

want <- unique(c("MMP14", unlist(PROGRAMS)))
have <- intersect(want, rownames(obj))
cat(sprintf("program genes found: %d/%d (missing: %s)\n", length(have), length(want),
            paste(setdiff(want, have), collapse = ",")))

M <- GetAssayData(obj, assay = "RNA", layer = "data")[have, , drop = FALSE]
lab <- obj$orig.ident
pb <- sapply(split(colnames(obj), lab), function(cells) {
  Matrix::rowMeans(M[, cells, drop = FALSE])
})
pb <- t(pb)                                  # patients x genes
cat(sprintf("pseudobulk: %d patients x %d genes\n", nrow(pb), ncol(pb)))

zscore <- function(X) {
  s <- apply(X, 2, sd)
  s[s == 0] <- 1
  sweep(sweep(X, 2, colMeans(X)), 2, s, "/")
}

score <- function(genes, drop_self = FALSE) {
  g <- intersect(genes, colnames(pb))
  if (drop_self) g <- setdiff(g, "MMP14")
  rowMeans(zscore(pb[, g, drop = FALSE]))
}

rows <- list()
for (p in names(PROGRAMS)) {
  s <- score(PROGRAMS[[p]], drop_self = (p == "invasion_ecm"))
  ct <- suppressWarnings(cor.test(pb[, "MMP14"], s, method = "spearman"))
  rows[[p]] <- data.frame(program = p, n_genes = sum(intersect(PROGRAMS[[p]],
                                                               colnames(pb)) != "MMP14"),
                          spearman_r = unname(ct$estimate), p = ct$p.value,
                          n_patients = nrow(pb))
}
res <- do.call(rbind, rows)
res <- res[order(-res$spearman_r), ]
print(res, row.names = FALSE, digits = 3)

## leave-one-patient-out on the core correlation: with eleven tumours a single
## patient can carry the whole result, and that has to be visible
inv <- score(PROGRAMS$invasion_ecm, drop_self = TRUE)
loo <- sapply(seq_len(nrow(pb)), function(i) {
  suppressWarnings(cor(pb[-i, "MMP14"], inv[-i], method = "spearman"))
})
cat(sprintf("\nleave-one-patient-out r: full %.3f, range %.3f-%.3f\n",
            cor(pb[, "MMP14"], inv, method = "spearman"), min(loo), max(loo)))

## The second cohort shows every programme correlating positively with every
## other, which would make any single r uninterpretable: MMP14 correlating with
## invasion means little if invasion correlates with proliferation. The same
## cross-programme matrix is therefore produced here. If the discovery cohort is
## orthogonal (invasion against proliferation near zero) and the second cohort is
## not, the difference is in the cohorts, not in MMP14.
S <- sapply(names(PROGRAMS), function(p) score(PROGRAMS[[p]], drop_self = (p == "invasion_ecm")))
S <- cbind(S, MMP14 = pb[, "MMP14"])
CM <- cor(S, method = "spearman")
cat("\ncross-programme Spearman, discovery cohort:\n")
print(round(CM, 2))
write.csv(round(CM, 3), file.path(OUT, "discovery_program_corrmatrix.csv"))

write.csv(res, file.path(OUT, "discovery_pipeline_control.csv"), row.names = FALSE)
write.csv(data.frame(patient = rownames(pb), MMP14 = pb[, "MMP14"], invasion29 = inv),
          file.path(OUT, "discovery_pseudobulk.csv"), row.names = FALSE)

sink(file.path(OUT, "discovery_pipeline_control.txt"))
cat("Discovery cohort (GSE266330, malignant cells, patient-level pseudobulk)\n")
cat("Same statistic as f9h, so the two cohorts can be compared directly.\n\n")
print(res, row.names = FALSE, digits = 3)
cat(sprintf("\nleave-one-patient-out: range %.3f-%.3f around %.3f\n",
            min(loo), max(loo), cor(pb[, "MMP14"], inv, method = "spearman")))
sink()
cat("\nwrote results/f9/discovery_pipeline_control.csv\n")
