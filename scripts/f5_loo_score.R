## F5 step 1c: remove the circularity in the candidate ranking.
##
## The invasion program score is built from 30 genes, so a program gene is
## partly correlated with its own score by construction. For every program gene
## the score is therefore rebuilt WITHOUT that gene, and the correlation is
## recomputed. Only genes that still rank high are real co-regulation rather
## than self-inclusion.
##
## Usage: Rscript scripts/f5_loo_score.R
## Output: results/f5/loo_program_corr.csv

suppressPackageStartupMessages({ library(Seurat); library(dplyr) })

outdir <- file.path("results", "f5")
obj <- readRDS(file.path("results", "f3f4", "malignant_integrated_clean.rds"))

INVASION <- c("MMP1","MMP7","MMP9","MMP11","MMP13","MMP14","MMP2","PLAU",
              "PLAUR","SERPINE1","CTSK","CTSS","CTSB","ADAM12","ADAMTS1",
              "COL11A1","COL5A1","COL1A1","COL1A2","COL3A1","FN1","TNC",
              "POSTN","TGFBI","LOX","LOXL2","SPARC","VCAN","ITGB3","ITGA5")
GENES <- intersect(INVASION, rownames(obj))
dat <- GetAssayData(obj, assay = "RNA", layer = "data")
X <- as.matrix(dat[GENES, , drop = FALSE])
samp <- obj$orig.ident

cor_vec <- function(X, s) {
  X <- X - rowMeans(X); s <- s - mean(s)
  den <- sqrt(rowSums(X^2) * sum(s^2)); den[den == 0] <- NA
  as.vector(X %*% s) / den
}

set.seed(1)
score_excl <- function(g) {
  rest <- setdiff(GENES, g)
  ## rank-based module score: mean z-scored expression of the remaining genes
  Z <- t(scale(t(X[rest, , drop = FALSE])))
  Z[is.na(Z)] <- 0
  colMeans(Z)
}

res <- list()
for (g in GENES) {
  s <- score_excl(g)
  rsum <- 0; cnt <- 0
  for (sm in names(which(table(samp) >= 50))) {
    idx <- which(samp == sm)
    rv <- cor_vec(matrix(X[g, idx], nrow = 1), s[idx])
    if (is.finite(rv)) { rsum <- rsum + rv; cnt <- cnt + 1 }
  }
  res[[g]] <- data.frame(gene = g, r_within_loo = rsum / cnt,
                         n_samples = cnt,
                         pct_expressing = mean(X[g, ] > 0),
                         mean_expr = mean(X[g, ]))
}
res <- do.call(rbind, res)
res <- res[order(-res$r_within_loo), ]
rownames(res) <- NULL
write.csv(res, file.path(outdir, "loo_program_corr.csv"), row.names = FALSE)
cat("-- correlation with the invasion program EXCLUDING each gene itself --\n")
print(res, digits = 3, row.names = FALSE)
cat("\nF5 step1c done\n")
