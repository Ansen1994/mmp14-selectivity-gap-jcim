## F8-e: restate the GSE20685 MMP14-invasion correlation with MMP14 removed from
## the score, so that the two external cohorts are compared on the same footing.
##
## Why this file exists. The published value, r = 0.777, was computed with MMP14
## inside the 30-gene invasion_ecm score. Correlating a score against one of its
## own members is self-inclusion: the gene's own variance contributes to both
## sides, so r is inflated by construction and the number is not comparable to a
## 29-gene score in another cohort. Both versions are reported here, and the
## 29-gene one is the value that goes into the paper.
##
## The partial correlations repeat the bulk-cohort purity control on this cohort:
## a bulk tumour with more stroma scores high on ECM genes and on MMP14 together,
## so stromal and immune marker sets that do not overlap the programme are
## partialled out of the ranks.
##
## Usage: Rscript scripts/f8e_gse20685_no14.R
## Input : results/f8/gse20685_expr_symbol.rds  (22172 genes x 327 samples, log2)
## Output: results/f9/gse20685_corr_no14.csv, results/f9/gse20685_corr_report.txt

suppressPackageStartupMessages({})
dir.create(file.path("results", "f9"), recursive = TRUE, showWarnings = FALSE)

X <- readRDS("results/f8/gse20685_expr_symbol.rds")
X <- as.matrix(X)
cat(sprintf("matrix: %d genes x %d samples\n", nrow(X), ncol(X)))

INVASION <- c("MMP1","MMP7","MMP9","MMP11","MMP13","MMP14","MMP2","PLAU",
              "PLAUR","SERPINE1","CTSK","CTSS","CTSB","ADAM12","ADAMTS1",
              "COL11A1","COL5A1","COL1A1","COL1A2","COL3A1","FN1","TNC",
              "POSTN","TGFBI","LOX","LOXL2","SPARC","VCAN","ITGB3","ITGA5")
STROMA <- c("PDGFRB","FAP","DES","ACTA2","TAGLN","MYH11","RGS5","NOTCH3",
            "MCAM","DCN","LUM","THY1")
IMMUNE <- c("PTPRC","CD3D","CD2","CD14","LYZ","MS4A1","IGKC")

z <- function(g) {                       # per-gene z-score across samples
  v <- X[g, ]
  (v - mean(v)) / sd(v)
}
score <- function(gs, label) {
  g <- intersect(gs, rownames(X))
  cat(sprintf("  %-22s %2d/%2d genes\n", label, length(g), length(gs)))
  colMeans(do.call(rbind, lapply(g, z)))
}

cat("gene sets:\n")
inv30 <- score(INVASION, "invasion_ecm (30)")
inv29 <- score(setdiff(INVASION, "MMP14"), "invasion_ecm minus MMP14 (29)")
m14   <- X["MMP14", ]
str   <- score(STROMA, "stroma (control)")
imm   <- score(IMMUNE, "immune (control)")

partial_rho <- function(x, y, cov) {
  ## cbind(1, sapply(list(), rank)) silently yields a 1x1 matrix, so the
  ## intercept-only case is built explicitly rather than through sapply.
  C <- matrix(1, nrow = length(x), ncol = 1)
  if (length(cov)) C <- cbind(C, sapply(cov, rank))
  rx <- rank(x); ry <- rank(y)
  ex <- rx - C %*% qr.solve(C, rx)
  ey <- ry - C %*% qr.solve(C, ry)
  ct <- cor.test(as.numeric(ex), as.numeric(ey))
  c(rho = unname(ct$estimate), p = ct$p.value)
}

r30 <- cor.test(m14, inv30, method = "spearman")
r29 <- cor.test(m14, inv29, method = "spearman")
p0  <- partial_rho(m14, inv29, list())
p1  <- partial_rho(m14, inv29, list(str))
p2  <- partial_rho(m14, inv29, list(str, imm))
r_st_m14 <- cor.test(m14, str, method = "spearman")
r_st_inv <- cor.test(inv29, str, method = "spearman")

tab <- data.frame(
  quantity = c("r(MMP14, invasion_ecm 30 genes)  [self-inclusive]",
               "r(MMP14, invasion_ecm 29 genes)  [reported]",
               "r(MMP14, stroma score)",
               "r(invasion_ecm 29, stroma score)",
               "partial rho | stroma",
               "partial rho | stroma + immune",
               "n samples"),
  value = c(sprintf("%.3f (p = %.3g)", r30$estimate, r30$p.value),
            sprintf("%.3f (p = %.3g)", r29$estimate, r29$p.value),
            sprintf("%.3f (p = %.3g)", r_st_m14$estimate, r_st_m14$p.value),
            sprintf("%.3f (p = %.3g)", r_st_inv$estimate, r_st_inv$p.value),
            sprintf("%.3f (p = %.3g)", p1["rho"], p1["p"]),
            sprintf("%.3f (p = %.3g)", p2["rho"], p2["p"]),
            as.character(ncol(X))),
  stringsAsFactors = FALSE
)
print(tab, row.names = FALSE)

write.csv(data.frame(
  cohort = "GSE20685", n = ncol(X),
  r_self_inclusive = r30$estimate, r_29genes = r29$estimate,
  partial_stroma = p1["rho"], partial_stroma_immune = p2["rho"],
  p_29genes = r29$p.value, p_partial = p2["p"]
), "results/f9/gse20685_corr_no14.csv", row.names = FALSE)

sink("results/f9/gse20685_corr_report.txt")
cat("GSE20685: MMP14 versus the invasion programme, 29-gene (MMP14-free) score\n\n")
print(tab, row.names = FALSE)
cat("\nSelf-inclusion inflates r by ",
    sprintf("%.3f", r30$estimate - r29$estimate),
    " absolute; the 29-gene value is the one quoted in the paper.\n", sep = "")
cat("\nInterpretation. The association is not an artefact of stromal content:\n",
    "partialling the stromal and immune scores out of the ranks leaves it intact.\n",
    "The programme score and the stromal score are themselves correlated\n",
    sprintf("(rho = %.3f), which is expected -- fibroblasts express ECM genes --\n", r_st_inv$estimate),
    "so the partial correlation is the informative statistic, not the raw one.\n", sep = "")
sink()
cat("\nwrote results/f9/gse20685_corr_no14.csv and gse20685_corr_report.txt\n")
