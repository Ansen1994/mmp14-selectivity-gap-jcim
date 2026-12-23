## F5 step 1b: is the invasion program actually tumour-intrinsic, or is it
## macrophage signal that leaked into the "malignant" compartment?
##
## Motive: the invasion_ecm program contains CTSB/CTSS/CTSK/MMP9, which are also
## high in macrophages, and F3 found one myeloid-contaminated cluster. If the
## program score simply tracks myeloid content, any target chosen from it would
## be a macrophage target masquerading as a tumour target.
##
## Two checks:
##   1. per cluster: myeloid score next to invasion score;
##   2. per sample: invasion score before and after removing the myeloid signal
##      (residual of a within-cell regression on the myeloid score), then the
##      STE contrast is recomputed on the adjusted values.
##
## Usage: Rscript scripts/f5b_myeloid_adjust.R
## Output: results/f5/myeloid_confound.csv, results/f5/ste_adjusted.csv

suppressPackageStartupMessages({ library(Seurat); library(dplyr) })

outdir <- file.path("results", "f5")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
obj <- readRDS(file.path("results", "f3f4", "malignant_integrated_clean.rds"))

INVASION <- c("MMP1","MMP7","MMP9","MMP11","MMP13","MMP14","MMP2","PLAU",
              "PLAUR","SERPINE1","CTSK","CTSS","CTSB","ADAM12","ADAMTS1",
              "COL11A1","COL5A1","COL1A1","COL1A2","COL3A1","FN1","TNC",
              "POSTN","TGFBI","LOX","LOXL2","SPARC","VCAN","ITGB3","ITGA5")
## myeloid panel deliberately EXCLUDES genes that sit in the invasion program,
## otherwise the adjustment would remove the signal of interest as well
MYELOID <- c("LYZ","CD68","CD14","AIF1","C1QA","C1QB","FPR1","MSR1","TYROBP",
             "FCER1G","CD74","HLA-DRA","HLA-DRB1","SRGN","LAPTM5","IFI30","CSF1R")

for (pn in c("invasion", "myeloid")) {
  g <- intersect(get(toupper(pn)), rownames(obj))
  obj <- AddModuleScore(obj, features = list(g), name = pn, seed = 1)
}
cat("invasion genes used:", sum(INVASION %in% rownames(obj)),
    "| myeloid genes used:", sum(MYELOID %in% rownames(obj)), "\n")

md <- obj@meta.data
cl <- md %>%
  group_by(cluster = seurat_clusters) %>%
  summarise(n = n(), invasion = mean(invasion1), myeloid = mean(myeloid1),
            .groups = "drop") %>%
  mutate(ratio = invasion / pmax(myeloid, 0.01))
print(as.data.frame(cl), digits = 3)
write.csv(cl, file.path(outdir, "cluster_invasion_vs_myeloid.csv"), row.names = FALSE)

r <- cor(md$invasion1, md$myeloid1)
cat("\ncell-level Pearson r(invasion, myeloid) =", round(r, 3), "\n")

## within-cell adjustment: residual of invasion on myeloid
fit <- lm(invasion1 ~ myeloid1, data = md)
md$invasion_adj <- resid(fit)
cat("adjustment slope on myeloid score =", round(coef(fit)[2], 3), "\n")

STE <- c(BC_01_1 = "No", BC_02_1 = "Yes", BC_03_1 = "No", BC_04_1 = "No",
         BC_05_1 = "No", BC_06_1 = "Yes", BC_07_1 = "Yes", BC_08_1 = "No",
         BC_08_2 = "No", BC_09_1 = "No", BC_10_1 = "Yes", BC_11_1 = "Yes",
         BC_12_1 = NA)

samp <- md %>%
  group_by(tag = orig.ident) %>%
  summarise(n = n(),
            invasion = mean(invasion1),
            myeloid = mean(myeloid1),
            invasion_adj = mean(invasion_adj), .groups = "drop")
samp$STE <- STE[samp$tag]
print(as.data.frame(samp), digits = 3)
write.csv(samp, file.path(outdir, "myeloid_confound.csv"), row.names = FALSE)

## collapse the two BC_08 samples (same patient) for testing
samp_t <- samp
i1 <- samp_t$tag == "BC_08_1"; i2 <- samp_t$tag == "BC_08_2"
if (any(i1) && any(i2)) {
  avg <- samp_t[i1, , drop = FALSE]
  avg$tag <- "BC_08"; avg$n <- sum(samp_t$n[i1 | i2])
  for (col in c("invasion", "myeloid", "invasion_adj"))
    avg[[col]] <- mean(c(samp_t[[col]][i1], samp_t[[col]][i2]))
  samp_t <- rbind(samp_t[!i1 & !i2, , drop = FALSE], avg)
}
sub <- samp_t[!is.na(samp_t$STE) & samp_t$tag != "BC_04_1", ]

cliff <- function(a, b) {
  if (!length(a) || !length(b)) return(NA_real_)
  d <- outer(a, b, "-")
  (sum(d > 0) - sum(d < 0)) / length(d)
}
perm <- function(a, b, nperm = 20000) {
  obs <- mean(a) - mean(b); pool <- c(a, b); n <- length(a); cnt <- 0
  for (i in seq_len(nperm)) {
    idx <- sample(length(pool), n)
    if (abs(mean(pool[idx]) - mean(pool[-idx])) >= abs(obs)) cnt <- cnt + 1
  }
  c(diff = obs, p = (cnt + 1) / (nperm + 1))
}

out <- list()
for (v in c("invasion", "myeloid", "invasion_adj")) {
  a <- sub[[v]][sub$STE == "Yes"]; b <- sub[[v]][sub$STE == "No"]
  pt <- perm(a, b)
  out[[v]] <- data.frame(measure = v, n_yes = length(a), n_no = length(b),
                         mean_yes = mean(a), mean_no = mean(b),
                         diff = pt["diff"], cliff = cliff(a, b), p_perm = pt["p"])
}
res <- do.call(rbind, out)
rownames(res) <- NULL
write.csv(res, file.path(outdir, "ste_adjusted.csv"), row.names = FALSE)
cat("\n-- STE contrast before / after removing the myeloid signal --\n")
print(res, digits = 3, row.names = FALSE)
cat("\nF5 step1b done\n")
