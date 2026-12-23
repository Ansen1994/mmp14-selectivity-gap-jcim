## F5 step 4: gene-level evidence for the finalists.
##
## The program score is an aggregate; a reviewer will ask whether the nominated
## gene itself, measured directly, separates STE+ from STE- samples. This script
## answers that for the finalists, before and after removing the myeloid signal,
## and also reports how broadly the gene is expressed in malignant cells (a gene
## expressed in 3% of cells is a different proposition from one in 36%).
##
## Usage: Rscript scripts/f5e_target_stats.R
## Output: results/f5/target_gene_stats.csv

suppressPackageStartupMessages({ library(Seurat); library(dplyr) })

outdir <- file.path("results", "f5")
obj <- readRDS(file.path("results", "f3f4", "malignant_integrated_clean.rds"))
GENES <- c("CTSB", "CTSS", "PLAUR", "TGFBI", "MMP9", "MMP14", "MMP13", "MMP2",
           "SERPINA1", "ANXA1")
GENES <- intersect(GENES, rownames(obj))

MYELOID <- c("LYZ","CD68","CD14","AIF1","C1QA","C1QB","FPR1","MSR1","TYROBP",
             "FCER1G","CD74","HLA-DRA","HLA-DRB1","SRGN","LAPTM5","IFI30","CSF1R")
obj <- AddModuleScore(obj, features = list(intersect(MYELOID, rownames(obj))),
                      name = "myeloid", seed = 1)

STE <- c(BC_01_1 = "No", BC_02_1 = "Yes", BC_03_1 = "No", BC_04_1 = "No",
         BC_05_1 = "No", BC_06_1 = "Yes", BC_07_1 = "Yes", BC_08_1 = "No",
         BC_08_2 = "No", BC_09_1 = "No", BC_10_1 = "Yes", BC_11_1 = "Yes",
         BC_12_1 = NA)

dat <- GetAssayData(obj, assay = "RNA", layer = "data")
md <- obj@meta.data

## per-sample summaries
per <- data.frame(tag = as.character(obj$orig.ident), myeloid = md$myeloid1,
                  stringsAsFactors = FALSE)
for (g in GENES) per[[g]] <- as.numeric(dat[g, ])
samp <- per %>%
  group_by(tag) %>%
  summarise(n = n(), myeloid = mean(myeloid),
            across(all_of(GENES), mean), .groups = "drop") %>%
  as.data.frame(stringsAsFactors = FALSE)
for (g in GENES)
  samp[[paste0(g, "_pct")]] <- as.numeric(
    tapply(per[[g]] > 0, per$tag, mean)[samp$tag])
samp$STE <- STE[match(samp$tag, names(STE))]
cat("samples aggregated:", nrow(samp), "| STE annotated:",
    sum(!is.na(samp$STE)), "\n")
write.csv(samp, file.path(outdir, "target_expression_by_sample.csv"), row.names = FALSE)

## collapse BC_08 (same patient) and drop BC_04 (29 cells)
drop08 <- samp[!(samp$tag %in% c("BC_08_1", "BC_08_2")), ]
a <- samp[samp$tag == "BC_08_1", ]; b <- samp[samp$tag == "BC_08_2", ]
if (nrow(a) && nrow(b)) {
  m <- a; m$tag <- "BC_08"; m$n <- a$n + b$n
  for (col in c(GENES, paste0(GENES, "_pct"), "myeloid"))
    m[[col]] <- mean(c(a[[col]], b[[col]]))
  drop08 <- rbind(drop08, m)
}
sub <- drop08[!is.na(drop08$STE) & drop08$tag != "BC_04_1", ]
cat("test set:", nrow(sub), "patients;", sum(sub$STE == "Yes"), "STE+\n")

cliff <- function(a, b) {
  if (!length(a) || !length(b)) return(NA_real_)
  d <- outer(a, b, "-"); (sum(d > 0) - sum(d < 0)) / length(d)
}
perm <- function(a, b, nperm = 20000) {
  obs <- mean(a) - mean(b); pool <- c(a, b); n <- length(a); cnt <- 0
  for (i in seq_len(nperm)) {
    idx <- sample(length(pool), n)
    if (abs(mean(pool[idx]) - mean(pool[-idx])) >= abs(obs)) cnt <- cnt + 1
  }
  c(diff = obs, p = (cnt + 1) / (nperm + 1))
}

res <- list()
for (g in GENES) {
  raw <- sub[[g]]
  adj <- resid(lm(raw ~ sub$myeloid))
  a1 <- raw[sub$STE == "Yes"]; b1 <- raw[sub$STE == "No"]
  a2 <- adj[sub$STE == "Yes"];  b2 <- adj[sub$STE == "No"]
  p1 <- perm(a1, b1); p2 <- perm(a2, b2)
  res[[g]] <- data.frame(
    gene = g,
    pct_expr_all = round(mean(per[[g]] > 0), 3),
    mean_yes = round(mean(a1), 3), mean_no = round(mean(b1), 3),
    fold = round(mean(a1) / max(mean(b1), 1e-6), 2),
    cliff_raw = round(cliff(a1, b1), 2), p_raw = round(p1["p"], 3),
    cliff_adj = round(cliff(a2, b2), 2), p_adj = round(p2["p"], 3))
}
out <- do.call(rbind, res)
out <- out[order(-out$cliff_adj), ]
rownames(out) <- NULL
write.csv(out, file.path(outdir, "target_gene_stats.csv"), row.names = FALSE)
cat("\n-- gene-level STE contrast (raw and myeloid-adjusted) --\n")
print(out, row.names = FALSE)
cat("\nF5 step4 done\n")
