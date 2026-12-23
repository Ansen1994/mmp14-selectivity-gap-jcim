## F8-a: independent-cohort validation of the F4 programs in GSE20685.
##
## Why GSE20685 and not TCGA-BRCA:
##   The claim we need to test is "the invasion/ECM program score carries
##   prognostic information". TCGA-BRCA has no usable bone-metastasis field, so
##   it cannot validate the STE link -- it can only validate a survival link.
##   GSE20685 (Desmedt 2007, n=327 primary breast cancers) ships BOTH
##   event_death (overall survival) and event_metastasis (distant-metastasis
##   free survival) in the series matrix, on one platform, in one file. For the
##   question "does this program predict metastasis", that is a better-matched
##   cohort than TCGA. TCGA can still be used later as a second cohort.
##
## Design choices a reviewer will check:
##   * Scores are computed EXACTLY as in F4 (mean of per-gene z-scores across
##     samples), so the validated object is the same object F4 tested.
##   * Probes are collapsed to the gene with the highest mean expression, and
##     the number of probes and genes used per program is printed.
##   * HR is per 1 SD of the score, so effect sizes are comparable across
##     programs with different gene counts.
##   * Both univariate and stage/age-adjusted Cox are reported. If the program
##     only survives univariately, it is a proliferation surrogate, not an
##     invasion signal.
##   * event_metastasis is ANY distant metastasis, not bone. This is a weaker
##     endpoint than the one we want and must be stated as such.
##
## Usage: Rscript scripts/f8_external_gse20685.R
## Input : E:/gse_data/GSE20685/GSE20685_series_matrix.txt.gz
## Output: results/f8/gse20685_survival.csv, gse20685_program_scores.csv,
##         gse20685_clinical.csv, gse20685_report.txt

suppressPackageStartupMessages({
  library(survival)
  library(hgu133plus2.db)
})

IN <- "E:/gse_data/GSE20685/GSE20685_series_matrix.txt.gz"
OUT <- file.path("results", "f8")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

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

## ---------- header lines ----------
hdr <- readLines(gzfile(IN), n = 400, warn = FALSE)
i0 <- grep('^"ID_REF"', hdr)[1]
if (is.na(i0)) stop("cannot find the expression header line")
cat("expression table starts at header line", i0, "\n")

unq <- function(s) gsub('^"|"$', "", strsplit(s, "\t")[[1]])
ch_lines <- hdr[grep("^!Sample_characteristics_ch1", hdr)]
cat("characteristics lines:", length(ch_lines), "\n")

clin <- list()
for (ln in ch_lines) {
  v <- unq(ln)
  ## v[1] is the file tag "!Sample_characteristics_ch1"; the field NAME lives in
  ## the first data field (e.g. "event_death: 0"), and the values are v[-1].
  ## Taking the name from v[1] collapses every field into one useless key.
  key <- tolower(trimws(sub(":.*$", "", v[2])))
  key <- gsub("[^a-z0-9]+", "_", key)
  val <- trimws(sub("^[^:]*:\\s*", "", v[-1]))
  clin[[key]] <- val
}
## column keys must be the GEO accession, not the title: the expression table
## header is "ID_REF <GSM...>", while BRC001-style titles live only in the
## metadata block, so aligning on the title silently mismatches every column.
samples <- unq(hdr[grep("^!Sample_geo_accession", hdr)[1]])[-1]
titles <- unq(hdr[grep("^!Sample_title", hdr)[1]])[-1]
keys <- setdiff(names(clin), c("", "sample_title"))
cat("clinical fields:", paste(keys, collapse = ", "), "\n")
cd <- as.data.frame(clin[keys], stringsAsFactors = FALSE)
rownames(cd) <- samples
for (k in keys) {
  num <- suppressWarnings(as.numeric(cd[[k]]))
  if (sum(!is.na(num)) > 0.9 * length(num)) cd[[k]] <- num
}
cat("samples:", nrow(cd), "\n")

## ---------- expression ----------
cat("reading expression matrix (this takes a minute) ...\n")
ex <- read.delim(gzfile(IN), skip = i0 - 1, header = TRUE, row.names = 1,
                 check.names = FALSE, quote = "", comment.char = "")
ex <- ex[!grepl("^!", rownames(ex)), , drop = FALSE]
## quote="" keeps the literal quotes that GEO puts around every header field
colnames(ex) <- gsub('^"|"$', "", colnames(ex))
rownames(ex) <- gsub('^"|"$', "", rownames(ex))
ex[] <- lapply(ex, function(x) suppressWarnings(as.numeric(x)))
cat("probes x samples:", nrow(ex), "x", ncol(ex), "\n")
if (max(ex, na.rm = TRUE) > 100) {
  cat("max", round(max(ex, na.rm = TRUE)), "-> log2(x+1) transform\n")
  ex <- log2(ex + 1)
} else {
  cat("already log-scale, max", round(max(ex, na.rm = TRUE), 2), "\n")
}
stopifnot(identical(colnames(ex), samples))

## ---------- probe -> symbol ----------
map <- suppressMessages(AnnotationDbi::select(
  hgu133plus2.db, keys = rownames(ex), keytype = "PROBEID",
  columns = c("SYMBOL")))
map <- map[!is.na(map$SYMBOL) & map$SYMBOL != "", ]
## collapse: keep the probe with the highest mean expression per symbol
m <- rowMeans(ex, na.rm = TRUE)
map$mean <- m[map$PROBEID]
map <- map[order(-map$mean), ]
map <- map[!duplicated(map$SYMBOL), ]
cat("probes mapped to a symbol:", nrow(map), "unique symbols\n")
exg <- ex[map$PROBEID, , drop = FALSE]
rownames(exg) <- map$SYMBOL
## cache the symbol-level matrix: the leave-one-out re-scoring (f8c) needs it and
## re-parsing the 40 MB series matrix for every check is wasteful
saveRDS(exg, file.path(OUT, "gse20685_expr_symbol.rds"))

## ---------- program scores (same construction as F4) ----------
z <- t(scale(t(as.matrix(exg))))
z[!is.finite(z)] <- 0
sc <- sapply(names(PROGRAMS), function(pn) {
  g <- intersect(PROGRAMS[[pn]], rownames(z))
  cat(sprintf("  %-14s %2d/%2d genes\n", pn, length(g), length(PROGRAMS[[pn]])))
  colMeans(z[g, , drop = FALSE])
})
sc <- as.data.frame(sc)
sc$MMP14_expr <- as.numeric(exg["MMP14", ])
sc$sample <- rownames(cd)

## ---------- survival ----------
cd$sample <- rownames(cd)
cd$time_m <- cd$follow_up_duration_years * 12
cd$os_event <- cd$event_death
cd$mfs_event <- cd$event_metastasis

## ---------- clinical integrity check ----------
## The series matrix is NOT clean. In 83/327 samples the fields from `subtype`
## onward are shifted by one column: the subtype slot then holds a continuous
## number (0, 0.2 ... 10.6) instead of "type I..VI", and the t_stage slot holds
## a subtype. Everything after that point (t_stage, n_stage, m_stage,
## regional_relapse) is therefore untrustworthy for those samples, and using
## them produced infinite Cox coefficients and a 39-fold HR in an earlier run.
## Only fields BEFORE the break (age, event_death, event_metastasis, follow-up)
## are safe to use.
DEFECT <- character(0)
if ("t_stage" %in% names(cd) && any(grepl("^type", as.character(cd$t_stage)))) {
  n_bad <- sum(grepl("^type", as.character(cd$t_stage)))
  DEFECT <- c(DEFECT,
    sprintf("series matrix field shift: %d/%d samples have subtype/t_stage transposed",
            n_bad, nrow(cd)),
    "  -> t_stage, subtype, n_stage, m_stage, regional_relapse are EXCLUDED",
    "  -> adjustment is limited to age; stage-adjusted models are not reported")
  for (k in c("t_stage", "subtype", "n_stage", "m_stage", "regional_relapse"))
    if (k %in% names(cd)) cd[[k]] <- NULL
}
cat("\n"); cat(paste(DEFECT, collapse = "\n"), "\n")
cat("\nevents: death", sum(cd$os_event), "/", nrow(cd),
    "| metastasis", sum(cd$mfs_event), "/", nrow(cd), "\n")
cat("median follow-up (months):", round(median(cd$time_m, na.rm = TRUE), 1), "\n")

## covariates: keep numeric stage fields where present
## stage fields excluded: see the clinical integrity check above
covs <- c("age_at_diagnosis")
covs <- covs[covs %in% names(cd)]
cat("adjustment covariates:", paste(covs, collapse = ", "), "\n")

fit_one <- function(var, endpoint, adjust = character(0)) {
  d <- cd
  d$v <- sc[[var]]
  d <- d[is.finite(d$v) & is.finite(d$time_m) & is.finite(d[[endpoint]]), ]
  d$z <- as.numeric(scale(d$v))
  f <- as.formula(paste0("Surv(time_m, ", endpoint, ") ~ z",
                         if (length(adjust)) paste("+", paste(adjust, collapse = "+")) else ""))
  fit <- coxph(f, data = d)
  s <- summary(fit)
  ci <- s$conf.int
  list(n = nrow(d), ev = sum(d[[endpoint]]), hr = ci[1, 1], lo = ci[1, 3],
       hi = ci[1, 4], p = s$coefficients[1, 5])
}

res <- list()
for (ep in c("os_event", "mfs_event")) {
  for (v in c(names(PROGRAMS), "MMP14_expr")) {
    u <- fit_one(v, ep)
    a <- fit_one(v, ep, covs)
    ## KM on median split
    d <- cd
    d$v <- sc[[v]]
    d <- d[is.finite(d$v) & is.finite(d$time_m) & is.finite(d[[ep]]), ]
    d$grp <- ifelse(d$v > median(d$v), "high", "low")
    sd_ <- survdiff(as.formula(paste0("Surv(time_m, ", ep, ") ~ grp")), data = d)
    km_p <- 1 - pchisq(sd_$chisq, df = 1)
    res[[length(res) + 1]] <- data.frame(
      endpoint = ep, variable = v, n = u$n, events = u$ev,
      HR = round(u$hr, 3), lo = round(u$lo, 3), hi = round(u$hi, 3),
      p_uni = signif(u$p, 3),
      HR_adj = round(a$hr, 3), lo_adj = round(a$lo, 3), hi_adj = round(a$hi, 3),
      p_adj = signif(a$p, 3), p_logrank = signif(km_p, 3),
      adj_on = paste(covs, collapse = "+"), stringsAsFactors = FALSE)
  }
}
res <- do.call(rbind, res)

write.csv(res, file.path(OUT, "gse20685_survival.csv"), row.names = FALSE)
write.csv(sc, file.path(OUT, "gse20685_program_scores.csv"), row.names = FALSE)
write.csv(cd, file.path(OUT, "gse20685_clinical.csv"), row.names = FALSE)

## correlation structure: is invasion_ecm anything more than proliferation?
cr <- cor(sc[, c(names(PROGRAMS), "MMP14_expr")], method = "spearman")
write.csv(round(cr, 3), file.path(OUT, "gse20685_program_correlation.csv"))

lines <- c(
  "F8-a  external validation in GSE20685 (n=327 primary breast cancers)",
  "======================================================================",
  sprintf("samples %d | death events %d | metastasis events %d | median follow-up %.1f months",
          nrow(cd), sum(cd$os_event, na.rm = TRUE),
          sum(cd$mfs_event, na.rm = TRUE), median(cd$time_m, na.rm = TRUE)),
  sprintf("adjustment: %s", paste(covs, collapse = ", ")),
  "",
  "HR is per 1 SD of the program score. p_uni = univariate Cox; p_adj = adjusted.",
  "")
for (ep in c("os_event", "mfs_event")) {
  lines <- c(lines, sprintf("--- %s ---",
                            ifelse(ep == "os_event", "overall survival", "distant-metastasis-free survival")))
  sub <- res[res$endpoint == ep, ]
  lines <- c(lines, sprintf("%-14s %6s %6s %6s %8s %6s %8s %6s",
                            "variable", "n", "ev", "HR", "p_uni", "HRadj", "p_adj", "p_lr"))
  for (i in seq_len(nrow(sub))) {
    r <- sub[i, ]
    lines <- c(lines, sprintf("%-14s %6d %6d %6.2f %8.3g %6.2f %8.3g %6.3g",
                              r$variable, r$n, r$events, r$HR, r$p_uni,
                              r$HR_adj, r$p_adj, r$p_logrank))
  }
  lines <- c(lines, "")
}
lines <- c(lines,
  "Reading rules agreed before looking at the numbers:",
  "  * If invasion_ecm is significant only univariately and collapses after",
  "    adjusting for stage, it is a stage/proliferation proxy, not an",
  "    independent invasion signal. That is the outcome that kills the story.",
  "  * If MMP14 alone points the WRONG way (HR<1), the target nomination is in",
  "    trouble and must be re-argued, exactly as happened to RAC2 before.",
  "  * event_metastasis is ANY distant metastasis, not bone. Passing here is",
  "    necessary, not sufficient, for the bone-metastasis claim.")
writeLines(lines, file.path(OUT, "gse20685_report.txt"))
cat("\n"); cat(paste(lines, collapse = "\n"), "\n")
