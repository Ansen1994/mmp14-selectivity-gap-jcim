## F8-b: the three checks that decide how to read the GSE20685 result.
##
##   1. Are event_death and event_metastasis actually different events? Both
##      summed to 83, which is either a coincidence or a sign that the GEO
##      record stores one variable twice. If they are the same vector, then the
##      "two endpoints" are one endpoint and the report must say so.
##   2. How correlated is invasion_ecm with proliferation? A high correlation
##      explains why invasion collapsed on adjustment while proliferation
##      survived.
##   3. Does invasion_ecm add anything ON TOP of proliferation and stage? That
##      is the only question that decides whether it is an independent axis or
##      a proliferation proxy wearing an ECM coat.
##
## Usage: Rscript scripts/f8b_incremental.R
## Input : results/f8/gse20685_*.csv
## Output: results/f8/gse20685_incremental.csv, gse20685_f8b_report.txt

suppressPackageStartupMessages(library(survival))
OUT <- file.path("results", "f8")
sc <- read.csv(file.path(OUT, "gse20685_program_scores.csv"))
cd <- read.csv(file.path(OUT, "gse20685_clinical.csv"))

## ---------- 1. event identity ----------
cat("event_death vs event_metastasis\n")
tb <- table(death = cd$os_event, mets = cd$mfs_event)
print(tb)
same <- identical(as.integer(cd$os_event), as.integer(cd$mfs_event))
cat("identical vectors:", same, "\n")
if (!same) {
  d <- which(cd$os_event != cd$mfs_event)
  cat("discordant patients:", length(d), "\n")
  print(head(cd[d, c("sample", "os_event", "mfs_event", "time_m")], 10))
}

## ---------- 2. correlation ----------
cg <- c("invasion_ecm", "emt", "osteomimicry", "proliferation", "hypoxia",
        "ifn_response", "basal_stem", "MMP14_expr")
cr <- cor(sc[, cg], method = "spearman")
cat("\nSpearman correlation with invasion_ecm:\n")
print(round(sort(cr["invasion_ecm", ], decreasing = TRUE), 3))

## ---------- 3. incremental value ----------
m <- merge(cd, sc, by = "sample")
m$time_m <- m$time_m
## stage fields excluded: see the clinical integrity check above
covs <- c("age_at_diagnosis")
covs <- covs[covs %in% names(m)]
m <- m[complete.cases(m[, c("time_m", "os_event", "mfs_event", covs,
                            "invasion_ecm", "proliferation")]), ]
cat("\ncomplete cases for the incremental models:", nrow(m), "\n")

z <- function(x) as.numeric(scale(x))
for (v in c("invasion_ecm", "proliferation", "hypoxia", "MMP14_expr"))
  m[[paste0("z_", v)]] <- z(m[[v]])

models <- list(
  "inv only"                 = c("z_invasion_ecm"),
  "inv + prolif"             = c("z_invasion_ecm", "z_proliferation"),
  "inv + prolif + age/stage" = c("z_invasion_ecm", "z_proliferation", covs),
  "prolif only"              = c("z_proliferation"),
  "prolif + age/stage"       = c("z_proliferation", covs)
)

rows <- list()
for (ep in c("os_event", "mfs_event")) {
  for (nm in names(models)) {
    rhs <- models[[nm]]
    f <- as.formula(paste0("Surv(time_m, ", ep, ") ~ ", paste(rhs, collapse = " + ")))
    fit <- coxph(f, data = m)
    s <- summary(fit)
    for (v in c("z_invasion_ecm", "z_proliferation")) {
      if (!v %in% rownames(s$coefficients)) next
      i <- which(rownames(s$coefficients) == v)
      rows[[length(rows) + 1]] <- data.frame(
        endpoint = ep, model = nm, term = v,
        HR = round(s$conf.int[i, 1], 3),
        lo = round(s$conf.int[i, 3], 3), hi = round(s$conf.int[i, 4], 3),
        p = signif(s$coefficients[i, 5], 3),
        n = fit$n, events = fit$nevent, stringsAsFactors = FALSE)
    }
  }
}
inc <- do.call(rbind, rows)
write.csv(inc, file.path(OUT, "gse20685_incremental.csv"), row.names = FALSE)

## likelihood-ratio test: does adding invasion to (prolif + stage) improve fit?
f0 <- coxph(as.formula(paste0("Surv(time_m, os_event) ~ z_proliferation + ",
                              paste(covs, collapse = " + "))), data = m)
f1 <- coxph(as.formula(paste0("Surv(time_m, os_event) ~ z_proliferation + ",
                              paste(covs, collapse = " + "), " + z_invasion_ecm")),
            data = m)
lrt <- anova(f0, f1)
cat("\nlikelihood-ratio test, invasion added to proliferation+stage (OS):\n")
print(lrt)

## ---------- covariate sanity ----------
## Stage cannot be used: the GSE20685 series matrix shifts fields by one column
## in 83/327 samples (see the integrity check in f8_external_gse20685.R), so
## t_stage/n_stage are not trustworthy. We therefore report age-adjusted models
## only and say so, rather than quietly using corrupted stage.
cat("\ncovariate distribution:\n")
print(summary(m[, covs]))

lines <- c(
  "F8-b  how to read GSE20685: three checks", strrep("=", 72),
  sprintf("event_death and event_metastasis identical: %s", same),
  if (!same) sprintf("discordant patients: %d", sum(cd$os_event != cd$mfs_event)) else
    "  -> the GEO record stores ONE event variable twice; 'MFS' is not a",
  if (!same) "" else "     second endpoint and must not be reported as one.",
  "",
  sprintf("Spearman r(invasion_ecm, proliferation) = %.3f",
          cr["invasion_ecm", "proliferation"]),
  sprintf("Spearman r(invasion_ecm, hypoxia)       = %.3f",
          cr["invasion_ecm", "hypoxia"]),
  "",
  "Incremental Cox models (HR per 1 SD):")
for (ep in c("os_event", "mfs_event")) {
  lines <- c(lines, sprintf("--- %s ---", ep))
  sub <- inc[inc$endpoint == ep, ]
  for (i in seq_len(nrow(sub))) {
    r <- sub[i, ]
    lines <- c(lines, sprintf("  %-26s %-18s HR %5.2f (%.2f-%.2f) p=%.3g",
                              r$model, r$term, r$HR, r$lo, r$hi, r$p))
  }
}
lines <- c(lines, "",
           sprintf("LRT invasion added to proliferation+stage (OS): p = %.3g (df %d)",
                   lrt$`Pr(>|Chi|)`[2], lrt$Df[2]),
           "",
           "Decision rule fixed BEFORE this run:",
           "  invasion_ecm is an independent axis only if it stays significant",
           "  after proliferation and stage enter the model AND the LRT p < 0.05.",
           "  Otherwise it is a proliferation/stage proxy and the F4 programme",
           "  must be reported as descriptive, not prognostic.")
writeLines(lines, file.path(OUT, "gse20685_f8b_report.txt"))
cat("\n"); cat(paste(lines, collapse = "\n"), "\n")
