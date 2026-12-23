## Proportional-hazards check for the two models the paper leans on.
## Run because the manuscript asserts the assumption holds; the assertion must come
## from cox.zph on the fitted models, not from memory.

suppressPackageStartupMessages({library(survival)})

sc <- read.csv("results/f8/gse20685_program_scores.csv", stringsAsFactors = FALSE)
cd <- read.csv("results/f8/gse20685_clinical.csv", stringsAsFactors = FALSE)
cd <- merge(cd, sc, by = "sample")

vars <- c("invasion_ecm", "emt", "osteomimicry", "proliferation", "hypoxia",
          "ifn_response", "basal_stem", "MMP14_expr")
out <- list()

for (ep in c("os_event", "mfs_event")) {
  for (v in vars) {
    d <- cd
    d$v <- d[[v]]
    d <- d[is.finite(d$v) & is.finite(d$time_m) & is.finite(d[[ep]]), ]
    d$z <- as.numeric(scale(d$v))
    fit <- coxph(as.formula(sprintf("Surv(time_m, %s) ~ z + age_at_diagnosis", ep)),
                 data = d)
    z <- cox.zph(fit)
    ## z$table rows: z, age_at_diagnosis, GLOBAL
    out[[length(out) + 1]] <- data.frame(
      endpoint = ep, variable = v, n = nrow(d),
      chisq = round(z$table["z", "chisq"], 3),
      df = z$table["z", "df"],
      p_ph = signif(z$table["z", "p"], 3),
      p_global = signif(z$table["GLOBAL", "p"], 3),
      stringsAsFactors = FALSE)
  }
}

out <- do.call(rbind, out)
print(out, row.names = FALSE)
dir.create("results/f8", showWarnings = FALSE)
write.csv(out, "results/f8/gse20685_ph_test.csv", row.names = FALSE)
cat("\nwrote results/f8/gse20685_ph_test.csv\n")
