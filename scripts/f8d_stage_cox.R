# F8d step 2 -- stage-adjusted Cox models after re-parsing GSE20685 by field name.
#
# The 83/327 field shift affected row-index parsing only: every characteristics
# cell carries its own "key: value" text, so parsing by key recovers subtype,
# t_stage, n_stage, m_stage for all 327 samples (see f8d_stage_reparse.py).
#
# Models: per-SD Cox for the seven program scores and MMP14, adjusted for
#   (a) age (the F8 primary)
#   (b) age + T stage + N stage + M stage (factor)
# plus the incremental check "does invasion add beyond proliferation + age + stage".
#
# Inputs : results/f8/gse20685_clinical_fields_reparsed.csv
#          results/f8/gse20685_program_scores.csv
#          results/f8/gse20685_clinical.csv (time_m, os_event, mfs_event)
# Output : results/f8/gse20685_stage_adjusted.csv
#          results/f8/gse20685_stage_report.txt
# Usage  : Rscript scripts/f8d_stage_cox.R

suppressPackageStartupMessages(library(survival))

OUT <- file.path("results", "f8")
raw <- read.csv(file.path(OUT, "gse20685_clinical_fields_reparsed.csv"),
                check.names = FALSE, stringsAsFactors = FALSE)
sc <- read.csv(file.path(OUT, "gse20685_program_scores.csv"))
old <- read.csv(file.path(OUT, "gse20685_clinical.csv"))

m <- merge(raw, sc, by = "sample")
m <- merge(m, old[, c("sample", "time_m", "os_event", "mfs_event")], by = "sample")
stopifnot(nrow(m) == 327)

## --- cleaning / assertions ---
m$age <- as.numeric(m[["age at diagnosis"]])
m$t_stage_num <- suppressWarnings(as.numeric(sub("c$", "", m$t_stage)))
m$n_stage_num <- as.numeric(m$n_stage)
m$m_stage_num <- as.numeric(m$m_stage)
cat("t_stage raw vs numeric:\n"); print(table(m$t_stage, m$t_stage_num, useNA = "ifany"))
cat("n_stage:\n"); print(table(m$n_stage_num, useNA = "ifany"))
cat("m_stage:\n"); print(table(m$m_stage_num, useNA = "ifany"))
cat("age NA:", sum(is.na(m$age)), " time_m NA:", sum(is.na(m$time_m)),
    " stage NA:", sum(is.na(m$t_stage_num) | is.na(m$n_stage_num) | is.na(m$m_stage_num)), "\n")
stopifnot(sum(is.na(m$age)) == 0, sum(is.na(m$time_m)) == 0)
stopifnot(sum(is.na(m$t_stage_num)) == 0, sum(is.na(m$n_stage_num)) == 0,
          sum(is.na(m$m_stage_num)) == 0)
stopifnot(identical(as.integer(m$os_event), as.integer(m[["event_death"]])))
stopifnot(identical(as.integer(m$mfs_event), as.integer(m[["event_metastasis"]])))

vars <- c("invasion_ecm", "emt", "osteomimicry", "proliferation", "hypoxia",
          "ifn_response", "basal_stem", "MMP14_expr")
for (v in vars) m[[paste0("z_", v)]] <- as.numeric(scale(m[[v]]))

stage_terms <- "factor(t_stage_num) + factor(n_stage_num) + factor(m_stage_num)"

rows <- list()
for (ep in c("os_event", "mfs_event")) {
  for (v in vars) {
    rhs0 <- paste0("z_", v, " + age")
    rhs1 <- paste0("z_", v, " + age + ", stage_terms)
    f0 <- coxph(as.formula(paste0("Surv(time_m, ", ep, ") ~ ", rhs0)), data = m)
    f1 <- coxph(as.formula(paste0("Surv(time_m, ", ep, ") ~ ", rhs1)), data = m)
    s0 <- summary(f0); s1 <- summary(f1)
    i1 <- which(rownames(s1$coefficients) == paste0("z_", v))
    rows[[length(rows) + 1]] <- data.frame(
      endpoint = ep, variable = v,
      HR_age = round(s0$conf.int[i1, 1], 3),
      lo_age = round(s0$conf.int[i1, 3], 3), hi_age = round(s0$conf.int[i1, 4], 3),
      p_age = signif(s0$coefficients[i1, 5], 3),
      HR_stage = round(s1$conf.int[i1, 1], 3),
      lo_stage = round(s1$conf.int[i1, 3], 3), hi_stage = round(s1$conf.int[i1, 4], 3),
      p_stage = signif(s1$coefficients[i1, 5], 3),
      n = f1$n, events = f1$nevent, stringsAsFactors = FALSE)
  }
}
res <- do.call(rbind, rows)
write.csv(res, file.path(OUT, "gse20685_stage_adjusted.csv"), row.names = FALSE)

## --- incremental: invasion beyond proliferation + age (+ stage) ---
inc_rows <- list()
for (ep in c("os_event", "mfs_event")) {
  for (adj in c("age", "age + stage")) {
    st <- if (adj == "age") "" else paste0(" + ", stage_terms)
    f0 <- coxph(as.formula(paste0("Surv(time_m, ", ep, ") ~ z_proliferation + age", st)), data = m)
    f1 <- coxph(as.formula(paste0("Surv(time_m, ", ep, ") ~ z_proliferation + age", st,
                                  " + z_invasion_ecm")), data = m)
    a <- anova(f0, f1)
    s1 <- summary(f1)
    ii <- which(rownames(s1$coefficients) == "z_invasion_ecm")
    inc_rows[[length(inc_rows) + 1]] <- data.frame(
      endpoint = ep, adjustment = adj,
      LRT_p = signif(a$`Pr(>|Chi|)`[2], 3),
      HR_inv = round(s1$conf.int[ii, 1], 3),
      lo = round(s1$conf.int[ii, 3], 3), hi = round(s1$conf.int[ii, 4], 3),
      p_inv = signif(s1$coefficients[ii, 5], 3), stringsAsFactors = FALSE)
  }
}
inc <- do.call(rbind, inc_rows)
write.csv(inc, file.path(OUT, "gse20685_stage_incremental.csv"), row.names = FALSE)

## --- report ---
L <- c("F8d -- GSE20685 stage re-parse and stage-adjusted Cox", strrep("=", 72),
       "characteristics parsed by key -> subtype/t_stage/n_stage/m_stage recovered for 327/327",
       sprintf("t_stage distribution: %s",
               paste(names(table(m$t_stage_num)), table(m$t_stage_num), collapse = " / ")),
       sprintf("n_stage distribution: %s",
               paste(names(table(m$n_stage_num)), table(m$n_stage_num), collapse = " / ")),
       sprintf("m_stage: %d M1", sum(m$m_stage_num == 1)),
       "", "Age-adjusted vs age+stage-adjusted (HR per SD):")
for (ep in c("os_event", "mfs_event")) {
  L <- c(L, paste0("--- ", ep, " ---"))
  s <- res[res$endpoint == ep, ]
  for (i in seq_len(nrow(s))) {
    r <- s[i, ]
    L <- c(L, sprintf("  %-15s age HR %.2f (%.2f-%.2f) p=%.3g | stage HR %.2f (%.2f-%.2f) p=%.3g",
                      r$variable, r$HR_age, r$lo_age, r$hi_age, r$p_age,
                      r$HR_stage, r$lo_stage, r$hi_stage, r$p_stage))
  }
}
L <- c(L, "", "Incremental: invasion added to proliferation + age (+ stage):")
for (i in seq_len(nrow(inc))) {
  r <- inc[i, ]
  L <- c(L, sprintf("  %-10s %-11s LRT p=%.3g  HR %.2f (%.2f-%.2f) p=%.3g",
                    r$endpoint, r$adjustment, r$LRT_p, r$HR_inv, r$lo, r$hi, r$p_inv))
}
writeLines(L, file.path(OUT, "gse20685_stage_report.txt"))
cat("\n"); cat(paste(L, collapse = "\n"), "\n")
