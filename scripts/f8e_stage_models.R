# F8-e -- the f8c leave-one-out / stromal / halves models under age+stage adjustment
#          (reviewer N1/P2), plus three small sensitivities:
#          M0-only MFS (n=319), subtype-adjusted, and cox.zph of stage models.
#
# Inputs : results/f8/gse20685_expr_symbol.rds
#          results/f8/gse20685_clinical.csv (time_m, os_event, mfs_event)
#          results/f8/gse20685_clinical_fields_reparsed.csv (t/n/m stage, subtype, age)
# Outputs: results/f8/gse20685_stage_loo_stroma.csv
#          results/f8/gse20685_m0_mfs.csv
#          results/f8/gse20685_subtype_sens.csv
#          results/f8/gse20685_stage_ph.csv
#          results/f8/gse20685_f8e_report.txt
# Usage  : Rscript scripts/f8e_stage_models.R

suppressPackageStartupMessages(library(survival))

OUT <- "results/f8"
exg <- readRDS(file.path(OUT, "gse20685_expr_symbol.rds"))
cd  <- read.csv(file.path(OUT, "gse20685_clinical.csv"), stringsAsFactors = FALSE)
rp  <- read.csv(file.path(OUT, "gse20685_clinical_fields_reparsed.csv"),
                check.names = FALSE, stringsAsFactors = FALSE)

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
STROMA <- c("ACTA2","PDGFRB","FAP","THY1","DES","MYH11","MCAM","TAGLN",
            "MYL9","RGS5","NDUFA4L2","NOTCH3","CAV1","DCN","LUM")
PROTEASE <- c("MMP1","MMP7","MMP9","MMP11","MMP13","MMP2","MMP14","PLAU","PLAUR",
              "SERPINE1","CTSK","CTSS","CTSB","ADAM12","ADAMTS1","LOX","LOXL2")
STRUCT <- c("COL11A1","COL5A1","COL1A1","COL1A2","COL3A1","FN1","TNC","POSTN",
            "TGFBI","SPARC","VCAN","ITGB3","ITGA5")

z <- t(scale(t(as.matrix(exg))))
z[!is.finite(z)] <- 0
score <- function(gs) colMeans(z[intersect(gs, rownames(z)), , drop = FALSE])

sc <- data.frame(
  sample = colnames(exg),
  inv_full = score(PROGRAMS$invasion_ecm),
  inv_lo14 = score(setdiff(PROGRAMS$invasion_ecm, "MMP14")),
  inv_lo14_13 = score(setdiff(PROGRAMS$invasion_ecm, c("MMP14", "MMP13"))),
  stroma = score(STROMA),
  inv_prot = score(PROTEASE),
  inv_str = score(STRUCT),
  MMP14 = as.numeric(exg["MMP14", ]),
  prolif = score(PROGRAMS$proliferation),
  stringsAsFactors = FALSE)
for (k in c("inv_full","inv_lo14","inv_lo14_13","stroma","inv_prot","inv_str","MMP14","prolif"))
  sc[[paste0("z_", k)]] <- as.numeric(scale(sc[[k]]))

## also z for the seven program scores (for the PH table)
for (pn in names(PROGRAMS)) sc[[paste0("p_", pn)]] <- as.numeric(scale(score(PROGRAMS[[pn]])))

rp2 <- rp
names(rp2)[names(rp2) == "age at diagnosis"] <- "age"
rp2$t_num <- as.numeric(sub("c$", "", rp2$t_stage))
rp2$n_num <- as.numeric(rp2$n_stage)
rp2$m_num <- as.numeric(rp2$m_stage)
rp2$subtype <- as.factor(rp2$subtype)

d <- merge(cd[, c("sample","time_m","os_event","mfs_event","age_at_diagnosis")],
           rp2[, c("sample","age","t_num","n_num","m_num","subtype")], by = "sample")
d <- merge(d, sc, by = "sample")
d <- d[is.finite(d$time_m) & d$time_m > 0, ]
cat("n =", nrow(d), " events OS:", sum(d$os_event), " MFS:", sum(d$mfs_event), "\n")
stopifnot(nrow(d) == 327)

STG <- "age + factor(t_num) + factor(n_num) + factor(m_num)"
rows <- list()
addrows <- function(ep, label, m, terms) {
  s <- summary(m)
  for (t in terms) {
    i <- match(t, rownames(s$coefficients))
    if (is.na(i)) next
    rows[[length(rows) + 1]] <<- data.frame(
      endpoint = ep, model = label, term = t,
      HR = round(s$conf.int[i, 1], 4),
      lo = round(s$conf.int[i, 3], 4), hi = round(s$conf.int[i, 4], 4),
      p = signif(s$coefficients[i, 5], 4), n = m$n, nevent = m$nevent,
      row.names = NULL)
  }
}
fitm <- function(ep, label, terms) {
  f <- as.formula(paste0("Surv(time_m, ", ep, ") ~ ",
                         paste(c(terms, STG), collapse = " + ")))
  m <- coxph(f, data = d)
  addrows(ep, label, m, terms)
  m
}

for (ep in c("os_event", "mfs_event")) {
  fitm(ep, "inv_full", "z_inv_full")
  fitm(ep, "inv_lo14", "z_inv_lo14")
  fitm(ep, "inv_lo14_13", "z_inv_lo14_13")
  fitm(ep, "MMP14 only", "z_MMP14")
  fitm(ep, "inv_lo14 + prolif", c("z_inv_lo14", "z_prolif"))
  fitm(ep, "inv_lo14 + stroma", c("z_inv_lo14", "z_stroma"))
  fitm(ep, "inv_lo14 + MMP14", c("z_inv_lo14", "z_MMP14"))
  fitm(ep, "inv_lo14 + MMP14 + prolif", c("z_inv_lo14", "z_MMP14", "z_prolif"))
  fitm(ep, "inv_lo14 + prolif + stroma", c("z_inv_lo14", "z_prolif", "z_stroma"))
  fitm(ep, "protease only", "z_inv_prot")
  fitm(ep, "structural only", "z_inv_str")
  fitm(ep, "protease + structural", c("z_inv_prot", "z_inv_str"))
  fitm(ep, "stroma only", "z_stroma")
}
res <- do.call(rbind, rows)
write.csv(res, file.path(OUT, "gse20685_stage_loo_stroma.csv"), row.names = FALSE)

## ---- LRTs ----
lrt_txt <- character(0)
for (ep in c("os_event", "mfs_event")) {
  f1 <- function(terms) coxph(as.formula(paste0(
    "Surv(time_m, ", ep, ") ~ ", paste(c(terms, STG), collapse = " + "))), data = d)
  m_inv <- f1("z_inv_lo14")
  m_p <- f1(c("z_inv_lo14","z_prolif"))
  m_s <- f1(c("z_inv_lo14","z_stroma"))
  m_m <- f1(c("z_inv_lo14","z_MMP14"))
  m_ps <- f1(c("z_inv_lo14","z_prolif","z_stroma"))
  m_prol <- f1("z_prolif")
  for (pair in list(list(m_inv, m_p, "add prolif to inv_lo14"),
                    list(m_inv, m_s, "add stroma to inv_lo14"),
                    list(m_inv, m_m, "add MMP14 to inv_lo14"),
                    list(m_p, m_ps, "add stroma to inv_lo14+prolif"),
                    list(m_prol, f1(c("z_prolif","z_inv_lo14")),
                         "add invasion(lo14) to prolif"))) {
    a <- anova(pair[[1]], pair[[2]])
    lrt_txt <- c(lrt_txt, sprintf("%s | %-28s p = %.4g", ep, pair[[3]], a$`Pr(>|Chi|)`[2]))
  }
}

## ---- M0-only MFS (n = 319) ----
d0 <- d[d$m_num == 0, ]
cat("M0-only n:", nrow(d0), " MFS events:", sum(d0$mfs_event), "\n")
STG0 <- "age + factor(t_num) + factor(n_num)"
m0rows <- list()
for (terms in list("z_inv_full", "z_MMP14",
                   c("z_inv_lo14","z_MMP14"), c("z_inv_lo14","z_prolif"))) {
  f <- as.formula(paste0("Surv(time_m, mfs_event) ~ ",
                         paste(c(terms, STG0), collapse = " + ")))
  m <- coxph(f, data = d0)
  s <- summary(m)
  for (t in terms) {
    i <- match(t, rownames(s$coefficients))
    m0rows[[length(m0rows) + 1]] <- data.frame(
      model = paste(terms, collapse = " + "), term = t,
      HR = s$conf.int[i, 1], lo = s$conf.int[i, 3], hi = s$conf.int[i, 4],
      p = s$coefficients[i, 5], n = m$n, nevent = m$nevent)
  }
}
write.csv(do.call(rbind, m0rows), file.path(OUT, "gse20685_m0_mfs.csv"), row.names = FALSE)

## ---- subtype-adjusted sensitivity (main two variables) ----
subrows <- list()
for (ep in c("os_event", "mfs_event")) for (v in c("z_inv_full", "z_MMP14")) {
  f <- as.formula(paste0("Surv(time_m,", ep, ") ~ ", v, " + ", STG, " + factor(subtype)"))
  m <- coxph(f, data = d); s <- summary(m); i <- match(v, rownames(s$coefficients))
  subrows[[length(subrows) + 1]] <- data.frame(
    endpoint = ep, term = v, HR = s$conf.int[i,1], lo = s$conf.int[i,3],
    hi = s$conf.int[i,4], p = s$coefficients[i,5], n = m$n, nevent = m$nevent)
}
write.csv(do.call(rbind, subrows), file.path(OUT, "gse20685_subtype_sens.csv"), row.names = FALSE)

## ---- cox.zph for age+stage models (8 variables x 2 endpoints) ----
phrows <- list()
vars <- c("p_invasion_ecm","p_emt","p_osteomimicry","p_proliferation","p_hypoxia",
          "p_ifn_response","p_basal_stem","z_MMP14")
for (ep in c("os_event", "mfs_event")) for (v in vars) {
  f <- as.formula(paste0("Surv(time_m,", ep, ") ~ ", v, " + ", STG))
  m <- coxph(f, data = d)
  zt <- cox.zph(m)$table
  p <- as.numeric(zt[match(v, rownames(zt)), "p"])
  phrows[[length(phrows) + 1]] <- data.frame(endpoint = ep, variable = v,
                                              p_zph = p, n = m$n, nevent = m$nevent)
}
write.csv(do.call(rbind, phrows), file.path(OUT, "gse20685_stage_ph.csv"), row.names = FALSE)

## ---- report ----
L <- c(strrep("=", 72),
       "F8-e  f8c models under age + stage (T/N/M) adjustment",
       strrep("=", 72),
       sprintf("n = %d | OS %d | MFS %d", nrow(d), sum(d$os_event), sum(d$mfs_event)),
       "", "Likelihood-ratio tests (stage-adjusted):", lrt_txt,
       "", "Key model estimates:",
       "  see gse20685_stage_loo_stroma.csv for all rows",
       "", "M0-only MFS sensitivity: n =", nrow(d0),
       "  see gse20685_m0_mfs.csv",
       "", "Subtype-adjusted sensitivity: gse20685_subtype_sens.csv",
       "", "cox.zph on age+stage models: 16 tests, min p =",
       sprintf("%.4g", min(sapply(phrows, function(r) r$p_zph))))
writeLines(L, file.path(OUT, "gse20685_f8e_report.txt"))
cat("\n", paste(L, collapse = "\n"), "\n")

cat("\nKey stage-adjusted f8c rows:\n")
show <- res[res$term %in% c("z_inv_lo14","z_MMP14","z_inv_prot","z_inv_str"), ]
print(show[, c("endpoint","model","term","HR","lo","hi","p")], row.names = FALSE, digits = 3)
cat("\nM0-only:\n"); print(do.call(rbind, m0rows), row.names = FALSE, digits = 3)
cat("\nSubtype sens:\n"); print(do.call(rbind, subrows), row.names = FALSE, digits = 3)
cat("\nPH min p:\n"); print(do.call(rbind, phrows)[order(sapply(phrows, function(r) r$p_zph))[1:5], ], row.names = FALSE)
