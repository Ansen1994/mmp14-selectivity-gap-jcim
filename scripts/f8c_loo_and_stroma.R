## =====================================================================
## F8-c  two threats to the GSE20685 result, tested before it is believed
## ---------------------------------------------------------------------
## Threat 1  SELF-CONTAINMENT (the F5 lesson, third appearance)
##   MMP14 is member #6 of the 30-gene invasion_ecm set.  So the r=0.777
##   between MMP14_expr and invasion_ecm is partly manufactured, and the
##   two Cox results are not independent evidence.  Fix: rebuild the
##   program WITHOUT MMP14 and re-test both.
##
## Threat 2  STROMAL CONTENT (bulk tissue, not single cells)
##   Most invasion_ecm genes are expressed by fibroblasts as well as by
##   tumour cells.  A bulk program score may therefore be a stroma meter,
##   and stroma is known to be prognostic.  Fix: build a stroma score from
##   genes that are NOT in any program (ACTA2 PDGFRB FAP THY1 DES MYH11
##   MCAM TAGLN POSTN-free) and add it to the model.
##
## Outputs: gse20685_loo_stroma.csv, gse20685_f8c_report.txt
## =====================================================================
suppressMessages({
  library(survival)
})

OUT <- "results/f8"
exg <- readRDS(file.path(OUT, "gse20685_expr_symbol.rds"))
cd  <- read.csv(file.path(OUT, "gse20685_clinical.csv"), stringsAsFactors = FALSE)
rownames(cd) <- cd$sample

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

## ---------- scores ----------
z <- t(scale(t(as.matrix(exg))))
z[!is.finite(z)] <- 0

score <- function(gs) colMeans(z[intersect(gs, rownames(z)), , drop = FALSE])

inv_full <- score(PROGRAMS$invasion_ecm)
inv_lo14 <- score(setdiff(PROGRAMS$invasion_ecm, "MMP14"))
## also drop MMP13, which sits in two programs at once (invasion + osteomimicry)
inv_lo14_13 <- score(setdiff(PROGRAMS$invasion_ecm, c("MMP14","MMP13")))
stroma   <- score(STROMA)

## Threat 3  the program is not one thing: split it into the part that would
##   support a protease target and the part that only measures matrix.
##   If the structural half carries all the prognostic signal, MMP14 (a
##   protease) is not what the survival association is about.
PROTEASE <- c("MMP1","MMP7","MMP9","MMP11","MMP13","MMP2","MMP14","PLAU","PLAUR",
              "SERPINE1","CTSK","CTSS","CTSB","ADAM12","ADAMTS1","LOX","LOXL2")
STRUCT   <- c("COL11A1","COL5A1","COL1A1","COL1A2","COL3A1","FN1","TNC","POSTN",
              "TGFBI","SPARC","VCAN","ITGB3","ITGA5")
inv_prot <- score(PROTEASE)
inv_str  <- score(STRUCT)

sc <- data.frame(sample = rownames(cd),
                 inv_full = inv_full[rownames(cd)],
                 inv_lo14 = inv_lo14[rownames(cd)],
                 inv_lo14_13 = inv_lo14_13[rownames(cd)],
                 stroma = stroma[rownames(cd)],
                 inv_prot = inv_prot[rownames(cd)],
                 inv_str  = inv_str[rownames(cd)],
                 MMP14 = as.numeric(exg["MMP14", rownames(cd)]),
                 prolif = score(PROGRAMS$proliferation)[rownames(cd)],
                 age = cd$age_at_diagnosis)

zs <- function(x) as.numeric(scale(x))
for (k in c("inv_full","inv_lo14","inv_lo14_13","stroma","inv_prot","inv_str","MMP14","prolif"))
  sc[[paste0("z_", k)]] <- zs(sc[[k]])
sc$z_age <- zs(sc$age)

cd$time_m <- cd$follow_up_duration_years * 12
cd$os_event <- cd$event_death
cd$mfs_event <- cd$event_metastasis
d <- merge(cd[, c("sample","time_m","os_event","mfs_event")], sc, by = "sample")
d <- d[is.finite(d$time_m) & d$time_m > 0, ]

## ---------- fit helper ----------
rows <- list()
fit_one <- function(endpoint, label, terms) {
  f <- as.formula(paste0("Surv(time_m, ", endpoint, ") ~ ",
                         paste(terms, collapse = " + ")))
  m <- coxph(f, data = d)
  s <- summary(m)
  for (i in seq_along(terms)) {
    rows[[length(rows) + 1]] <<- data.frame(
      endpoint = endpoint, model = label, term = terms[i],
      HR = s$coefficients[i, "exp(coef)"],
      lo = s$conf.int[i, "lower .95"], hi = s$conf.int[i, "upper .95"],
      p  = s$coefficients[i, "Pr(>|z|)"], n = m$n, events = m$nevent,
      row.names = NULL)
  }
  m
}
lrt <- function(m0, m1, label) {
  a <- anova(m0, m1)
  cat(sprintf("  LRT %-46s p = %.4g (df %d)%s\n", label,
              a$`Pr(>|Chi|)`[2], a$Df[2],
              ifelse(a$`Pr(>|Chi|)`[2] < 0.05, "  *", "")))
}

for (ep in c("os_event", "mfs_event")) {
  fit_one(ep, "inv_full",            "z_inv_full")
  fit_one(ep, "inv_lo14",            "z_inv_lo14")
  fit_one(ep, "inv_lo14_13",         "z_inv_lo14_13")
  fit_one(ep, "MMP14 only",          "z_MMP14")
  fit_one(ep, "inv_lo14 + prolif",   c("z_inv_lo14","z_prolif"))
  fit_one(ep, "inv_lo14 + stroma",   c("z_inv_lo14","z_stroma"))
  fit_one(ep, "inv_lo14 + MMP14",    c("z_inv_lo14","z_MMP14"))
  fit_one(ep, "inv_lo14 + MMP14 + prolif + age",
          c("z_inv_lo14","z_MMP14","z_prolif","z_age"))
  fit_one(ep, "inv_lo14 + prolif + stroma",
          c("z_inv_lo14","z_prolif","z_stroma"))
  fit_one(ep, "inv_lo14 + prolif + stroma + age",
          c("z_inv_lo14","z_prolif","z_stroma","z_age"))
  fit_one(ep, "protease only",       "z_inv_prot")
  fit_one(ep, "structural only",     "z_inv_str")
  fit_one(ep, "protease + structural", c("z_inv_prot","z_inv_str"))
  fit_one(ep, "stroma only",         "z_stroma")
}

res <- do.call(rbind, rows)
write.csv(res, file.path(OUT, "gse20685_loo_stroma.csv"), row.names = FALSE)

## ---------- report ----------
sink(file.path(OUT, "gse20685_f8c_report.txt"))
cat(strrep("=", 72), "\n", sep = "")
cat("F8-c  self-containment and stromal content, GSE20685\n")
cat(strrep("=", 72), "\n", sep = "")
cat(sprintf("n = %d | OS events %d | MFS events %d\n",
            nrow(d), sum(d$os_event), sum(d$mfs_event)))

cat("\n-- Threat 1: MMP14 is a member of the invasion program --\n")
cat(sprintf("  r(inv_full, MMP14)  = %+.3f\n", cor(d$inv_full, d$MMP14, method = "spearman")))
cat(sprintf("  r(inv_lo14, MMP14)  = %+.3f   <- drop MMP14 from the set\n",
            cor(d$inv_lo14, d$MMP14, method = "spearman")))
cat(sprintf("  r(inv_full, inv_lo14) = %.3f  (program is stable, not a one-gene index)\n",
            cor(d$inv_full, d$inv_lo14, method = "spearman")))

cat("\n-- Threat 2: is the invasion score just stromal content? --\n")
cat(sprintf("  r(inv_lo14, stroma)  = %+.3f\n", cor(d$inv_lo14, d$stroma, method = "spearman")))
cat(sprintf("  r(prolif,   stroma)  = %+.3f\n", cor(d$prolif, d$stroma, method = "spearman")))
cat("  stroma genes used (none appear in any program):\n")
cat("   ", paste(STROMA, collapse = " "), "\n")

cat("\n-- Cox, HR per 1 SD --\n")
for (ep in c("os_event", "mfs_event")) {
  cat("---", ep, "---\n")
  sub <- res[res$endpoint == ep, ]
  for (i in seq_len(nrow(sub))) {
    cat(sprintf("  %-32s %-16s HR %5.2f (%4.2f-%4.2f) p=%.4g\n",
                sub$model[i], sub$term[i], sub$HR[i], sub$lo[i], sub$hi[i], sub$p[i]))
  }
}

cat("\n-- Threat 3: protease half vs structural half --\n")
cat(sprintf("  r(protease, structural) = %+.3f\n", cor(d$inv_prot, d$inv_str, method = "spearman")))
cat(sprintf("  r(protease, MMP14)      = %+.3f\n", cor(d$inv_prot, d$MMP14, method = "spearman")))
cat(sprintf("  r(structural, stroma)   = %+.3f\n", cor(d$inv_str, d$stroma, method = "spearman")))

cat("\n-- likelihood-ratio tests --\n")
for (ep in c("os_event", "mfs_event")) {
  cat("---", ep, "---\n")
  m_inv <- coxph(as.formula(paste0("Surv(time_m,", ep, ") ~ z_inv_lo14")), data = d)
  m_p   <- coxph(as.formula(paste0("Surv(time_m,", ep, ") ~ z_inv_lo14 + z_prolif")), data = d)
  m_s   <- coxph(as.formula(paste0("Surv(time_m,", ep, ") ~ z_inv_lo14 + z_stroma")), data = d)
  m_ps  <- coxph(as.formula(paste0("Surv(time_m,", ep, ") ~ z_inv_lo14 + z_prolif + z_stroma")), data = d)
  m_m   <- coxph(as.formula(paste0("Surv(time_m,", ep, ") ~ z_inv_lo14 + z_MMP14")), data = d)
  m_b   <- coxph(as.formula(paste0("Surv(time_m,", ep, ") ~ z_inv_lo14 + z_prolif + z_age")), data = d)
  lrt(m_inv, m_p, "add proliferation to inv_lo14")
  lrt(m_inv, m_m, "add MMP14 to inv_lo14")
  lrt(coxph(as.formula(paste0("Surv(time_m,", ep, ") ~ z_prolif + z_age")), data = d),
      m_b, "add invasion (MMP14 removed) to prolif+age")
  lrt(m_p, m_ps, "add stroma on top of inv_lo14+prolif")
}

cat("\nReading rules, fixed before this run:\n")
cat("  * If inv_lo14 loses significance, the MMP14 survival signal in F8-a was\n")
cat("    partly self-generated and must be reported as one gene's association,\n")
cat("    not as independent support for the program.\n")
cat("  * If inv_lo14 collapses once stroma enters, the bulk score is a stroma\n")
cat("    meter and the F4 malignant-cell scoring becomes the only intact leg.\n")
cat("  * If MMP14 survives next to inv_lo14, the gene carries information the\n")
cat("    rest of the program does not -- that is what the target nomination needs.\n")
sink()

cat(readLines(file.path(OUT, "gse20685_f8c_report.txt")), sep = "\n")
cat("\n")
