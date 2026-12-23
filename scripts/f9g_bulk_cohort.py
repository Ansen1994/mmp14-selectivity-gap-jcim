#!/usr/bin/env python3
"""P0-2b: patient-level test in the second cohort, using the bulk RNA-seq arm of
GSE176078 (Wu et al. 2021).

Why this file matters. The scRNA-seq arm needs pseudobulk to give one number per
patient, which is an approximation. GSE176078 also deposited bulk RNA-seq raw
counts for 24 tumours from the same patients (sample IDs CID3586 ... CID3946 are
the same IDs used in the single-cell arm). Those counts are a direct patient-level
measurement, so the correlation between MMP14 and the invasion programme can be
asked without any pseudobulk step at all.

Two decisions are baked in and should not be relaxed:

  * the invasion score uses 29 genes, i.e. invasion_ecm minus MMP14. Scoring the
    programme with MMP14 inside it and then correlating that score with MMP14 is
    self-inclusion and inflates r by construction. The 0.777 already reported for
    GSE20685 is the self-inclusive number; f8e recomputes that cohort with the
    29-gene version so the two cohorts are compared like for like.
  * the null for the core correlation is a stratified permutation. Random gene
    sets are drawn from the same expression decile as each programme gene, because
    highly expressed genes co-vary for reasons that have nothing to do with
    biology. An unstratified null would make almost any programme look specific.
"""
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TXT = os.path.join(ROOT, "data/GSE176078/GSE176078_Wu_etal_2021_bulkRNAseq_raw_counts.txt")
OUT = os.path.join(ROOT, "results/f9")
os.makedirs(OUT, exist_ok=True)

PROGRAMS = {
    "invasion_ecm": ["MMP1", "MMP7", "MMP9", "MMP11", "MMP13", "MMP14", "MMP2", "PLAU",
                     "PLAUR", "SERPINE1", "CTSK", "CTSS", "CTSB", "ADAM12", "ADAMTS1",
                     "COL11A1", "COL5A1", "COL1A1", "COL1A2", "COL3A1", "FN1", "TNC",
                     "POSTN", "TGFBI", "LOX", "LOXL2", "SPARC", "VCAN", "ITGB3", "ITGA5"],
    "emt": ["VIM", "CDH2", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1", "TWIST2", "FN1",
            "AXL", "TGFB1", "PRRX1"],
    "osteomimicry": ["IBSP", "SPP1", "BGLAP", "ALPL", "RUNX2", "SP7", "MMP13", "PTH1R", "ANKH"],
    "proliferation": ["MKI67", "TOP2A", "PCNA", "CCNB1", "CCNA2", "BUB1", "AURKA",
                      "PLK1", "TYMS", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7"],
    "hypoxia": ["VEGFA", "SLC2A1", "LDHA", "PGK1", "HIF1A", "CA9", "ANGPTL4", "BNIP3", "PDK1"],
    "ifn_response": ["STAT1", "IRF1", "ISG15", "MX1", "OAS1", "IFIT1", "IFIT3"],
    "basal_stem": ["KRT17", "KRT6A", "KRT14", "KRT5", "CD44", "PROM1", "TP63"],
}

rng = np.random.default_rng(20261214)
N_PERM = 20000

## ---------- load and normalise ----------
raw = pd.read_csv(TXT, sep="\t", index_col=0)
## first column header is "Genes"; guard against a trailing blank column
raw = raw.loc[:, [c for c in raw.columns if not str(c).startswith("Unnamed")]]
samples = list(raw.columns)
print("bulk matrix: %d genes x %d samples" % raw.shape)

cpm = raw / raw.sum(axis=0) * 1e6
l2 = np.log2(cpm + 1.0)

## a gene is usable when it is detected at >=1 log2 CPM in >=5 of 24 tumours;
## the threshold is stated in the methods text, so it is fixed here, not tuned
expressed = (l2 >= 1.0).sum(axis=1) >= 5
l2e = l2.loc[expressed]
print("expressed genes: %d" % l2e.shape[0])

## ---------- scores ----------
def zscore(df):
    return df.sub(df.mean(axis=1), axis=0).div(df.std(axis=1, ddof=1), axis=0)

Z = zscore(l2e)

missing = {p: [g for g in gs if g not in l2e.index] for p, gs in PROGRAMS.items()}
for p in PROGRAMS:
    if missing[p]:
        print("  %-14s missing %s" % (p, ",".join(missing[p])))

scores = pd.DataFrame(index=samples)
used = {}
for p, gs in PROGRAMS.items():
    g = [x for x in gs if x in l2e.index]
    if p == "invasion_ecm":
        g = [x for x in g if x != "MMP14"]          # 29-gene version, by design
    used[p] = g
    scores[p] = Z.loc[g].mean(axis=0)

assert "MMP14" in Z.index, "MMP14 dropped by the expression filter; check before continuing"
scores["MMP14_expr"] = l2e.loc["MMP14"]
print("invasion_ecm used %d genes (MMP14 excluded)" % len(used["invasion_ecm"]))

## ---------- correlations ----------
rows = []
for p in PROGRAMS:
    r, pv = stats.spearmanr(scores["MMP14_expr"], scores[p])
    rows.append({"program": p, "n_genes": len(used[p]), "spearman_r": r, "p": pv})
core = pd.DataFrame(rows).sort_values("spearman_r", ascending=False)
print(core.to_string(index=False, float_format=lambda x: "%.4f" % x))

## ---------- stratified permutation null for the core correlation ----------
## deciles of mean expression over the expressed set
mu = l2e.mean(axis=1)
dec = pd.qcut(mu, 10, labels=False, duplicates="drop")

def perm_null(target_genes, n_iter, seed):
    """Draw random gene sets whose expression decile, gene by gene, matches the
    target set; return the null distribution of Spearman r against MMP14."""
    rng = np.random.default_rng(seed)
    pool = {d: np.array(l2e.index[dec == d]) for d in sorted(dec.unique())}
    want = [dec[g] for g in target_genes]
    out = np.empty(n_iter)
    for i in range(n_iter):
        pick = [rng.choice(pool[d]) for d in want]
        s = Z.loc[pick].mean(axis=0)
        out[i] = stats.spearmanr(scores["MMP14_expr"], s)[0]
    return out

core_genes = used["invasion_ecm"]
obs = float(core.loc[core.program == "invasion_ecm", "spearman_r"].iloc[0])
null = perm_null(core_genes, N_PERM, 20261214)
p_emp = (np.sum(null >= obs) + 1) / (N_PERM + 1)
z_emp = (obs - null.mean()) / null.std(ddof=1)
print("\npermutation null (n=%d, expression-decile stratified)" % N_PERM)
print("  observed r = %.4f" % obs)
print("  null mean %.4f  sd %.4f  q95 %.4f  max %.4f"
      % (null.mean(), null.std(ddof=1), np.quantile(null, 0.95), null.max()))
print("  empirical p(one-sided) = %.5f   z = %.2f" % (p_emp, z_emp))

## ---------- per-gene cohesion: MMP14 against each programme member ----------
gcorr = pd.DataFrame({
    "gene": core_genes,
    "r_with_MMP14": [stats.spearmanr(l2e.loc["MMP14"], l2e.loc[g])[0] for g in core_genes],
}).sort_values("r_with_MMP14", ascending=False)
print("\nMMP14 vs its 29 programme partners: median r = %.3f, %d/%d positive"
      % (gcorr.r_with_MMP14.median(), (gcorr.r_with_MMP14 > 0).sum(), len(gcorr)))

## ---------- purity control ----------
## A bulk tumour is a mixture. A sample with more stroma will score high on every
## ECM gene and on MMP14 at the same time, so a raw r of 0.95 could be purity
## rather than co-regulation. The control uses marker sets that do not overlap the
## 29 invasion genes, and partials both compartments out of the ranks.
## The 15 genes are the stromal score already defined in Section 2.8 of the paper, not
## a fresh set: a second, differently composed stromal score in the same paper would
## make the two adjustments incomparable and look like a choice made after the result.
STROMA = ["ACTA2", "PDGFRB", "FAP", "THY1", "DES", "MYH11", "MCAM", "TAGLN", "MYL9",
          "RGS5", "NDUFA4L2", "NOTCH3", "CAV1", "DCN", "LUM"]
IMMUNE = ["PTPRC", "CD3D", "CD2", "CD14", "LYZ", "MS4A1", "IGKC"]
assert not set(STROMA) & set(core_genes), "stromal control overlaps the invasion programme"
assert not set(IMMUNE) & set(core_genes), "immune control overlaps the invasion programme"

for name, gs in (("stroma", STROMA), ("immune", IMMUNE)):
    g = [x for x in gs if x in l2e.index]
    scores[name] = Z.loc[g].mean(axis=0)
    print("  %s score from %d/%d markers" % (name, len(g), len(gs)))

def partial_spearman(x, y, covars):
    """Spearman on the residuals of a rank regression — the usual partial
    Spearman. covars is a list of Series, all rank-transformed."""
    import numpy.linalg as la
    ry = stats.rankdata(y)
    rx = stats.rankdata(x)
    C = np.column_stack([np.ones(len(y))] + [stats.rankdata(c) for c in covars])
    ey = ry - C @ la.lstsq(C, ry, rcond=None)[0]
    ex = rx - C @ la.lstsq(C, rx, rcond=None)[0]
    return stats.pearsonr(ex, ey)

inv = scores["invasion_ecm"].values
m14 = scores["MMP14_expr"].values
pr_raw = partial_spearman(m14, inv, [])
pr_st = partial_spearman(m14, inv, [scores["stroma"]])
pr_both = partial_spearman(m14, inv, [scores["stroma"], scores["immune"]])
r_mm14_stroma = stats.spearmanr(m14, scores["stroma"])[0]
r_inv_stroma = stats.spearmanr(inv, scores["stroma"])[0]
print("\npurity control")
print("  r(MMP14, stroma)          = %.3f" % r_mm14_stroma)
print("  r(invasion29, stroma)     = %.3f" % r_inv_stroma)
print("  r(MMP14, invasion29)      = %.3f" % pr_raw[0])
print("  partial | stroma          = %.3f (p = %.4g)" % (pr_st[0], pr_st[1]))
print("  partial | stroma + immune = %.3f (p = %.4g)" % (pr_both[0], pr_both[1]))

## ---------- outputs ----------
core.to_csv(os.path.join(OUT, "bulk_program_correlation.csv"), index=False)
pd.DataFrame([
    {"model": "raw", "r": pr_raw[0], "p": pr_raw[1]},
    {"model": "partial|stroma", "r": pr_st[0], "p": pr_st[1]},
    {"model": "partial|stroma+immune", "r": pr_both[0], "p": pr_both[1]},
]).to_csv(os.path.join(OUT, "bulk_purity_control.csv"), index=False)
gcorr.to_csv(os.path.join(OUT, "bulk_invasion_gene_correlations.csv"), index=False)
scores.to_csv(os.path.join(OUT, "bulk_program_scores.csv"))
np.savetxt(os.path.join(OUT, "bulk_perm_null.txt"), null, fmt="%.6f")

summary = {
    "n_samples": len(samples),
    "n_genes_expressed": int(l2e.shape[0]),
    "invasion_genes_used": len(used["invasion_ecm"]),
    "r_MMP14_invasion29": obs,
    "p_perm": p_emp,
    "z_perm": float(z_emp),
    "null_q95": float(np.quantile(null, 0.95)),
    "r_MMP14_proliferation": float(core.loc[core.program == "proliferation", "spearman_r"].iloc[0]),
    "r_MMP14_ifn": float(core.loc[core.program == "ifn_response", "spearman_r"].iloc[0]),
}
with open(os.path.join(OUT, "bulk_summary.json"), "w") as f:
    json.dump(summary, f, indent=2)
print("\nwrote results/f9/bulk_*")
