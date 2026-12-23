#!/usr/bin/env python3
"""P0-2a step 2: the three pre-specified tests in the single-cell arm of GSE176078.

Tests, fixed before the result was seen:

  T1  MMP14 expression, cancer versus normal epithelium, paired by patient.
      Paired because both compartments come from the same tumour; an unpaired
      test would let between-patient variation swamp the compartment effect.
  T2  the same comparison for the 29-gene invasion score (MMP14 excluded), to ask
      whether the programme, not just the gene, moves with malignant state.
  T3  the core question: across patients, does MMP14 track the 29-gene programme
      inside malignant cells? If MMP14 is merely a passenger of the programme,
      r is high; if it is an independent axis, r is low. Both outcomes are
      informative and were written up either way.

Choices that a reader should be able to check:

  * the unit of analysis is the patient. Cells within a tumour are not
    independent, so a cell-level correlation with n = 24,000 would be a
    pseudoreplication error and its p-value meaningless.
  * pseudobulk per patient is the mean of log1p(CP10K) over that patient's cells
    in the compartment, which is the usual average-expression definition.
  * this arm contains only malignant and normal epithelium, so the bulk-cohort
    stromal confound cannot arise here: fibroblasts are a different cell type and
    are excluded by construction.

Usage: python scripts/f9h_second_cohort_sc.py
Input : results/f9/sec_sc_cache.npz, sec_sc_symbols.tsv, sec_sc_lib.npz,
        data/GSE176078/.../metadata.csv
"""
import os
import numpy as np
import pandas as pd
from scipy import sparse, stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results/f9")
META = os.path.join(ROOT, "data/GSE176078/Wu_etal_2021_BRCA_scRNASeq/metadata.csv")
MIN_CELLS = 10
rng = np.random.default_rng(20261214)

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

## ---------- load ----------
z = np.load(os.path.join(RES, "sec_sc_cache.npz"), allow_pickle=True)
lib = np.load(os.path.join(RES, "sec_sc_lib.npz"), allow_pickle=True)
counts = sparse.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
libs = lib["lib"]
barcodes = lib["barcodes"].astype(str)

col_syms = {}
for ln in open(os.path.join(RES, "sec_sc_symbols.tsv")):
    k, s = ln.rstrip("\n").split("\t")
    for sym in s.split(";"):
        col_syms.setdefault(sym, []).append(int(k))

## gene row of the cache -> symbol list; a symbol with several rows is summed
multi = {s: v for s, v in col_syms.items() if len(v) > 1}
print("cache: %d cells x %d gene rows; %d symbols%s"
      % (counts.shape[0], counts.shape[1], len(col_syms),
         ("; multi-row symbols summed: " + ",".join(sorted(multi))) if multi else ""))

## ---------- normalise ----------
## log1p(CP10K) per cell, then sums over duplicated symbol rows
cp = counts.multiply(1e4 / np.maximum(libs, 1)[:, None]).tocsr()
cp.data = np.log1p(cp.data)
syms = sorted(col_syms)
expr = np.zeros((cp.shape[0], len(syms)), dtype=np.float32)
for j, s in enumerate(syms):
    v = np.asarray(cp[:, col_syms[s]].sum(axis=1)).ravel()
    expr[:, j] = v
E = pd.DataFrame(expr, index=barcodes, columns=syms)
print("expression table: %d cells x %d symbols" % E.shape)

## ---------- patient x compartment ----------
meta = pd.read_csv(META, index_col=0)
meta = meta.reindex(barcodes)
assert meta["orig.ident"].notna().all(), "barcodes do not align with the metadata"
meta["compartment"] = meta["celltype_major"].map(
    {"Cancer Epithelial": "cancer", "Normal Epithelial": "normal"})
epi = meta[meta["compartment"].notna()]
print("epithelial cells: %d (cancer %d / normal %d)"
      % (len(epi), (epi.compartment == "cancer").sum(), (epi.compartment == "normal").sum()))

cnt = epi.groupby(["orig.ident", "compartment"]).size().unstack(fill_value=0)
for c in ("cancer", "normal"):
    if c not in cnt:
        cnt[c] = 0
paired = cnt[(cnt.cancer >= MIN_CELLS) & (cnt.normal >= MIN_CELLS)].index.tolist()
cancer_only = cnt[cnt.cancer >= MIN_CELLS].index.tolist()
print("patients: %d total, %d with >=%d cells in both compartments, %d with cancer only"
      % (cnt.shape[0], len(paired), MIN_CELLS, len(cancer_only)))

def pseudobulk(patients, compartment):
    idx = epi[(epi["compartment"] == compartment) & epi["orig.ident"].isin(patients)].index
    g = E.loc[idx].groupby(meta.loc[idx, "orig.ident"]).mean()
    return g.reindex(patients)

pb_c = pseudobulk(paired, "cancer")
pb_n = pseudobulk(paired, "normal")
pb_c_all = pseudobulk(cancer_only, "cancer")

def zscore(df):
    return df.sub(df.mean(axis=0), axis=1).div(df.std(axis=0, ddof=1), axis=1)

def score(df, genes, drop_self=False):
    g = [x for x in genes if x in df.columns]
    if drop_self:
        g = [x for x in g if x != "MMP14"]
    return zscore(df[g]).mean(axis=1), len(g)

## ---------- T1 / T2: paired compartment contrast ----------
both = pd.concat([pb_c.add_suffix("_cancer"), pb_n.add_suffix("_normal")], axis=1)
rows = []

t1 = stats.wilcoxon(pb_c["MMP14"], pb_n["MMP14"])
rows.append(dict(test="T1 MMP14 cancer vs normal", n=len(paired),
                 statistic=float(t1.statistic), p=t1.pvalue,
                 median_delta_log2=float((pb_c["MMP14"] - pb_n["MMP14"]).median()),
                 detail="paired Wilcoxon signed-rank, log1p(CP10K)"))

## score on the 2 x n columns so both arms share one z reference; a per-gene
## z-score is affine, so the paired difference is unaffected by that choice
sc_both = pd.concat([pb_c, pb_n], axis=0)
s_inv, n_inv = score(sc_both, PROGRAMS["invasion_ecm"], drop_self=True)
sc_c, sc_n = s_inv.iloc[:len(paired)], s_inv.iloc[len(paired):]
t2 = stats.wilcoxon(sc_c.values, sc_n.values)
rows.append(dict(test="T2 invasion29 cancer vs normal", n=len(paired),
                 statistic=float(t2.statistic), p=t2.pvalue,
                 median_delta_log2=float((sc_c.values - sc_n.values).max() * 0 +
                                         np.median(sc_c.values - sc_n.values)),
                 detail="%d-gene score, paired Wilcoxon" % n_inv))

## direction check: how many patients go the same way
rows[-2]["n_higher_in_cancer"] = int((pb_c["MMP14"] > pb_n["MMP14"]).sum())
rows[-1]["n_higher_in_cancer"] = int((sc_c.values > sc_n.values).sum())
res_t = pd.DataFrame(rows)
print("\n-- compartment contrasts --")
print(res_t.to_string(index=False))

## ---------- T3: MMP14 against the programme, malignant cells only ----------
inv_c, n_used = score(pb_c_all, PROGRAMS["invasion_ecm"], drop_self=True)
cor = []
for p, gs in PROGRAMS.items():
    s, k = score(pb_c_all, gs, drop_self=(p == "invasion_ecm"))
    r, pv = stats.spearmanr(pb_c_all["MMP14"], s)
    cor.append(dict(program=p, n_genes=k, spearman_r=r, p=pv,
                    n_patients=len(cancer_only)))
cor = pd.DataFrame(cor).sort_values("spearman_r", ascending=False)
print("\n-- MMP14 against each programme, malignant cells, n=%d patients --" % len(cancer_only))
print(cor.to_string(index=False, float_format=lambda x: "%.4f" % x))

core_r = float(cor.loc[cor.program == "invasion_ecm", "spearman_r"].iloc[0])

## leave-one-gene-out: a correlation that hinges on one gene is not a programme
loo = []
inv_genes = [g for g in PROGRAMS["invasion_ecm"] if g != "MMP14" and g in pb_c_all.columns]
Zc = zscore(pb_c_all[inv_genes])
full = Zc.mean(axis=1)
for g in inv_genes:
    sub = Zc.drop(columns=g).mean(axis=1)
    loo.append((g, stats.spearmanr(pb_c_all["MMP14"], sub)[0]))
loo_r = np.array([v for _, v in loo])
print("leave-one-gene-out r: full %.3f, range %.3f-%.3f (gene with the largest drop: %s)"
      % (core_r, loo_r.min(), loo_r.max(), min(loo, key=lambda t: t[1])[0]))

## ---------- normal compartment, for contrast ----------
inv_n, _ = score(pb_n, PROGRAMS["invasion_ecm"], drop_self=True)
r_normal = stats.spearmanr(pb_n["MMP14"], inv_n)

## ---------- outputs ----------
res_t.to_csv(os.path.join(RES, "sec_sc_compartment.csv"), index=False)
cor.to_csv(os.path.join(RES, "sec_sc_program_correlation.csv"), index=False)
pd.DataFrame(loo, columns=["dropped_gene", "spearman_r"]).to_csv(
    os.path.join(RES, "sec_sc_leave_one_out.csv"), index=False)
pb_c.join(pb_n, lsuffix="_cancer", rsuffix="_normal").to_csv(
    os.path.join(RES, "sec_sc_pseudobulk_paired.csv"))
pb_c_all.to_csv(os.path.join(RES, "sec_sc_pseudobulk_cancer.csv"))
cnt.to_csv(os.path.join(RES, "sec_sc_cell_counts.csv"))

summary = dict(n_patients_total=int(cnt.shape[0]), n_paired=len(paired),
               n_cancer=len(cancer_only),
               p_T1=float(t1.pvalue), d_T1=float((pb_c["MMP14"] - pb_n["MMP14"]).median()),
               p_T2=float(t2.pvalue),
               d_T2=float(np.median(sc_c.values - sc_n.values)),
               r_core=core_r, n_inv_genes=n_used,
               r_normal_given=r_normal.statistic, p_normal_given=r_normal.pvalue,
               r_loo_min=float(loo_r.min()), r_loo_max=float(loo_r.max()))
import json
json.dump(summary, open(os.path.join(RES, "sec_sc_summary.json"), "w"), indent=2)
print("\nwrote results/f9/sec_sc_*")
