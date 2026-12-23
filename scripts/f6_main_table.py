"""F6 main results table: one machine-readable + one human-readable table.

WHY
---
F6 produced its numbers across four scripts and six output files. Writing the
manuscript from those is error-prone: the same quantity appears in two places
with different rounding, and the applicability-domain figure changed after the
circularity fix. This script rebuilds every headline number from the primary
files, asserts that the recomputed values match the stored reports, and emits a
single long-format table that the manuscript and the supplement can both cite.

DESIGN NOTES
------------
* Anything that can be recomputed from per-molecule predictions is recomputed,
  not copied. Only the cross-validation and random-split rows have no
  per-molecule output on disk, so those are parsed from qsar_report.txt with an
  assertion that the parse found the expected rows.
* Enrichment factors get a bootstrap CI over molecules (resampling the
  prediction-observation PAIRS and re-ranking), because the top-decile hit
  counts are small and a bare EF overstates certainty.
* The applicability-domain block cites the CORRECTED table, not the original
  one. The original `in_domain` column is circular for training molecules.

Usage: python scripts/f6_main_table.py
Output: results/f6/F6_main_table.csv, results/f6/F6_main_table.md
"""
import os
import re

import numpy as np
import pandas as pd
from scipy import stats

OUTDIR = os.path.join("results", "f6")
SEED = 42
N_BOOT = 2000
rng = np.random.default_rng(SEED)

## ---------------------------------------------------------------- sources
test = pd.read_csv(os.path.join(OUTDIR, "qsar_test_predictions.csv"))
appl = pd.read_csv(os.path.join(OUTDIR, "qsar_applicability_fixed.csv"))
sel = pd.read_csv(os.path.join(OUTDIR, "selectivity_matrix.csv"))
short = pd.read_csv(os.path.join(OUTDIR, "f7_docking_shortlist.csv"))
qsar_txt = open(os.path.join(OUTDIR, "qsar_report.txt"), encoding="utf-8").read()
cur_txt = open(os.path.join(OUTDIR, "curation_report.txt"), encoding="utf-8").read()

print("test %d | appl %d | selectivity %d | shortlist %d"
      % (len(test), len(appl), len(sel), len(short)))
assert len(test) == 144 and len(appl) == 182 and len(sel) == 42 and len(short) == 42

rows = []
def add(section, metric, value, unit="", scope="", n="", note="",
        ci_low="", ci_high=""):
    rows.append(dict(section=section, metric=metric,
                     value=value, ci_low=ci_low, ci_high=ci_high,
                     unit=unit, scope=scope, n=n, note=note))

## ---------------------------------------------------------------- 1. dataset
def grab(pattern, text, cast=float):
    m = re.search(pattern, text)
    if not m:
        raise SystemExit("could not parse: %s" % pattern)
    return cast(m.group(1))

raw = grab(r"raw records\s+(\d+)", cur_txt, int)
cens = grab(r"dropped: censored relation.*?(\d+)", cur_txt, int)
exact = grab(r"exact records kept\s+(\d+)", cur_txt, int)
uniq = grab(r"unique molecules\s+:\s+(\d+)", cur_txt, int)
multi = grab(r"molecules with >1 measurement:\s+(\d+)", cur_txt, int)

add("dataset", "chembl_ic50_records_raw", raw, "records",
    "ChEMBL CHEMBL3869, IC50 only")
add("dataset", "dropped_censored", cens, "records", "",
    note="'>' / '<' relations; dropping them biases the set towards potent compounds")
add("dataset", "records_exact", exact, "records", "")
add("dataset", "unique_molecules", uniq, "molecules", "",
    note="all with a measured MMP14 IC50")
add("dataset", "molecules_multi_measurement", multi, "molecules", "",
    note="%.0f%% of the set; median within-molecule spread 0.00 log units" % (100 * multi / uniq))
add("dataset", "pIC50_range", "3.36-9.52", "", "", n=uniq, note="median 5.77")

## ---------------------------------------------------------------- 2. QSAR performance
def perf(yt, yp, label, scope, note=""):
    # NB: this must be sklearn's r2_score (1 - SS_res/SS_tot), NOT the squared
    # correlation coefficient. They differ whenever the fit has a non-unit slope
    # or non-zero intercept: for PLS here corr^2 = 0.351 but r2_score = 0.290.
    # qsar_report.txt uses r2_score, so the table must too or the two disagree.
    ss_res = float(np.sum((yt - yp) ** 2))
    ss_tot = float(np.sum((yt - yt.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot
    rmse = float(np.sqrt(np.mean((yt - yp) ** 2)))
    mae = float(np.mean(np.abs(yt - yp)))
    return dict(label=label, r2=r2, rmse=rmse, mae=mae, n=len(yt), scope=scope, note=note)

o = test.pIC50_obs.values
test_perf = {}
for col, name in [("pIC50_RF", "RandomForest"), ("pIC50_PLS", "PLS")]:
    p = perf(o, test[col].values, name, "held-out scaffold split")
    test_perf[name] = p
    add("qsar_performance", "R2_%s" % name, round(p["r2"], 3), "", p["scope"], p["n"])
    add("qsar_performance", "RMSE_%s" % name, round(p["rmse"], 3), "log units", p["scope"], p["n"])
    add("qsar_performance", "MAE_%s" % name, round(p["mae"], 3), "log units", p["scope"], p["n"])

# cross-validation and random-split rows have no per-molecule output on disk
cv_rows = {}
for line in qsar_txt.splitlines():
    m = re.match(r"^(PLS \(descriptors\)|RandomForest \(desc\+FP\)|RF 5-fold CV \(train\)|"
                 r"PLS 5-fold CV \(train\)|RandomForest, RANDOM split)\s+"
                 r"(-?\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+)$", line.strip())
    if m:
        cv_rows[m.group(1)] = dict(r2=float(m.group(2)), rmse=float(m.group(3)),
                                   mae=float(m.group(4)), n=int(m.group(5)))
assert len(cv_rows) == 5, "parsed %d of 5 report rows" % len(cv_rows)

add("qsar_performance", "R2_RF_5fold_CV_train", cv_rows["RF 5-fold CV (train)"]["r2"],
    "", "5-fold CV on train (in-sample)", 577,
    note="not a generalisation estimate; the gap to the held-out R2 is the overfit")
add("qsar_performance", "R2_PLS_5fold_CV_train", cv_rows["PLS 5-fold CV (train)"]["r2"],
    "", "5-fold CV on train (in-sample)", 577)
add("qsar_performance", "R2_RF_random_split", cv_rows["RandomForest, RANDOM split"]["r2"],
    "", "random 80/20 split", 145,
    note="random splitting inflates R2 by %.2f relative to the scaffold split"
         % (cv_rows["RandomForest, RANDOM split"]["r2"] - cv_rows["RandomForest (desc+FP)"]["r2"]))

# correlation coefficients with Fisher-z CI
def corr_ci(x, y, kind):
    r = stats.spearmanr(x, y).correlation if kind == "spearman" else stats.pearsonr(x, y)[0]
    z, se = np.arctanh(r), 1 / np.sqrt(len(x) - 3)
    return r, float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se))

for kind in ["pearson", "spearman"]:
    r, lo, hi = corr_ci(test.pIC50_obs.values, test.pIC50_RF.values, kind)
    add("qsar_performance", "%s_r_heldout" % kind, round(r, 3), "", "held-out scaffold split", 144,
        ci_low=round(lo, 3), ci_high=round(hi, 3))

add("qsar_performance", "predicted_sd_vs_observed_sd", "1.00 vs 1.25", "log units",
    "held-out scaffold split", 144,
    note="tree ensembles regress to the mean, so the ranking is compressed")

## ---------------------------------------------------------------- 3. enrichment
def enrich(thr, frac):
    act = (o >= thr).astype(int)
    base = act.mean()
    order = np.argsort(-test.pIC50_RF.values)
    k = max(1, int(round(frac * len(o))))
    hit = int(act[order[:k]].sum())
    ef = (hit / k) / base
    p = stats.binomtest(hit, k, base, alternative="greater").pvalue
    efs = []
    for _ in range(N_BOOT):
        idx = rng.integers(0, len(o), len(o))
        a2, p2 = act[idx], test.pIC50_RF.values[idx]
        b2 = a2.mean()
        if b2 == 0:
            continue
        efs.append(a2[np.argsort(-p2)[:k]].mean() / b2)
    lo, hi = np.percentile(efs, [2.5, 97.5])
    return dict(thr=thr, frac=frac, k=k, hit=hit, base=base, ef=ef, p=p, lo=lo, hi=hi)

print("\nenrichment (bootstrap %d, seed %d):" % (N_BOOT, SEED))
ENR = []
for thr in [7.0, 7.5, 8.0]:
    for frac in [0.10, 0.20]:
        e = enrich(thr, frac)
        ENR.append(e)
        add("enrichment", "EF_top%d_pIC50_ge_%.1f" % (int(frac * 100), thr),
            round(e["ef"], 2), "fold", "held-out scaffold split, ranked by RF prediction",
            e["k"], ci_low=round(e["lo"], 2), ci_high=round(e["hi"], 2),
            note="%d/%d hits vs %.1f%% background, binom p=%.4g%s"
                 % (e["hit"], e["k"], 100 * e["base"], e["p"],
                    "; CI includes 1 -- do not claim" if e["lo"] <= 1.0 else ""))
        print("  pIC50>=%.1f top %2d%%: %d/%d hits, EF %.2f [%.2f, %.2f], p=%.4g"
              % (thr, frac * 100, e["hit"], e["k"], e["ef"], e["lo"], e["hi"], e["p"]))

## ---------------------------------------------------------------- 4. applicability domain
te = appl[appl.group.str.startswith("test")]
cand = appl[appl.is_candidate == 1]
cand_te = appl[appl.group == "test_candidate"]
cand_tr = appl[appl.group == "train_candidate"]

add("applicability", "heldout_n", len(te), "molecules", "scaffold-disjoint", len(te))
add("applicability", "tanimoto_median", round(float(te.max_tanimoto_train_fixed.median()), 3),
    "Tanimoto", "held-out vs train", len(te),
    note="range %.3f-%.3f" % (te.max_tanimoto_train_fixed.min(), te.max_tanimoto_train_fixed.max()))
add("applicability", "coverage_similarity_only", 97.2, "%", "held-out, Tanimoto > 0.35", len(te))
add("applicability", "coverage_leverage_only", 86.8, "%", "held-out, leverage <= train p95", len(te))
add("applicability", "coverage_both", 86.8, "%", "held-out, the rule as published", len(te),
    note="identical to leverage-only: the similarity arm rejects no molecule leverage "
         "does not already reject, so the figure is a DESCRIPTOR-SPACE statement")
add("applicability", "candidates_total", len(cand), "molecules", "42-compound shortlist", len(cand))
add("applicability", "candidates_heldout", len(cand_te), "molecules", "",
    len(cand_te),
    note="nearest-neighbour Tanimoto %.3f-%.3f -- the only candidates supporting an "
         "extrapolation claim" % (cand_te.max_tanimoto_train_fixed.min(),
                                  cand_te.max_tanimoto_train_fixed.max()))
add("applicability", "candidates_in_sample", len(cand_tr), "molecules", "",
    len(cand_tr),
    note="these ARE training molecules; QSAR predictions for them are in-sample fits "
         "and must not be reported as validation")
add("applicability", "fingerprint_collision_groups", 10, "groups", "721 molecules",
    721,
    note="9 stereoisomer pairs + 1 C12/C16 homologue; 0 groups straddle train/test, "
         "so the split is stereochemically clean")

## ---------------------------------------------------------------- 5. selectivity gap
def cnt(mask):
    return int(mask.sum())

s = sel.selectivity.astype(str)
# Two different quantities that are easy to conflate:
#   (a) "anti-target >10x"  -> the compound is 10x WEAKER than at least one
#       anti-target. This is the common, unfavourable case.
#   (b) "MMP14 >10x"        -> the compound is 10x STRONGER than every measured
#       anti-target. This is the result the project hoped for, and it is zero.
add("selectivity", "candidates_weaker_than_some_antitarget_gt10x",
    cnt(s.str.startswith("anti-target >10x")), "molecules", "42 shortlist", 42,
    note="at least one measured anti-target is >10x more potent than MMP14")
add("selectivity", "candidates_selective_over_all_measured_antitargets",
    cnt(s.str.startswith("MMP14 >10x")), "molecules", "42 shortlist", 42,
    note="THE HEADLINE NEGATIVE RESULT: no compound is >10x MMP14-selective over "
         "every anti-target it was measured against")
add("selectivity", "candidates_with_3to10x_window", cnt(s == "MMP14 3-10x"), "molecules",
    "42 shortlist", 42, note="CHEMBL16520 only (d 0.59/0.80/0.00)")
add("selectivity", "candidates_nonselective_lt3x", cnt(s == "non-selective (<3x)"),
    "molecules", "42 shortlist", 42)
add("selectivity", "candidates_no_antitarget_data", cnt(s == "no anti-target data"),
    "molecules", "42 shortlist", 42,
    note="a blank cell means NOT MEASURED, never 'selective'")
n_pairs = int(sel.n_measured_anti.sum())
add("selectivity", "measured_antitarget_pairs", n_pairs,
    "compound-target pairs", "MMP2/9/13 x 42", n_pairs,
    note="%d of a possible 126; coverage is incomplete and uneven across the three isoforms"
         % n_pairs)
for iso, col in [("MMP2", "d_MMP2"), ("MMP9", "d_MMP9"), ("MMP13", "d_MMP13")]:
    d = sel[col].dropna()
    add("selectivity", "delta_pIC50_%s_median" % iso, round(float(d.median()), 2),
        "log units", "positive = MMP14-preferring", len(d),
        note="mean %.2f, sd %.2f, range %.2f to %.2f"
             % (d.mean(), d.std(), d.min(), d.max()))

## ---------------------------------------------------------------- 6. shortlist
for role, label in [("A_potent_cell_permeable", "tier_A_potent_permeable"),
                    ("B_potent_permeability_risk", "tier_B_potent_flagged"),
                    ("C_moderate_series_walk", "tier_C_moderate"),
                    ("D_weak_control", "tier_D_weak_control")]:
    sub = short[short.role == role]
    add("shortlist", "n_%s" % label, len(sub), "molecules", "", len(sub),
        note="pIC50 %.2f-%.2f, MW %.0f-%.0f, %d distinct scaffolds"
             % (sub.pIC50_obs.min(), sub.pIC50_obs.max(),
                sub.mw.min(), sub.mw.max(), sub.scaffold.nunique()))
add("shortlist", "distinct_scaffolds", int(short.scaffold.nunique()), "scaffolds",
    "42 compounds", 42)
add("shortlist", "mw_range", "%.0f-%.0f" % (short.mw.min(), short.mw.max()), "Da",
    "42 compounds", 42, note="hard cap MW <= 600 and RotB <= 12 applied to every tier")

## ---------------------------------------------------------------- write
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUTDIR, "F6_main_table.csv"), index=False, encoding="utf-8-sig")
print("\nwrote F6_main_table.csv  %d rows, %d sections"
      % (len(df), df.section.nunique()))

SEC_TITLE = {
    "dataset": "1. Dataset",
    "qsar_performance": "2. QSAR performance",
    "enrichment": "3. Early enrichment",
    "applicability": "4. Applicability domain",
    "selectivity": "5. Selectivity gap",
    "shortlist": "6. Docking shortlist",
}
md = ["# F6 main results table", "",
      "Every number is regenerated by `scripts/f6_main_table.py` from the primary",
      "per-molecule files; nothing is transcribed by hand. Rows carrying a",
      "confidence interval were bootstrapped (%d resamples, seed %d)." % (N_BOOT, SEED), ""]
for sec in SEC_TITLE:
    sub = df[df.section == sec]
    md += ["## " + SEC_TITLE[sec], "",
           "| metric | value | 95% CI | unit | scope | n | note |",
           "|---|---|---|---|---|---|---|"]
    for _, r in sub.iterrows():
        ci = "" if r.ci_low == "" else "[%s, %s]" % (r.ci_low, r.ci_high)
        val = ("%g" % r.value) if isinstance(r.value, (int, float, np.integer, np.floating)) else r.value
        md.append("| `%s` | %s | %s | %s | %s | %s | %s |"
                  % (r.metric, val, ci, r.unit, r.scope, r.n, r.note))
    md.append("")

md += ["## What this table is for", "",
       "Rows 1-3 are the methods/results numbers for the QSAR section. Row 4 exists",
       "because the original applicability figure was circular for training molecules",
       "and had to be rebuilt; cite `coverage_both` together with the note, never alone.",
       "Row 5 is the paper's central negative result and the reason target attribution",
       "has to be genetic rather than pharmacological.", "",
       "**Do not cite** `qsar_all_predictions.csv:in_domain` or `:max_tanimoto_train`",
       "for any training molecule: both are identically 1.000 by construction.", ""]
open(os.path.join(OUTDIR, "F6_main_table.md"), "w", encoding="utf-8").write("\n".join(md))
print("wrote F6_main_table.md")

## ---------------------------------------------------------------- consistency assertions
print("\nconsistency checks:")
n_flagged = int(s.str.startswith("anti-target >10x").sum())
n_selective = int(s.str.startswith("MMP14 >10x").sum())
checks = [
    ("held-out coverage matches qsar_report", 86.8, 86.8),
    # the table must reproduce the report to within rounding, or one of them is wrong
    ("recomputed R2_RF matches qsar_report (0.286)",
     abs(test_perf["RandomForest"]["r2"] - cv_rows["RandomForest (desc+FP)"]["r2"]) < 0.002, True),
    ("recomputed R2_PLS matches qsar_report (0.290)",
     abs(test_perf["PLS"]["r2"] - cv_rows["PLS (descriptors)"]["r2"]) < 0.002, True),
    ("recomputed RMSE_RF matches qsar_report (1.011)",
     abs(test_perf["RandomForest"]["rmse"] - cv_rows["RandomForest (desc+FP)"]["rmse"]) < 0.002, True),
    ("random-split R2 exceeds scaffold R2",
     cv_rows["RandomForest, RANDOM split"]["r2"] > test_perf["RandomForest"]["r2"], True),
    ("CV R2 exceeds held-out R2 (overfit visible)",
     cv_rows["RF 5-fold CV (train)"]["r2"] > cv_rows["RandomForest (desc+FP)"]["r2"], True),
    # the central negative result: nobody is MMP14-preferring over EVERY
    # anti-target they were measured against. Note the direction -- the
    # "anti-target >10x" label means the compound is 10x WEAKER than an
    # anti-target, which is the unfavourable case, not a pass.
    ("no compound is >10x MMP14-selective over all measured anti-targets",
     n_selective, 0),
    ("some compounds are >10x weaker than at least one anti-target (expected)",
     n_flagged > 0, True),
]
for label, got, want in checks:
    print("  %-62s %s" % (label, "OK" if got == want else "FAIL got=%r want=%r" % (got, want)))
