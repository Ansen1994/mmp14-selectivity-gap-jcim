#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
F9j -- seven-patient sensitivity: drop the two sections that lack a cell-type column.

BC_01_1 and BC_11_1 were shipped without a `type` column, so the epithelial
restriction used for the other sections could not be applied to their CopyKAT
calls (349 of 4,350 cells = 8.0%).  This script recomputes the patient-level
MMP14 contrast on the seven remaining patients (STE+ 3, STE- 4; C(7,3)=35).

Inputs : results/f9/cell_program_scores.csv  (per-cell MMP14, log-normalised)
Outputs: results/f9/seven_patient_sensitivity.csv
         results/f9/seven_patient_sensitivity.md

Usage  : python scripts/f9j_seven_patient_sensitivity.py
"""
import itertools
import os

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CSV = os.path.join(ROOT, "results", "f9", "cell_program_scores.csv")

STE = {"BC_01": "No", "BC_02": "Yes", "BC_03": "No", "BC_04": "No",
       "BC_05": "No", "BC_06": "Yes", "BC_08": "No", "BC_09": "No",
       "BC_10": "Yes", "BC_11": "Yes", "BC_12": None}
NINE = [p for p, v in STE.items() if v is not None and p != "BC_04"]
SEVEN = [p for p in NINE if p not in ("BC_01", "BC_11")]
assert len(NINE) == 9 and len(SEVEN) == 7


def cliff(a, b):
    s = np.subtract.outer(a, b)
    return (np.sum(s > 0) - np.sum(s < 0)) / (len(a) * len(b))


def contrast(df, patients, seed=1, B=5000):
    pm = df[df.patient.isin(patients)].groupby("patient")["MMP14"].mean()
    x = np.array([pm[p] for p in patients])
    yes = np.array([STE[p] == "Yes" for p in patients])
    n1 = int(yes.sum())
    combos = list(itertools.combinations(range(len(patients)), n1))
    obs = x[yes].mean() - x[~yes].mean()
    perm = np.array([x[list(idx)].mean()
                     - x[[i for i in range(len(patients)) if i not in idx]].mean()
                     for idx in combos])
    p_exact = float(np.mean(np.abs(perm) >= abs(obs) - 1e-12))
    delta = float(cliff(x[yes], x[~yes]))
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(B):
        a = rng.choice(x[yes], n1, replace=True)
        b = rng.choice(x[~yes], len(patients) - n1, replace=True)
        bs.append((a.mean() - b.mean(), cliff(a, b)))
    bs = np.array(bs)
    lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
    return {
        "n_patients": len(patients), "n_yes": n1, "n_no": len(patients) - n1,
        "n_perm": len(combos),
        "abs_diff": round(float(obs), 4),
        "diff_lo": round(float(lo[0]), 4), "diff_hi": round(float(hi[0]), 4),
        "cliff": round(delta, 3),
        "cliff_lo": round(float(lo[1]), 3), "cliff_hi": round(float(hi[1]), 3),
        "p_exact": round(p_exact, 4),
    }


def main():
    df = pd.read_csv(CSV)
    nine = contrast(df, NINE)
    seven = contrast(df, SEVEN)
    # the nine-patient row must reproduce the primary result exactly
    assert nine["abs_diff"] == 0.1302 and nine["cliff"] == 0.8 and nine["p_exact"] == 0.0238, nine

    rows = [dict(set="nine-patient primary", **nine),
            dict(set="seven-patient (minus BC_01, BC_11)", **seven)]
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(ROOT, "results", "f9", "seven_patient_sensitivity.csv"),
               index=False)
    md = [
        "# F9j — seven-patient sensitivity (sections without a cell-type column excluded)",
        "",
        "BC_01_1 and BC_11_1 lack the cell-type column; their CopyKAT calls could not be",
        "restricted to epithelial cells (349 of 4,350 cells, 8.0%). Dropping both leaves",
        "seven patients (STE+ 3, STE- 4; C(7,3)=35). Patient-level MMP14 = mean of per-cell",
        "log-normalised expression; exact permutation over all 35 assignments; 5,000",
        "patient-level bootstrap resamples for the confidence intervals.",
        "",
        "| set | n | STE+ / STE− | diff | 95% CI | Cliff δ | 95% CI | exact p |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        md.append("| %s | %d | %d / %d | %.4f | %.4f–%.4f | %.2f | %.2f–%.2f | %.4f |" % (
            r["set"], r["n_patients"], r["n_yes"], r["n_no"], r["abs_diff"],
            r["diff_lo"], r["diff_hi"], r["cliff"], r["cliff_lo"], r["cliff_hi"],
            r["p_exact"]))
    md += ["",
           "The nine-patient row reproduces the primary result in `gene_level_selfcheck.csv`",
           "(0.1302, δ 0.80, p 0.0238) by assertion.",
           "", "Source: `scripts/f9j_seven_patient_sensitivity.py`."]
    open(os.path.join(ROOT, "results", "f9", "seven_patient_sensitivity.md"),
         "w", encoding="utf-8").write("\n".join(md) + "\n")
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
