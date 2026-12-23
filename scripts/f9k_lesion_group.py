#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
F9k -- descriptive lesion-type grouping (lytic vs mixed) on the nine-patient
test set.

The lesion field exists for 11 of the 12 BC patients (8 lytic, 3 mixed).  In
the nine-patient test set (BC_01,02,03,05,06,08,09,10,11) the split is 6 lytic
vs 3 mixed.  With C(9,3)=84 assignments the smallest attainable exact p is
0.0119 and the contrast has almost no power; this is reported descriptively
only, with no multiplicity correction.

Outputs: results/f9/lesion_group_descriptive.csv / .md
Usage  : python scripts/f9k_lesion_group.py
"""
import itertools
import os

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CPS = os.path.join(ROOT, "results", "f9", "cell_program_scores.csv")
XLS = os.path.join(ROOT, "data", "GSE266330", "supp",
                   "Supplimentary Tables_updated_2026-10",
                   "Table S1 patient infor_corrected_2026-10.xlsx")

NINE = ["BC_01", "BC_02", "BC_03", "BC_05", "BC_06",
        "BC_08", "BC_09", "BC_10", "BC_11"]


def cliff(a, b):
    s = np.subtract.outer(a, b)
    return (np.sum(s > 0) - np.sum(s < 0)) / (len(a) * len(b))


def main():
    clin = pd.read_excel(XLS, header=1)
    clin = clin[clin["cancer.id"].astype(str).str.startswith("BC")].copy()
    clin["patient"] = clin["cancer.id"].str.replace("BC", "BC_", regex=False)
    les = clin.drop_duplicates("patient").set_index("patient")["Lesion"].to_dict()

    cps = pd.read_csv(CPS)
    pm = cps[cps.patient.isin(NINE)].groupby("patient")[["MMP14"] +
        [c for c in cps.columns if c.startswith("sc_")]].mean()

    grp = {p: les.get(p) for p in NINE}
    print("lesion by patient:", grp)
    mixed = [p for p in NINE if grp[p] == "Mixed"]
    lytic = [p for p in NINE if grp[p] == "Lytic"]
    print("mixed", mixed, "lytic", lytic)
    rows = []
    for col in pm.columns:
        x = pm[col].values
        n1 = len(mixed)
        combos = list(itertools.combinations(range(len(NINE)), n1))
        obs = x[[NINE.index(p) for p in mixed]].mean() - x[[NINE.index(p) for p in lytic]].mean()
        cnt = 0
        for idx in combos:
            idx = list(idx)
            rest = [i for i in range(9) if i not in idx]
            d = x[idx].mean() - x[rest].mean()
            if abs(d) >= abs(obs) - 1e-12:
                cnt += 1
        rows.append(dict(variable=col,
                         mean_mixed=round(float(x[[NINE.index(p) for p in mixed]].mean()), 4),
                         mean_lytic=round(float(x[[NINE.index(p) for p in lytic]].mean()), 4),
                         diff_mixed_minus_lytic=round(float(obs), 4),
                         cliffs_delta=round(float(cliff(x[[NINE.index(p) for p in mixed]],
                                                         x[[NINE.index(p) for p in lytic]])), 3),
                         p_exact=round(cnt / len(combos), 4)))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(ROOT, "results", "f9", "lesion_group_descriptive.csv"),
               index=False)
    md = ["# F9k — lesion type (lytic vs mixed), descriptive only",
          "",
          "Nine-patient test set: lytic %d vs mixed %d; C(9,3)=84 assignments, smallest" % (len(lytic), len(mixed)),
          "attainable exact p = 0.0119. Reported descriptively; no multiplicity correction,",
          "and no claim of association. Across the 11 BC patients with a record the split",
          "is 8 lytic vs 3 mixed (BC_12 is missing).",
          "",
          "| variable | mean mixed | mean lytic | diff | Cliff's d | permutation p |",
          "|---|---|---|---|---|---|"]
    for _, r in out.iterrows():
        md.append("| %s | %.4f | %.4f | %+.4f | %+.3f | %.3f |" % (
            r.variable, r.mean_mixed, r.mean_lytic, r.diff_mixed_minus_lytic,
            r.cliffs_delta, r.p_exact))
    md += ["", "Source: `scripts/f9k_lesion_group.py`; clinical field `Lesion` from",
           "`Table S1 patient infor_corrected_2026-10.xlsx`."]
    open(os.path.join(ROOT, "results", "f9", "lesion_group_descriptive.md"), "w",
         encoding="utf-8").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
