#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
F6 MMPA -- matched molecular pairs and selectivity cliffs (reviewer D5-1).

For every curated MMP14 molecule a single acyclic bond is cut (RDKit rdMMPA,
maxCuts=1).  Two molecules form a matched pair when they share a core (same
fragment SMILES, attachment dummy [*:1]) but carry a different substituent.
Cores are required to have >= 10 non-dummy heavy atoms, so tiny fragments
(C[*:1], O[*:1], ...) do not create spurious "pairs".

For each pair with anti-target measurements we compute
    d_delta = delta_i - delta_j,   delta = pIC50(MMP14) - pIC50(anti-target)
and count "selectivity cliffs" (|d_delta| >= 1 and >= 2 log units).

Outputs: results/f6/F6_mmpa_pairs.csv     (pairs with >=1 measured anti-target)
         results/f6/F6_mmpa_cliffs.csv    (pairs with |d_delta| >= 1)
         results/f6/F6_mmpa_summary.json
         results/f6/F6_mmpa_report.md
Usage  : python scripts/f6_mmpa.py
"""
import collections
import itertools
import json
import os

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMMPA

RDLogger.DisableLog("rdApp.*")
OUT = os.path.join("results", "f6")
MIN_CORE_HEAVY = 10
TARGETS = ["MMP2", "MMP9", "MMP13", "MMP1"]


def core_heavy(core_smi):
    m = Chem.MolFromSmiles(core_smi)
    if m is None:
        return 0
    return sum(1 for a in m.GetAtoms() if a.GetAtomicNum() > 0)


def main():
    df = pd.read_csv("results/f9/family_audit_matrix.csv", encoding="utf-8-sig")
    n = len(df)
    print("molecules", n)

    core_map = collections.defaultdict(dict)
    for i, smi in enumerate(df["smiles"]):
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        for _, s in rdMMPA.FragmentMol(m, maxCuts=1, resultsAsMols=False):
            parts = s.split(".")
            if len(parts) != 2:
                continue
            a, b = parts
            for core, side in ((a, b), (b, a)):
                core_map[core].setdefault(i, set()).add(side)

    # enumerate matched pairs on substantial cores
    pair_core = {}
    for core, mm in core_map.items():
        if len(mm) < 2 or core_heavy(core) < MIN_CORE_HEAVY:
            continue
        idx = sorted(mm)
        for i, j in itertools.combinations(idx, 2):
            if mm[i] == mm[j]:
                continue   # same substituent (same molecule drawn differently)
            key = (i, j)
            if key not in pair_core:
                pair_core[key] = core

    print("matched pairs (core >= %d heavy atoms): %d" % (MIN_CORE_HEAVY, len(pair_core)))

    rows = []
    p14 = df["pIC50_MMP14"].astype(float).values
    for (i, j), core in pair_core.items():
        d14 = p14[i] - p14[j]
        rec = dict(i=i, j=j, id_i=df.chembl_id.iloc[i], id_j=df.chembl_id.iloc[j],
                   core=core, pIC50_MMP14_i=p14[i], pIC50_MMP14_j=p14[j], d_pIC50_MMP14=d14)
        best = None
        for t in TARGETS:
            c = "pIC50_" + t
            a, b = df[c].iloc[i], df[c].iloc[j]
            if pd.isna(a) or pd.isna(b):
                continue
            di = p14[i] - float(a)
            dj = p14[j] - float(b)
            dd = di - dj
            rec["delta_i_" + t] = di
            rec["delta_j_" + t] = dj
            rec["d_delta_" + t] = dd
            if best is None or abs(dd) > abs(best[1]):
                best = (t, dd)
        if best is None:
            continue
        rec["target"] = best[0]
        rec["d_delta_max"] = best[1]
        rows.append(rec)

    pr = pd.DataFrame(rows)
    print("pairs with >=1 measured anti-target in both:", len(pr))
    pr.to_csv(os.path.join(OUT, "F6_mmpa_pairs.csv"), index=False)

    cliffs = pr[pr["d_delta_max"].abs() >= 1.0].copy()
    cliffs = cliffs.sort_values("d_delta_max", key=lambda s: -s.abs())
    cliffs.to_csv(os.path.join(OUT, "F6_mmpa_cliffs.csv"), index=False)

    # summary numbers
    summ = {
        "molecules": int(n),
        "min_core_heavy": MIN_CORE_HEAVY,
        "matched_pairs_total": len(pair_core),
        "pairs_with_antitarget": int(len(pr)),
        "cliffs_abs_ddelta_ge_1": int((pr.d_delta_max.abs() >= 1).sum()),
        "cliffs_abs_ddelta_ge_2": int((pr.d_delta_max.abs() >= 2).sum()),
        "pairs_abs_d14_ge_1": int((pr.d_pIC50_MMP14.abs() >= 1).sum()),
        "by_target_ge1": {t: int(((pr["target"] == t) &
                                  (pr["d_delta_max"].abs() >= 1)).sum()) for t in TARGETS},
        "n_pairs_any_target_ge1": int(sum(
            ((pr.get("d_delta_" + t).abs() >= 1)).sum() if ("d_delta_" + t) in pr else 0
            for t in TARGETS)),
    }
    with open(os.path.join(OUT, "F6_mmpa_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summ, fh, indent=2)

    # report
    L = ["# F6 MMPA — matched molecular pairs and selectivity cliffs", ""]
    L.append("Single-bond matched molecular pairs among the 721 curated MMP14 molecules;")
    L.append("shared core must have >= 10 non-dummy heavy atoms. For every pair the")
    L.append("change in selectivity is d_delta = ddelta = delta(i) - delta(j) with")
    L.append("delta = pIC50(MMP14) - pIC50(anti-target), sign-positive = MMP14 preferred.")
    L.append("")
    L.append("| quantity | n |")
    L.append("|---|---|")
    L.append("| unique matched pairs (core >= 10 heavy) | %d |" % len(pair_core))
    L.append("| pairs with both members measured on >=1 anti-target | %d |" % len(pr))
    L.append("| pairs with |d_delta| >= 1 (10-fold) | %d |" % summ["cliffs_abs_ddelta_ge_1"])
    L.append("| pairs with |d_delta| >= 2 (100-fold) | %d |" % summ["cliffs_abs_ddelta_ge_2"])
    L.append("| pairs with |d_pIC50(MMP14)| >= 1 | %d |" % summ["pairs_abs_d14_ge_1"])
    L.append("")
    L.append("By target (pairs with |d_delta| >= 1, using the pair's largest-shift target):")
    for t in TARGETS:
        L.append("- %s: %d" % (t, summ["by_target_ge1"][t]))
    L.append("")
    L.append("## Top 15 selectivity cliffs")
    L.append("")
    L.append("| rank | id_i | id_j | target | d_delta | d_pIC50(MMP14) | pIC50_MMP14 i/j |")
    L.append("|---|---|---|---|---|---|---|")
    for k, (_, r) in enumerate(cliffs.head(15).iterrows(), 1):
        L.append("| %d | %s | %s | %s | %+.2f | %+.2f | %.2f / %.2f |" % (
            k, r.id_i, r.id_j, r.target, r.d_delta_max, r.d_pIC50_MMP14,
            r.pIC50_MMP14_i, r.pIC50_MMP14_j))
    L.append("")
    L.append("## Selectivity window reaches")
    # how often does a cliff pair put the better member over a 10x window on its best target
    n_clear = 0
    for t in TARGETS:
        c = pr.get("d_delta_" + t)
        if c is None:
            continue
        ok = pr[(pr["d_delta_" + t].abs() >= 1)].copy()
        if len(ok):
            # better member delta positive for that target
            better_i = ok["delta_i_" + t] >= 0
            n_clear += int(better_i.sum())
    L.append("pairs at |d_delta|>=1 in which the better member has delta >= 0 on that target: %d"
             % n_clear)
    L.append("")
    with open(os.path.join(OUT, "F6_mmpa_report.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L[:30]))


if __name__ == "__main__":
    main()
