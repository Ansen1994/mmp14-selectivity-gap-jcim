#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
F6 MMPA controls (reviewer N3):
  * distinct matched pairs vs pair-target combinations for the crossing count;
  * same-document control: pairs whose two anti-target measurements share a
    ChEMBL document (same paper/assay source), and the subset that also shares
    a document for MMP14.

Outputs: results/f6/F6_mmpa_controls.json / .md
Usage  : python scripts/f6_mmpa_controls.py
"""
import collections
import csv
import json

import pandas as pd

TARGETS = ["MMP2", "MMP9", "MMP13", "MMP1"]


def main():
    acts = json.load(open("results/f9/family_activities_v2.json"))
    docs = collections.defaultdict(set)
    for k, v in acts.items():
        g = k.split("|")[0]
        for r in v:
            docs[(g, r["molecule"])].add(r["doc"])
    rows = list(csv.DictReader(open("results/f6/chembl_CHEMBL3869_activities.csv",
                                   encoding="utf-8-sig")))
    m14 = collections.defaultdict(set)
    for r in rows:
        if (r["standard_relation"] == "=" and r["standard_units"] == "nM"
                and r["standard_value"]):
            m14[r["molecule_chembl_id"]].add(r["document_chembl_id"])

    pr = pd.read_csv("results/f6/F6_mmpa_pairs.csv")

    # 1) crossing combinations vs distinct pairs
    cross_combos = 0
    cross_pairs = set()
    for i, r in pr.iterrows():
        for t in TARGETS:
            col = "d_delta_" + t
            if col not in pr.columns:
                continue
            v = r.get(col)
            if pd.isna(v):
                continue
            if abs(v) >= 1 and r["id_i"] and r["id_j"]:
                di, dj = r.get("delta_i_" + t), r.get("delta_j_" + t)
                if pd.notna(di) and pd.notna(dj) and ((di >= 1 and dj <= 0) or
                                                       (dj >= 1 and di <= 0)):
                    cross_combos += 1
                    cross_pairs.add((min(r.id_i, r.id_j), max(r.id_i, r.id_j)))

    # 2) same-document subsets
    same_doc = []
    same_both = []
    for i, r in pr.iterrows():
        t = r["target"]
        c = docs.get((t, r.id_i), set()) & docs.get((t, r.id_j), set())
        same_doc.append(bool(c))
        same_both.append(bool(c and (m14.get(r.id_i, set()) & m14.get(r.id_j, set()))))
    pr["same_doc_target"] = same_doc
    pr["same_doc_both"] = same_both

    def stats(df, label):
        return dict(label=label, pairs=int(len(df)),
                    ge1=int((df.d_delta_max.abs() >= 1).sum()),
                    ge1_pct=round(100 * (df.d_delta_max.abs() >= 1).mean(), 1),
                    ge2=int((df.d_delta_max.abs() >= 2).sum()),
                    ge2_pct=round(100 * (df.d_delta_max.abs() >= 2).mean(), 1))

    out = {
        "crossing_pair_target_combinations": cross_combos,
        "crossing_distinct_pairs": len(cross_pairs),
        "all": stats(pr, "all pairs"),
        "same_doc_target": stats(pr[pr.same_doc_target], "same-document anti-target"),
        "same_doc_both": stats(pr[pr.same_doc_both], "same-document both targets"),
    }
    json.dump(out, open("results/f6/F6_mmpa_controls.json", "w"), indent=2)

    L = ["# F6 MMPA controls (same-document restriction)", ""]
    L.append("distinct pairs crossing δ≤0→δ≥1: %d; pair–target combinations: %d"
             % (len(cross_pairs), cross_combos))
    L.append("")
    L.append("| subset | pairs | |Δδ|≥1 | |Δδ|≥2 |")
    L.append("|---|---|---|---|")
    for k, lab in [("all", "all pairs"), ("same_doc_target", "same-document anti-target"),
                   ("same_doc_both", "same-document anti-target + MMP14")]:
        s = out[k]
        L.append("| %s | %d | %d (%.1f%%) | %d (%.1f%%) |" % (
            lab, s["pairs"], s["ge1"], s["ge1_pct"], s["ge2"], s["ge2_pct"]))
    L.append("")
    L.append("A same-document pair means the two members' measurements for the pair's")
    L.append("largest-shift anti-target share at least one ChEMBL document (same paper/assay).")
    L.append("`same_doc_both` additionally requires a shared document for MMP14.")
    L.append("Source: F6_mmpa_pairs.csv + results/f9/family_activities_v2.json +")
    L.append("results/f6/chembl_CHEMBL3869_activities.csv; script scripts/f6_mmpa_controls.py.")
    open("results/f6/F6_mmpa_controls.md", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
