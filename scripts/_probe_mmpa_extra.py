#!/usr/bin/env python
# -*- coding: utf-8 -*-
import pandas as pd

pr = pd.read_csv("results/f6/F6_mmpa_pairs.csv")
df = pd.read_csv("results/f9/family_audit_matrix.csv", encoding="utf-8-sig")
T = ["MMP2", "MMP9", "MMP13", "MMP1"]
print("pairs", len(pr))
for t in T:
    c = "d_delta_" + t
    s = pr[c].dropna()
    print(t, "measured pairs", len(s), "|>=1|", int((s.abs() >= 1).sum()),
          "|>=2|", int((s.abs() >= 2).sum()))
any1 = pr[[("d_delta_" + t) for t in T]].abs().max(axis=1) >= 1
any2 = pr[[("d_delta_" + t) for t in T]].abs().max(axis=1) >= 2
print("any >=1", int(any1.sum()), "any >=2", int(any2.sum()))
# crossings: from delta<=0 to delta>=1 on the same target
cross = 0
for t in T:
    di, dj = pr["delta_i_" + t], pr["delta_j_" + t]
    m = di.notna() & dj.notna()
    cross += int(((di[m] >= 1) & (dj[m] <= 0)).sum() + ((dj[m] >= 1) & (di[m] <= 0)).sum())
print("crossings (<=0 -> >=1)", cross)

# window clearing members among the four known clearers
for s in ["CHEMBL178590", "CHEMBL5402198", "CHEMBL5204457", "CHEMBL474925"]:
    hit = pr[(pr.id_i == s) | (pr.id_j == s)]
    print(s, "cliff pairs", int((hit.d_delta_max.abs() >= 1).sum()), "/", len(hit))
# best windows within pairs: count pairs where better member delta>=1 on all measured targets
cnt = 0
for i, r in pr.iterrows():
    for side in ["i", "j"]:
        vals = []
        ok = True
        for t in T:
            col = "delta_%s_%s" % (side, t)
            if col in pr.columns and pd.notna(r.get(col)):
                vals.append(r[col])
            else:
                ok = False
        if ok and vals and min(vals) >= 1:
            cnt += 1
            break
print("pairs where a member clears 10x on all 4 targets:", cnt)
