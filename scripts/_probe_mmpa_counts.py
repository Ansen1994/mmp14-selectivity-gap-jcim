#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Probe: counts of single-cut MMPA fragment keys over the 721 MMP14 molecules."""
import collections
import time

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMMPA

RDLogger.DisableLog("rdApp.*")
t0 = time.time()
df = pd.read_csv("results/f9/family_audit_matrix.csv", encoding="utf-8-sig")
print("rows", len(df), "cols", list(df.columns)[:6])

core_map = collections.defaultdict(set)
ncut = []
for i, smi in enumerate(df["smiles"]):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        continue
    res = rdMMPA.FragmentMol(m, maxCuts=1, resultsAsMols=False)
    ncut.append(len(res))
    for _, s in res:
        parts = s.split(".")
        if len(parts) != 2:
            continue
        a, b = parts
        core_map[a].add((i, b))
        core_map[b].add((i, a))

print("molecules", len(df), "cuts median", sorted(ncut)[len(ncut)//2],
      "max", max(ncut), "cores", len(core_map), "t", round(time.time()-t0, 1))

sizes = [len(v) for v in core_map.values()]
print("core group sizes: max", max(sizes), "n groups>=2", sum(1 for x in sizes if x >= 2),
      "n groups>=3", sum(1 for x in sizes if x >= 3))

# count unique molecule pairs that share at least one core with different side
pairs = set()
for core, entries in core_map.items():
    ent = list(entries)
    if len(ent) < 2:
        continue
    # if all same molecule repeated, skip
    for x in range(len(ent)):
        i, si = ent[x]
        for y in range(x + 1, len(ent)):
            j, sj = ent[y]
            if i == j or si == sj:
                continue
            pairs.add((i, j) if i < j else (j, i))
print("unique matched molecule pairs:", len(pairs), "t", round(time.time()-t0, 1))
