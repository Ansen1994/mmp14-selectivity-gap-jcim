#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Show biggest MMPA core groups to decide a minimum-core-size filter."""
import collections

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMMPA

RDLogger.DisableLog("rdApp.*")
df = pd.read_csv("results/f9/family_audit_matrix.csv", encoding="utf-8-sig")
core_map = collections.defaultdict(set)
for i, smi in enumerate(df["smiles"]):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        continue
    for _, s in rdMMPA.FragmentMol(m, maxCuts=1, resultsAsMols=False):
        parts = s.split(".")
        if len(parts) != 2:
            continue
        a, b = parts
        core_map[a].add((i, b))
        core_map[b].add((i, a))

top = sorted(core_map.items(), key=lambda kv: -len(kv[1]))[:15]
for core, ent in top:
    mols = {i for i, _ in ent}
    print(len(ent), "entries /", len(mols), "mols |", core[:70])
print("--- by core heavy atoms")
sizes = collections.Counter()
for core, ent in core_map.items():
    m = Chem.MolFromSmiles(core.replace("[*:1]", "*"))
    heavy = m.GetNumHeavyAtoms() if m else 0
    sizes[min(heavy, 20)] += 1
for k in sorted(sizes):
    print("core heavy<=", k, sizes[k])
