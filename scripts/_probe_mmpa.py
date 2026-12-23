#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Probe rdMMPA FragmentMol output format on one molecule."""
from rdkit import Chem
from rdkit.Chem import rdMMPA

smi = "CC1(C)SCCN(S(=O)(=O)c2ccc(Oc3ccncc3)cc2)[C@H]1C(=O)NO"
m = Chem.MolFromSmiles(smi)
r = rdMMPA.FragmentMol(m, maxCuts=1, resultsAsMols=False)
print(len(r))
for x in r[:5]:
    print(repr(x))
