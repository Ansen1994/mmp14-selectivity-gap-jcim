#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Quick read-only check of assay types in the ChEMBL MMP14 activity table."""
import pandas as pd

a = pd.read_csv("results/f6/chembl_CHEMBL3869_activities.csv")
print("rows", len(a))
print(a["standard_type"].value_counts(dropna=False).to_string())
print(a["standard_relation"].value_counts(dropna=False).to_string())
print(a["assay_type"].value_counts(dropna=False).to_string())
exact = a[(a.standard_relation == "=") & (a.standard_units == "nM")]
print("exact nM rows:", len(exact))
print(exact["assay_type"].value_counts(dropna=False).to_string())
print("unique mols exact nM:", exact.molecule_chembl_id.nunique())
for t in ["B", "F"]:
    s = exact[exact.assay_type == t]
    print(t, "rows", len(s), "mols", s.molecule_chembl_id.nunique())
b = exact[exact.assay_type == "B"]
f = exact[exact.assay_type == "F"]
only_b = set(b.molecule_chembl_id) - set(f.molecule_chembl_id)
only_f = set(f.molecule_chembl_id) - set(b.molecule_chembl_id)
both = set(b.molecule_chembl_id) & set(f.molecule_chembl_id)
print("mols B only / F only / both:", len(only_b), len(only_f), len(both))
