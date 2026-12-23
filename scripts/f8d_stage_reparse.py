#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
F8d step 1 -- re-parse the GSE20685 characteristics block by field NAME.

The deposited series matrix stores `!Sample_characteristics_ch1` as 16 rows of
"key: value" strings per sample.  In 83/327 samples the rows are shifted one
slot early from `subtype` onward (row 6 holds "time_to_metastasis (years)"
instead of "subtype"), so reading by row index corrupted stage/subtype for
those samples in F8.  Every value still carries its own key, so parsing the
key out of each cell recovers all fields for all 327 samples.

Output: results/f8/gse20685_clinical_fields_reparsed.csv
Usage : python scripts/f8d_stage_reparse.py
"""
import gzip
import os
from collections import Counter, defaultdict

import pandas as pd

SRC = r"E:\gse_data\GSE20685\GSE20685_series_matrix.txt.gz"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "f8", "gse20685_clinical_fields_reparsed.csv")


def unq(s):
    return s.strip().strip('"')


def main():
    with gzip.open(SRC, "rt", encoding="utf-8", errors="ignore") as f:
        hdr = [next(f) for _ in range(400)]

    acc = next(l for l in hdr if l.startswith("!Sample_geo_accession"))
    samples = [unq(x) for x in acc.rstrip("\n").split("\t")[1:]]
    print("samples:", len(samples))

    ch = [l for l in hdr if l.startswith("!Sample_characteristics_ch1")]
    rows = []
    for l in ch:
        v = [unq(x) for x in l.rstrip("\n").split("\t")]
        rows.append(v[1:])
    assert all(len(r) == len(samples) for r in rows)

    recs, dup = [], defaultdict(int)
    for j, sm in enumerate(samples):
        d = {}
        for r in rows:
            cell = r[j]
            if ":" not in cell:
                continue
            k, val = cell.split(":", 1)
            k = k.strip()
            val = val.strip()
            if k in d and d[k] not in ("", val):
                dup[k] += 1
            d[k] = val
        d["sample"] = sm
        recs.append(d)

    df = pd.DataFrame(recs)
    print("columns:", list(df.columns))
    print("duplicate conflicting keys:", dict(dup))
    print("\nempty counts:\n", df.isna().sum().to_string())
    for c in ["subtype", "t_stage", "n_stage", "m_stage",
              "regional_relapse", "adjuvant_chemotherapy",
              "neoadjuvant chemotherapy", "regimen (caf vs cmf)"]:
        print("\n==", c)
        print(df[c].fillna("<NA>").value_counts(dropna=False).to_string())

    df.to_csv(OUT, index=False)
    print("\nwrote", OUT)


if __name__ == "__main__":
    main()
