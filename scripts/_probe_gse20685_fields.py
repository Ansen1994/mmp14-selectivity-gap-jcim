#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Read-only probe of the GSE20685 series-matrix characteristics block."""
import collections
import gzip

P = r"E:\gse_data\GSE20685\GSE20685_series_matrix.txt.gz"

with gzip.open(P, "rt", encoding="utf-8", errors="ignore") as f:
    lines = [next(f) for _ in range(400)]

ch = [l for l in lines if l.startswith("!Sample_characteristics_ch1")]
print("n char lines", len(ch))
for i, l in enumerate(ch):
    v = [x.strip().strip('"') for x in l.rstrip("\n").split("\t")]
    vals = v[1:]
    pref = [x.split(":")[0].strip() for x in vals if ":" in x]
    c = collections.Counter(pref)
    print(i, len(vals), dict(list(c.most_common(8))))

print("--- first tokens of each line")
for i, l in enumerate(ch):
    v = [x.strip().strip('"') for x in l.rstrip("\n").split("\t")]
    print(i, v[1:8])
