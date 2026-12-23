#!/usr/bin/env python
# -*- coding: utf-8 -*-
import time
p = r"results\cnv\BC_02_1\BC_02_1_copykat_final_results_bin_by_cell.txt"
t0 = time.time()
with open(p, "r") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    print("columns", len(hdr), hdr[:6], hdr[-2:])
    n = 0
    pos14 = []
    for line in f:
        n += 1
        parts = line.split("\t", 3)
        if parts[0] == "14":
            pos14.append(int(float(parts[1])))
print("rows", n, "chr14 rows", len(pos14), "min/max chr14", min(pos14), max(pos14))
print("near 22.8M:", [x for x in pos14 if 21_000_000 < x < 25_000_000][:20])
print("time", round(time.time() - t0, 1))
