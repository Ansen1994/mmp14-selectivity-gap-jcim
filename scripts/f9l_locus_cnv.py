#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
F9l -- is MMP14 expression consistent with the copy number at its own locus?

MMP14 sits on chromosome 14 (14q11.2; ~22.9 Mb, hg19).  CopyKAT bin-level
profiles (per cell) are summarised over chr14:21.8-24.0 Mb (8 bins of ~220 kb)
and merged with the per-cell MMP14 expression of the 4,639 audited cells.
Reports the cell-level and sample-level Spearman correlation and the mean
locus copy number of MMP14-positive vs MMP14-negative cells.

Outputs: results/f9/mmp14_locus_cnv_cells.csv  (per-cell merged table)
         results/f9/mmp14_locus_cnv_summary.csv (per-sample + overall)
         results/f9/F9l_cnv_expression.md
Usage  : python scripts/f9l_locus_cnv.py
"""
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CNV = os.path.join(ROOT, "results", "cnv")
CPS = os.path.join(ROOT, "results", "f9", "cell_program_scores.csv")
LO, HI = 21_800_000, 24_000_000


def read_locus_cnv(tag):
    path = os.path.join(CNV, tag, tag + "_copykat_final_results_bin_by_cell.txt")
    if not os.path.exists(path):
        return None
    with open(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        cells = hdr[3:]
        sums = np.zeros(len(cells))
        nb = 0
        for line in f:
            p = line.split("\t", 3)
            if p[0] != "14":
                continue
            pos = int(float(p[1]))
            if pos < LO or pos > HI:
                continue
            if line.count("\t") != len(hdr) - 1:
                continue
            v = np.fromstring(p[3], sep="\t", dtype=float)
            if len(v) != len(cells):
                continue
            sums += v
            nb += 1
    if nb == 0:
        return None
    bc = [c.rsplit(".", 1)[0] for c in cells]
    return pd.DataFrame({"tag": tag, "barcode": bc, "cn_locus": sums / nb})


def main():
    cps = pd.read_csv(CPS, usecols=["tag", "barcode", "MMP14"])
    frames = []
    for tag in sorted(cps.tag.unique()):
        d = read_locus_cnv(tag)
        if d is None:
            print("missing", tag)
            continue
        m = d.merge(cps[cps.tag == tag][["barcode", "MMP14"]], on="barcode", how="inner")
        print(tag, "cells", len(d), "matched", len(m), "bins used?")
        frames.append(m)
    cells = pd.concat(frames, ignore_index=True)
    cells.to_csv(os.path.join(ROOT, "results", "f9", "mmp14_locus_cnv_cells.csv"),
                 index=False)

    rho, p = stats.spearmanr(cells.cn_locus, cells.MMP14)
    pos = cells[cells.MMP14 > 0]
    neg = cells[cells.MMP14 == 0]
    rows = [dict(scope="all cells", n=len(cells), spearman_rho=round(rho, 3),
                 p=float(p), mean_cn_pos=round(float(pos.cn_locus.mean()), 4),
                 mean_cn_neg=round(float(neg.cn_locus.mean()), 4),
                 n_pos=len(pos), n_neg=len(neg))]
    for tag, g in cells.groupby("tag"):
        r, pv = stats.spearmanr(g.cn_locus, g.MMP14) if g.MMP14.nunique() > 1 else (np.nan, np.nan)
        rows.append(dict(scope=tag, n=len(g), spearman_rho=round(float(r), 3),
                         p=float(pv) if pv == pv else None,
                         mean_cn_pos=round(float(g[g.MMP14 > 0].cn_locus.mean()), 4)
                         if (g.MMP14 > 0).any() else None,
                         mean_cn_neg=round(float(g[g.MMP14 == 0].cn_locus.mean()), 4)
                         if (g.MMP14 == 0).any() else None,
                         n_pos=int((g.MMP14 > 0).sum()),
                         n_neg=int((g.MMP14 == 0).sum())))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(ROOT, "results", "f9", "mmp14_locus_cnv_summary.csv"),
               index=False)

    # sample-level: mean CN vs mean MMP14 across 12 sections
    s = cells.groupby("tag").agg(cn=("cn_locus", "mean"), expr=("MMP14", "mean"),
                                 n=("MMP14", "size")).reset_index()
    sr, sp = stats.spearmanr(s.cn, s.expr)
    L = ["# F9l — MMP14 locus copy number vs MMP14 expression (CopyKAT bins)",
         "",
         "Chr14:21.8–24.0 Mb (MMP14 at ~22.9 Mb, hg19) per-cell mean of bin-level copy",
         "number, merged with per-cell MMP14 expression of the 4,639 audited cells.",
         "",
         "- all cells: n=%d, Spearman rho=%+.3f (p=%.2g)" % (len(cells), rho, p),
         "- MMP14+ cells n=%d, mean locus CN %.3f; MMP14-zero cells n=%d, mean %.3f"
         % (len(pos), pos.cn_locus.mean(), len(neg), neg.cn_locus.mean()),
         "- sample-level (12 sections): Spearman rho=%+.3f (p=%.3g)" % (sr, sp),
         "",
         "Per-sample summary is in `mmp14_locus_cnv_summary.csv`."]
    open(os.path.join(ROOT, "results", "f9", "F9l_cnv_expression.md"), "w",
         encoding="utf-8").write("\n".join(L) + "\n")
    print("\n".join(L))
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
