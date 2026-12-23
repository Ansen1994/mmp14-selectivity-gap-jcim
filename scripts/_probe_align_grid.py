#!/usr/bin/env python
# -*- coding: utf-8 -*-
import importlib.util, csv
from Bio import Align
from Bio.Align import substitution_matrices

spec = importlib.util.spec_from_file_location("f7d", "scripts/f7d_family_conservation.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)

txt = m.fetch_fasta(); acc2seq = m.parse_acc(txt)
wt = {int(r["position"]): r for r in csv.DictReader(open("results/f7/F7b_pocket_conservation_wildtype.csv", encoding="utf-8-sig"))}
offs = list(wt)
acc_of = dict(m.MEMBERS)
ref = acc2seq["P45452"]

def mapq(qseq, open_gap, ext, mode="global", ref_r=(152, 277)):
    al = Align.PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = open_gap; al.extend_gap_score = ext; al.mode = mode
    ms = list(m.MOTIF.finditer(qseq)); i0 = ms[0].start()
    q0, q1 = max(0, i0-80), min(len(qseq), i0+55)
    a = al.align(ref[ref_r[0]-1:ref_r[1]], qseq[q0:q1])[0]
    s0, s1 = str(a[0]), str(a[1])
    pos = ref_r[0]; posq = q0+1; mapping = {}
    for c0, c1 in zip(s0, s1):
        if c0 != "-": mapping[pos] = posq if c1 != "-" else None; pos += 1
        if c1 != "-": posq += 1
    out = {}
    for o in offs:
        qp = mapping.get(222+o)
        out[o] = qseq[qp-1] if qp else "-"
    return out

for og in [-4, -5, -6, -7, -8, -9, -11]:
    for ex in [-0.2, -0.5, -1.0, -2.0]:
        ok = 0
        res = {}
        for nm in ("MMP14", "MMP2", "MMP9"):
            r = mapq(acc2seq[acc_of[nm]], og, ex)
            res[nm] = r
            for o in offs:
                if m.AA3.get(r[o], r[o]) == wt[o][nm]:
                    ok += 1
        print(og, ex, ok, "/54")
