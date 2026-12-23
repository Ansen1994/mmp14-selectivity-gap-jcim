#!/usr/bin/env python
# -*- coding: utf-8 -*-
from Bio import Align
from Bio.Align import substitution_matrices
import importlib.util, os

spec = importlib.util.spec_from_file_location("f7d", "scripts/f7d_family_conservation.py")
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

txt = m.fetch_fasta(); acc2seq = m.parse_acc(txt)
ref = acc2seq["P45452"]
q = acc2seq["P50281"]
ms = list(m.MOTIF.finditer(q)); i0 = ms[0].start()
r0, r1 = 152, 277
ref_win = ref[r0-1:r1]
q_win = q[max(0, i0-75): i0+50]

al = Align.PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -11; al.extend_gap_score = -1; al.mode = "global"
a = al.align(ref_win, q_win)[0]
s0, s1 = str(a[0]), str(a[1])
# print portion around ref 225-250
pos = r0
for k,(c0,c1) in enumerate(zip(s0,s1)):
    if c0 != '-':
        if pos >= 235: print(pos, c0, c1)
        pos += 1
    if pos > 262: break
