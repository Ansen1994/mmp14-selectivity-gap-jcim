#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Try a proper MSA (pyfamsa) on motif-centred windows, then check whether it
reproduces the F7b 4-isoform table at the 18 positions."""
import csv, importlib.util, re
spec = importlib.util.spec_from_file_location("f7d", "scripts/f7d_family_conservation.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
txt = m.fetch_fasta(); acc2seq = m.parse_acc(txt)

from pyfamsa import Aligner, Sequence
wt = {int(r["position"]): r for r in csv.DictReader(open("results/f7/F7b_pocket_conservation_wildtype.csv", encoding="utf-8-sig"))}
offs = list(wt)

seqs = []
for name, acc in m.MEMBERS:
    s = acc2seq[acc]
    ms = list(re.finditer(r"HE.GH..G..H", s))
    i = ms[0].start()
    w = s[max(0, i-75): min(len(s), i+55)]
    seqs.append((name, w, max(0, i-75)))

al = Aligner()
aln = al.align([Sequence(n.encode(), w.encode()) for n, w, _ in seqs])
print("msa length", len(aln[0].sequence))
names = [n for n, _, _ in seqs]
# build seq aligned strings, and map original index -> column for each seq
aln_str = {n: s.sequence.decode() for n, s in zip(names, aln)}
# for MMP13: find column corresponding to residue 222+off
mm13 = [a for a in aln if a.id == b"MMP13"][0].sequence.decode()
# map unaligned index (in window) -> column: walk
def mapping(seq_al, start):
    colmap = {}; orig = start
    for col, ch in enumerate(seq_al):
        if ch != "-":
            colmap[orig] = col; orig += 1
    return colmap
m13map = mapping(mm13, [st for n, w, st in seqs if n == "MMP13"][0])
# MMP13 window start: motif start - 75 => compute
s13 = acc2seq[dict(m.MEMBERS)["MMP13"]]
mot13 = list(re.finditer(r"HE.GH..G..H", s13))[0].start()
start13 = max(0, mot13 - 75)
cols = {}
for o in offs:
    idx = 222 + o - 1  # 0-based in sequence
    cols[o] = m13map[idx]
ok = 0
for nm in ("MMP14", "MMP2", "MMP9"):
    a = [x.sequence.decode() for x in aln if x.id == nm.encode()][0]
    for o in offs:
        ch = a[cols[o]]
        exp = wt[o][nm]
        got = m.AA3.get(ch, ch)
        if got == exp: ok += 1
        else: print(nm, o, "got", ch, "exp", exp)
print("match", ok, "/54")
