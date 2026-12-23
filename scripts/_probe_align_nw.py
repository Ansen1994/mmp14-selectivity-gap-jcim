#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Try the f7b Needleman-Wunsch scoring (match=1, mismatch=-1, gap=-1) on
MMP13 vs the 4 isoforms (UniProt sequences) to see if it reproduces F7b table."""
import csv, importlib.util
spec = importlib.util.spec_from_file_location("f7d", "scripts/f7d_family_conservation.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
txt = m.fetch_fasta(); acc2seq = m.parse_acc(txt)
wt = {int(r["position"]): r for r in csv.DictReader(open("results/f7/F7b_pocket_conservation_wildtype.csv", encoding="utf-8-sig"))}
offs = list(wt)
acc_of = dict(m.MEMBERS)

def nw(a, b, gap=-1, match=1, mismatch=-1):
    n, mm = len(a), len(b)
    # store traceback as bytes: 0 diag, 1 up, 2 left
    score = [[0]*(mm+1) for _ in range(n+1)]
    for i in range(1, n+1): score[i][0] = i*gap
    for j in range(1, mm+1): score[0][j] = j*gap
    for i in range(1, n+1):
        ai = a[i-1]; si = score[i]; sp = score[i-1]
        for j in range(1, mm+1):
            d = sp[j-1] + (match if ai == b[j-1] else mismatch)
            u = sp[j] + gap
            l = si[j-1] + gap
            si[j] = max(d, u, l)
    i, j = n, mm; pairs = []
    while i > 0 and j > 0:
        d = score[i-1][j-1] + (match if a[i-1] == b[j-1] else mismatch)
        if score[i][j] == d:
            pairs.append((i-1, j-1)); i -= 1; j -= 1
        elif score[i][j] == score[i-1][j] + gap:
            i -= 1
        else:
            j -= 1
    pairs.reverse(); return dict(pairs)

ref = acc2seq[acc_of["MMP13"]]
import re
ms = list(re.finditer(r"HE.GH..G..H", ref)); rp = ms[0].start()
print("MMP13 motif start 0-based", rp, "1-based", rp+1)

for nm in ("MMP14", "MMP2", "MMP9"):
    q = acc2seq[acc_of[nm]]
    # windowed: ref 152..277 1-based -> indices 151..277 ; query window around motif
    qms = list(re.finditer(r"HE.GH..G..H", q)); qi = qms[0].start()
    rwin = ref[151:277]; qwin = q[max(0,qi-80):qi+55]
    mp = nw(rwin, qwin)
    ok = 0
    for o in offs:
        ri = 222 + o - 152   # index within rwin
        if ri in mp:
            got = qwin[mp[ri]]
        else:
            got = "-"
        exp = wt[o][nm]
        if m.AA3.get(got, got) == exp: ok += 1
        else: print(nm, o, "got", got, "exp", exp)
    print(nm, "window matches", ok, "/18")
