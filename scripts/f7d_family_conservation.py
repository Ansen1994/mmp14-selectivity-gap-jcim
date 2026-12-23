#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
F7d -- extend the S1' 18-position comparison from 4 isoforms to 14 human MMPs.

The 18 positions are the 830C (MMP13) S1' contact residues; their "offset" is
the MMP13 residue number minus 222 (the catalytic His).  For each UniProt
sequence the catalytic zinc motif HExGHxxGxxH is located and a 125-aa window
around MMP13 152-276 is aligned to the query window with BLOSUM62 + affine
gaps.  Reference positions are then transferred through the alignment.
The four original isoforms (MMP14/2/9/13) are asserted to reproduce
F7b_pocket_conservation_wildtype exactly.

Sequences are cached in results/f7/F7d_mmp_family_sequences.fasta.
Outputs: results/f7/F7d_family_conservation.csv / .md
Usage  : python scripts/f7d_family_conservation.py
"""
import csv
import os
import re
import urllib.request
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F7 = os.path.join(ROOT, "results", "f7")
CACHE = os.path.join(F7, "F7d_mmp_family_sequences.fasta")

MEMBERS = [
    ("MMP1", "P03956"), ("MMP2", "P08253"), ("MMP3", "P08254"),
    ("MMP7", "P09237"), ("MMP8", "P22894"), ("MMP9", "P14780"),
    ("MMP10", "P09238"), ("MMP12", "P39900"), ("MMP13", "P45452"),
    ("MMP14", "P50281"), ("MMP15", "P51511"), ("MMP16", "P51512"),
    ("MMP17", "Q9ULZ9"), ("MMP19", "Q99542"),
]
MOTIF = re.compile(r"HE.GH..G..H")
AA3 = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
       "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
       "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
       "Y": "TYR", "V": "VAL"}


def fetch_fasta():
    if os.path.exists(CACHE):
        txt = open(CACHE, encoding="utf-8").read()
        if txt.count(">") >= len(MEMBERS):
            return txt
    parts = []
    for name, acc in MEMBERS:
        url = "https://rest.uniprot.org/uniprotkb/%s.fasta" % acc
        with urllib.request.urlopen(url, timeout=60) as r:
            parts.append(r.read().decode("utf-8"))
    txt = "".join(parts)
    open(CACHE, "w", encoding="utf-8").write(txt)
    return txt


def parse_acc(txt):
    acc2seq, hdr, buf = {}, None, []
    for ln in txt.splitlines():
        if ln.startswith(">"):
            if hdr:
                acc2seq[hdr] = "".join(buf)
            hdr = ln.split("|")[1] if "|" in ln else ln[1:].split()[0]
            buf = []
        else:
            buf.append(ln.strip())
    if hdr:
        acc2seq[hdr] = "".join(buf)
    return acc2seq


def map_offset_positions(ref_seq, q_seq, offsets, ref_base=222):
    """Map MMP13 offset positions onto q_seq by aligning a window around the motif."""
    from Bio import Align
    from Bio.Align import substitution_matrices

    aligner = Align.PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    aligner.mode = "global"

    r0, r1 = ref_base - 70, ref_base + 55        # 1-based inclusive window
    ref_win = ref_seq[r0 - 1: r1]
    ms = list(MOTIF.finditer(q_seq))
    assert ms, "motif not found"
    i0 = ms[0].start()
    q0 = max(0, i0 - 75)
    q1 = min(len(q_seq), i0 + 50)
    q_win = q_seq[q0:q1]

    aln = aligner.align(ref_win, q_win)[0]
    a0, a1 = str(aln[0]), str(aln[1])
    assert len(a0) == len(a1)
    pos_ref, pos_q = r0, q0 + 1
    mapping = {}
    for c0, c1 in zip(a0, a1):
        if c0 != "-":
            rp = pos_ref
            pos_ref += 1
        else:
            rp = None
        if c1 != "-":
            qp = pos_q
            pos_q += 1
        else:
            qp = None
        if rp is not None:
            mapping[rp] = qp                     # qp None means gap in query
    out = {}
    for off in offsets:
        rp = ref_base + off
        qp = mapping.get(rp)
        out[off] = q_seq[qp - 1] if qp is not None else "-"
    return out


def main():
    txt = fetch_fasta()
    acc2seq = parse_acc(txt)

    wt_rows = list(csv.DictReader(open(
        os.path.join(F7, "F7b_pocket_conservation_wildtype.csv"), encoding="utf-8-sig")))
    offsets = [int(r["position"]) for r in wt_rows]
    wt = {int(r["position"]): r for r in wt_rows}

    acc_of = dict(MEMBERS)
    ref_seq = acc2seq[acc_of["MMP13"]]
    # MMP13 reference sequence positions equal offset + 222 (checked against the table)
    assert all(AA3.get(ref_seq[222 + o - 1], "?") == wt[o]["MMP13"] for o in offsets)

    res = {"MMP13": {o: ref_seq[222 + o - 1] for o in offsets}}
    for name, acc in MEMBERS:
        if name == "MMP13":
            continue
        res[name] = map_offset_positions(ref_seq, acc2seq[acc], offsets)

    # assert the four original isoforms reproduce the wild-type table
    for nm in ("MMP14", "MMP2", "MMP9", "MMP13"):
        for o in offsets:
            got = AA3.get(res[nm][o], res[nm][o])
            assert got == wt[o][nm], (nm, o, got, wt[o][nm])

    names = [n for n, _ in MEMBERS]
    out = []
    for o in offsets:
        letters = [res[n][o] for n in names]
        cnt = Counter(letters)
        cons, ncons = cnt.most_common(1)[0]
        out.append(dict(position=o, **{n: res[n][o] for n in names},
                        n_members=len(names),
                        n_identical_to_MMP14=sum(1 for x in letters if x == res["MMP14"][o]),
                        consensus=cons, n_consensus=ncons,
                        all_identical=(len(cnt) == 1)))

    cols = ["position"] + names + ["n_members", "n_identical_to_MMP14",
                                   "consensus", "n_consensus", "all_identical"]
    with open(os.path.join(F7, "F7d_family_conservation.csv"), "w",
              newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(out)

    n_all = sum(1 for r in out if r["all_identical"])
    n_one = sum(1 for r in out if r["n_consensus"] >= len(names) - 1)
    # four-isoform identity counts
    n4_ident = sum(1 for o in offsets
                   if len({res[n][o] for n in ("MMP14", "MMP2", "MMP9", "MMP13")}) == 1)
    md = [
        "# F7d — S1′ 18-position comparison extended to %d human MMPs" % len(names),
        "",
        "Offsets are relative to the catalytic zinc motif (offset 0 = MMP13 His222);",
        "sequences are aligned to the MMP13 window 152–276, and the four original",
        "isoforms reproduce the wild-type table exactly (asserted).",
        "",
        "- members: %s" % ", ".join(names),
        "- identical in all %d members: **%d of 18** (the 4-isoform count is %d)"
        % (len(names), n_all, n4_ident),
        "- consensus residue in >= %d/%d members: %d positions"
        % (len(names) - 1, len(names), n_one),
        "",
        "| offset | " + " | ".join(names) + " | same as MMP14 | consensus |",
        "|---|" + "---|" * len(names) + "---|---|",
    ]
    for r in out:
        md.append("| %d | " % r["position"] + " | ".join(r[n] for n in names) +
                  " | %d | %s (%d) |" % (r["n_identical_to_MMP14"], r["consensus"],
                                          r["n_consensus"]))
    md += ["", "Sequence source: UniProt REST; cache `results/f7/F7d_mmp_family_sequences.fasta`;",
           "script `scripts/f7d_family_conservation.py`."]
    open(os.path.join(F7, "F7d_family_conservation.md"), "w",
         encoding="utf-8").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
