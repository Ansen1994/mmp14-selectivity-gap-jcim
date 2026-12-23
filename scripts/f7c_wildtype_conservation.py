#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
F7c -- wild-type isoform conservation at the 18 S1' contact positions.

Why this script exists
----------------------
F7b counts residue identity in the four DEPOSITED structures.  One of those
structures, PDB 8H78 (MMP2), is an engineered catalytic-domain construct:
it lacks the fibronectin type II repeats and carries the E404A substitution
at the catalytic glutamate.  In 8H78 local numbering that glutamate is
residue 122 (UniProt P08253 Glu404; wild-type motif 403-407 HEFGH, 8H78
121-125 HAFGH).  Counting the deposited 8H78 alanine as a natural isoform
difference therefore understates wild-type conservation by one position.

This script restores the wild-type residue at that one position, using the
deposited alignment table, and re-classifies the 18 positions.  All other
positions are unchanged and asserted identical to F7b's table.

Input
-----
  results/f7/F7b_pocket_alignment.csv       (deposited-structure residues)
  results/f7/F7b_pocket_conservation.csv    (deposited classification, asserted)
  data/structures/{5H0U,8H78,4WZV,830C}.pdb (local atom/sequence checks)

Output
------
  results/f7/F7b_pocket_conservation_wildtype.csv
  results/f7/F7b_pocket_conservation_wildtype.md   (evidence note)

Run: python scripts/f7c_wildtype_conservation.py
"""
import csv
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F7 = os.path.join(ROOT, "results", "f7")
STRUC = os.path.join(ROOT, "data", "structures")

# Deposited 8H78 residue 122 = ALA where wild-type human MMP2 has Glu404
# (UniProt P08253, catalytic motif 403-407 HEFGH; 8H78 SEQRES 121-125 HAFGH).
# The other three structures carry wild-type Glu at the corresponding +1 site.
WILD_TYPE = {("MMP2", "1"): ("GLU", "8H78 Ala122 -> wild-type Glu404 (E404A construct)")}


def seqres_residues(pdb, chain="A"):
    """Return SEQRES residue names for one chain, 1-based position -> name."""
    toks = []
    for line in open(os.path.join(STRUC, pdb + ".pdb"), errors="ignore"):
        if line.startswith("SEQRES") and line[11] == chain:
            toks += line[19:].split()
    return {i + 1: t for i, t in enumerate(toks)}


def atom_residue(pdb, chain, resseq):
    seen = set()
    for line in open(os.path.join(STRUC, pdb + ".pdb"), errors="ignore"):
        if line.startswith("ATOM") and line[21] == chain:
            try:
                n = int(line[22:26])
            except ValueError:
                continue
            if n == resseq:
                seen.add(line[17:20].strip())
    return seen


def main():
    align = list(csv.DictReader(open(os.path.join(F7, "F7b_pocket_alignment.csv"),
                                     encoding="utf-8-sig")))
    base = list(csv.DictReader(open(os.path.join(F7, "F7b_pocket_conservation.csv"),
                                    encoding="utf-8-sig")))

    # local checks on the deposited coordinates/sequence
    assert atom_residue("8H78", "A", 122) == {"ALA"}, atom_residue("8H78", "A", 122)
    assert seqres_residues("8H78")[122] == "ALA"
    # 8H78 SEQRES 121-125 = HIS ALA PHE GLY HIS (HAFGH); wild-type is HEFGH
    s = seqres_residues("8H78")
    assert [s[i] for i in range(121, 126)] == ["HIS", "ALA", "PHE", "GLY", "HIS"]
    assert atom_residue("5H0U", "A", 240) == {"GLU"}
    assert atom_residue("4WZV", "A", 227) == {"GLU"}
    assert atom_residue("830C", "A", 223) == {"GLU"}

    bypos = {}
    for r in align:
        bypos.setdefault(r["position"], {})[r["target"]] = r["residue"]

    out, changes = [], []
    for b in base:
        pos = b["position"]
        row = dict(b)
        for (tgt, p), (aa, _why) in WILD_TYPE.items():
            if p == pos:
                assert row[tgt] == "ALA", row
                row[tgt] = aa
                changes.append((pos, tgt, "ALA", aa))
        residues = [row[t] for t in ("MMP14", "MMP2", "MMP9", "MMP13")]
        ident = len(set(residues)) == 1
        if ident:
            row["identical"], row["same_class"], row["verdict"] = "True", "True", "identical"
        # non-identical rows keep F7b's conservative/divergent call, asserted
        out.append(row)

    # every position except +1 must be byte-identical to F7b
    changed = {c[0] for c in changes}
    assert changed == {"1"}, changes
    for a, b in zip(out, base):
        if a["position"] == "1":
            continue
        assert a == b, (a, b)

    verdicts = [r["verdict"] for r in out]
    n_id, n_cons, n_div = verdicts.count("identical"), verdicts.count("conservative"), \
        verdicts.count("DIVERGENT")
    assert (n_id, n_cons, n_div) == (14, 4, 0), (n_id, n_cons, n_div)

    cols = ["position", "MMP14", "MMP2", "MMP9", "MMP13",
            "identical", "same_class", "verdict"]
    with open(os.path.join(F7, "F7b_pocket_conservation_wildtype.csv"), "w",
              newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(out)

    md = [
        "# F7c -- wild-type conservation at the 18 S1' contact positions",
        "",
        "The 18 positions come from `results/f7/F7b_pocket_alignment.csv`; the "
        "classification reproduces `F7b_pocket_conservation.csv` except at offset +1.",
        "",
        "## Correction",
        "",
        "- PDB **8H78** (MMP2) is an engineered catalytic-domain construct: it lacks "
        "the fibronectin type II repeats and carries **E404A** at the catalytic "
        "glutamate. In 8H78 local numbering this is residue **Ala122**; wild-type "
        "human MMP2 (UniProt P08253) has **Glu404** (motif 403-407 HEFGH; 8H78 "
        "SEQRES 121-125 HAFGH).",
        "- The other three deposited structures carry the wild-type glutamate at "
        "offset +1: 5H0U Glu240 (MMP14), 4WZV Glu227 (MMP9), 830C Glu223 (MMP13).",
        "- Restoring the wild-type residue at +1 changes the count from "
        "13 identical / 4 conservative / 1 divergent to **14 identical / "
        "4 conservative / 0 divergent**.",
        "",
        "## Checks",
        "",
        "- 8H78 chain A residue 122 is ALA in ATOM and SEQRES records; SEQRES "
        "121-125 = HIS ALA PHE GLY HIS.",
        "- 5H0U/4WZV/830C residues at +1 are GLU.",
        "- All other 17 positions are unchanged from F7b.",
        "- Counts: 14 identical, 4 conservative, 0 divergent.",
        "",
        "Source: `scripts/f7c_wildtype_conservation.py`. The deposited-structure "
        "table `F7b_pocket_conservation.csv` is retained unchanged.",
    ]
    open(os.path.join(F7, "F7b_pocket_conservation_wildtype.md"), "w",
         encoding="utf-8").write("\n".join(md) + "\n")
    print("wrote F7b_pocket_conservation_wildtype.csv / .md")
    print("changes:", changes)
    print("counts: identical=%d conservative=%d divergent=%d" % (n_id, n_cons, n_div))


if __name__ == "__main__":
    main()
