#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
F7b -- experimental-structure S1' pocket analysis (no docking involved).

Why this script exists
----------------------
The original Fig 4 plan used comparative docking to explain why the MMP14 S1'
pocket cannot discriminate against MMP2/9/13.  A preflight audit showed the
scoring-function ceiling makes that figure weak by construction (r_max ~ 0.50,
SNR for a 10x window 0.68 < 1).  Meanwhile two of the 42 candidates turn out to
have experimental co-crystals:

    CHEMBL440498 == RS1  in 830C  (MMP13, 1.60 A)
    CHEMBL3617407 == E40  in 4WZV  (MMP9,  1.65 A)

So the structural claim can be made from MEASURED structures instead of
predicted scores.  This script does the measurement:

  * parses the co-crystal files,
  * identifies the catalytic zinc and the S1' pocket residues (ligand contacts),
  * maps every pocket residue onto a common numbering via the zinc-binding
    motif, so MMP14 (apo, 5H0U) can be compared with the liganded structures,
  * reports which S1' positions are identical vs divergent across the family.

Nothing here is a prediction.  Every contact listed is an atom within a cutoff
of a deposited ligand in a deposited structure.

Outputs (results/f7/)
---------------------
  F7b_structure_inventory.csv   what each PDB is, resolution, ligand, Zn count
  F7b_pocket_contacts.csv       ligand-contacting residues per structure
  F7b_pocket_alignment.csv      pocket positions aligned across MMP14/2/9/13
  F7b_pocket_report.txt         human-readable summary

Run:  python scripts/f7b_pocket_analysis.py
"""
import os
import sys
import csv
import math
from collections import OrderedDict, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STRUC = os.path.join(ROOT, "data", "structures")
OUT = os.path.join(ROOT, "results", "f7")
os.makedirs(OUT, exist_ok=True)

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "HID": "H", "HIE": "H", "HIP": "H",
}
WATER = {"HOH", "WAT", "DOD"}
IONS = {"ZN", "CA", "NA", "CL", "MG", "MN", "K", "SO4", "PO4", "FE", "CU",
        "NI", "CD", "HG", "BR", "IOD", "FMT", "NO3", "ACT", "EPE"}
# buffer / cryo / crystallisation additives -- never a ligand of interest
JUNK = {"GOL", "EDO", "PEG", "PGO", "DMS", "TRS", "BUD", "AZI", "MPD", "DTT",
        "IMD", "MES", "HEP", "CIT", "TLA", "SIN", "FLC", "ACY", "1PE", "P6G",
        "PG4", "PGE", "PGF", "2HP", "SR", "CD", "NI", "CO", "BME", "EPE"}

# The four MMP catalytic domains we compare, with the PDB chosen for each.
#   MMP13 -> 830C : carries RS1 == CHEMBL440498, our own candidate
#   MMP9  -> 4WZV : carries E40 == CHEMBL3617407, our own candidate
#   MMP14 -> 5H0U : apo catalytic domain, no small-molecule co-crystal exists
#   MMP2  -> 7XJO : liganded, used only as a pocket-shape reference
TARGETS = OrderedDict([
    ("MMP14", dict(pdb="5H0U", res=2.24, note="apo catalytic domain (no small-molecule co-crystal)")),
    ("MMP2",  dict(pdb="8H78", res=2.40, note="peptidic inhibitor L2U (MW 916) in active site")),
    ("MMP9",  dict(pdb="4WZV", res=1.65, note="E40 == CHEMBL3617407")),
    ("MMP13", dict(pdb="830C", res=1.60, note="RS1 == CHEMBL440498")),
])

CONTACT_CUTOFF = 5.0   # A, ligand atom to residue heavy atom
S1P_CUTOFF = 6.0       # A, used to widen the S1' shell for the alignment view


# ---------------------------------------------------------------- PDB parsing
class Residue:
    __slots__ = ("resname", "chain", "resseq", "icode", "atoms")

    def __init__(self, resname, chain, resseq, icode):
        self.resname = resname
        self.chain = chain
        self.resseq = resseq
        self.icode = icode
        self.atoms = []

    @property
    def key(self):
        return (self.chain, self.resseq, self.icode)

    def label(self):
        return f"{self.resname}{self.resseq}{self.icode.strip()}"


def parse_pdb(path):
    """Minimal fixed-column PDB reader. Returns protein residues and HETATM groups."""
    protein = OrderedDict()      # (chain,resseq,icode) -> Residue
    het = defaultdict(list)      # (resname, chain, resseq) -> list of (name,x,y,z,el)
    zn = []
    for line in open(path, "r", errors="ignore"):
        rec = line[:6]
        if rec not in ("ATOM  ", "HETATM"):
            continue
        alt = line[16]
        if alt not in (" ", "A"):
            continue
        name = line[12:16].strip()
        resn = line[17:20].strip()
        chain = line[21]
        try:
            resseq = int(line[22:26])
        except ValueError:
            continue
        icode = line[26]
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        el = line[76:78].strip().upper() or name[0]
        if rec == "ATOM  " or resn in AA3:
            if resn not in AA3:
                continue
            k = (chain, resseq, icode)
            if k not in protein:
                protein[k] = Residue(resn, chain, resseq, icode)
            if el != "H":
                protein[k].atoms.append((name, x, y, z, el))
        else:
            if el == "ZN":
                zn.append((chain, resseq, x, y, z))
            het[(resn, chain, resseq)].append((name, x, y, z, el))
    return protein, het, zn


def seq_of(protein, chain=None):
    out = []
    for k, r in protein.items():
        if chain and r.chain != chain:
            continue
        out.append((r.resseq, AA3.get(r.resname, "X"), r))
    return out


def contacts(protein, lig_atoms, cutoff):
    """Residues with any heavy atom within `cutoff` of any ligand heavy atom."""
    c2 = cutoff * cutoff
    hits = {}
    for k, r in protein.items():
        best = 1e9
        for (_, ax, ay, az, _) in r.atoms:
            for (_, lx, ly, lz, lel) in lig_atoms:
                if lel == "H":
                    continue
                d2 = (ax - lx) ** 2 + (ay - ly) ** 2 + (az - lz) ** 2
                if d2 < best:
                    best = d2
                    if best <= c2:
                        break
            if best <= c2:
                break
        if best <= c2:
            hits[k] = (r, math.sqrt(best))
    return hits


def pick_ligand(het, zn_atoms):
    """Largest non-water, non-ion, non-junk HETATM group = the inhibitor."""
    best = None
    for (resn, chain, resseq), atoms in het.items():
        if resn in WATER or resn in IONS or resn in JUNK:
            continue
        heavy = [a for a in atoms if a[4] != "H"]
        if len(heavy) < 8:          # a real inhibitor has more than a handful of atoms
            continue
        if best is None or len(heavy) > len(best[1]):
            best = ((resn, chain, resseq), heavy)
    return best


def zinc_site(protein, zn_atoms, radius=3.2):
    """Residues coordinating the catalytic zinc."""
    out = []
    for (_, _, zx, zy, zz) in zn_atoms:
        for k, r in protein.items():
            for (an, ax, ay, az, el) in r.atoms:
                if el in ("N", "O", "S"):
                    d = math.sqrt((ax - zx) ** 2 + (ay - zy) ** 2 + (az - zz) ** 2)
                    if d <= radius:
                        out.append((r, an, round(d, 2)))
    return out


# ------------------------------------------------------- sequence alignment
def needleman_wunsch(a, b, gap=-1, match=1, mismatch=-1):
    """Global alignment of two sequences; returns aligned index pairs."""
    n, m = len(a), len(b)
    if n == 0 or m == 0:
        return []
    # simple DP with traceback table
    score = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        score[i][0] = score[i - 1][0] + gap
    for j in range(1, m + 1):
        score[0][j] = score[0][j - 1] + gap
    for i in range(1, n + 1):
        ai = a[i - 1]
        for j in range(1, m + 1):
            d = score[i - 1][j - 1] + (match if ai == b[j - 1] else mismatch)
            u = score[i - 1][j] + gap
            l = score[i][j - 1] + gap
            score[i][j] = max(d, u, l)
    i, j = n, m
    pairs = []
    while i > 0 and j > 0:
        d = score[i - 1][j - 1] + (match if a[i - 1] == b[j - 1] else mismatch)
        if score[i][j] == d:
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif score[i][j] == score[i - 1][j] + gap:
            i -= 1
        else:
            j -= 1
    pairs.reverse()
    return pairs


def find_motif(seq, motif="HEXGHXXGXXH"):
    """Locate the zinc-binding motif.

    X is a wildcard in the motif and must NOT be scored -- only the five fixed
    positions (H, E, H, G, H) carry information.  Scoring X as a literal was a
    bug that made every structure look like a 5/11 match.
    """
    fixed = [(i, ch) for i, ch in enumerate(motif) if ch != "X"]
    best, bestpos = -1, -1
    for i in range(len(seq) - len(motif) + 1):
        s = sum(1 for k, ch in fixed if seq[i + k] == ch)
        if s > best:
            best, bestpos = s, i
    return bestpos, best, len(fixed)


# ---------------------------------------------------------------------- main
def main():
    inv, allcontacts = [], {}
    seqs = {}

    for tgt, cfg in TARGETS.items():
        pid = cfg["pdb"]
        path = os.path.join(STRUC, f"{pid}.pdb")
        if not os.path.exists(path):
            print(f"MISSING {path}", file=sys.stderr)
            continue
        protein, het, zn = parse_pdb(path)
        lig = pick_ligand(het, zn)

        # the chain holding the zinc site is the catalytic domain
        zsite = zinc_site(protein, zn)
        cat_chain = None
        if zsite:
            cnt = defaultdict(int)
            for (r, an, d) in zsite:
                cnt[r.chain] += 1
            cat_chain = max(cnt, key=cnt.get)

        s = seq_of(protein, cat_chain)
        seq = "".join(x[1] for x in s)
        seqs[tgt] = (s, seq)
        pos, sc, scmax = find_motif(seq)

        inv.append(dict(
            target=tgt, pdb=pid, resolution=cfg.get("res"),
            chain=cat_chain, n_res=len(seq),
            res_range=f"{s[0][0]}-{s[-1][0]}" if s else "",
            motif_pos=pos, motif_score=f"{sc}/{scmax}",
            n_zinc=len(zn),
            zn_residues=";".join(sorted({f"{r.resname}{r.resseq}" for (r, a, d) in zsite})),
            ligand=lig[0][0] if lig else "none",
            ligand_chain=lig[0][1] if lig else "",
            ligand_heavy=len(lig[1]) if lig else 0,
            note=cfg["note"],
        ))

        if lig:
            same_chain = {k: r for k, r in protein.items() if r.chain == lig[0][1]}
            hits = contacts(same_chain, lig[1], CONTACT_CUTOFF)
            allcontacts[tgt] = hits
            print(f"{tgt} {pid}: ligand {lig[0][0]} ({len(lig[1])} heavy atoms), "
                  f"{len(hits)} residues within {CONTACT_CUTOFF} A")

    with open(os.path.join(OUT, "F7b_structure_inventory.csv"), "w",
              newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(inv[0].keys()))
        w.writeheader()
        w.writerows(inv)

    # contact table
    rows = []
    for tgt, hits in allcontacts.items():
        for k, (r, d) in sorted(hits.items(), key=lambda x: x[1][1]):
            rows.append(dict(target=tgt, chain=r.chain, resseq=r.resseq,
                             resname=r.resname, aa=AA3.get(r.resname, "X"),
                             min_dist=round(d, 2)))
    with open(os.path.join(OUT, "F7b_pocket_contacts.csv"), "w",
              newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=["target", "chain", "resseq", "resname", "aa", "min_dist"])
        w.writeheader()
        w.writerows(rows)

    # ---- align every target onto MMP13 (830C) via the zinc motif
    ref = "MMP13"
    ref_seq = seqs[ref][1]
    ref_pos, _, _ = find_motif(ref_seq)
    ref_res = seqs[ref][0]
    ref_hits = allcontacts.get(ref, {})

    # pocket positions in the reference, expressed as offsets from motif start
    ref_offsets = {}
    for k, (r, d) in ref_hits.items():
        idx = next((i for i, (rs, aa, rr) in enumerate(ref_res) if rr.key == k), None)
        if idx is not None:
            ref_offsets[idx - ref_pos] = (r, d)

    align_rows = []
    for tgt in TARGETS:
        if tgt not in seqs:
            continue
        s, sq = seqs[tgt]
        pos, _, _ = find_motif(sq)
        pairs = needleman_wunsch(ref_seq, sq)
        m = dict(pairs)
        # map ref index -> target index
        for off in sorted(ref_offsets):
            ridx = ref_pos + off
            tidx = m.get(ridx)
            if tidx is None:
                align_rows.append(dict(position=f"{off:+d}", mmp13=ref_res[ridx][2].label(),
                                       target=tgt, residue="gap"))
                continue
            rr = s[tidx][2]
            align_rows.append(dict(position=f"{off:+d}", mmp13=ref_res[ridx][2].label(),
                                   target=tgt, residue=rr.label()))

    with open(os.path.join(OUT, "F7b_pocket_alignment.csv"), "w",
              newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=["position", "mmp13", "target", "residue"])
        w.writeheader()
        w.writerows(align_rows)

    # ---- report
    L = []
    L.append("F7b -- S1' POCKET ANALYSIS FROM EXPERIMENTAL STRUCTURES")
    L.append("=" * 74)
    L.append("No docking, no scoring function, no homology model.")
    L.append("")
    for r in inv:
        L.append(f"{r['target']:6s} {r['pdb']}  chain {r['chain']}  "
                 f"{r['n_res']} res ({r['res_range']})  "
                 f"ligand={r['ligand']} ({r['ligand_heavy']} heavy)")
        L.append(f"       Zn={r['n_zinc']}  zinc-site={r['zn_residues']}  "
                 f"motif@{r['motif_pos']} score={r['motif_score']}")
        L.append(f"       {r['note']}")
    L.append("")
    L.append(f"Pocket residues within {CONTACT_CUTOFF} A of the deposited ligand:")
    for tgt, hits in allcontacts.items():
        L.append(f"  {tgt}: {len(hits)} residues")
        L.append("    " + " ".join(f"{r.resname}{r.resseq}"
                                   for k, (r, d) in sorted(hits.items(), key=lambda x: x[1][1])))
    L.append("")
    L.append("Pocket-position alignment (MMP13 numbering as reference):")
    bypos = defaultdict(dict)
    for r in align_rows:
        bypos[r["position"]][r["target"]] = r["residue"]
    order = ["MMP14", "MMP2", "MMP9", "MMP13"]
    L.append(f"  {'pos':>5s} " + " ".join(f"{t:>10s}" for t in order))
    for pos in sorted(bypos, key=lambda x: int(x)):
        cells = [bypos[pos].get(t, "-") for t in order]
        L.append(f"  {pos:>5s} " + " ".join(f"{c:>10s}" for c in cells))
    L.append("")
    txt = "\n".join(L)
    with open(os.path.join(OUT, "F7b_pocket_report.txt"), "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
