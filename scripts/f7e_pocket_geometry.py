#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
F7e -- transparent grid-based S1' pocket volume and bottleneck radius for the
four deposited structures (reviewer B4 / GLM P3).

Method (all steps scripted, no docking or homology model):
  * heavy protein atoms of the catalytic chain (plus catalytic Zn) are obstacles
    with element van-der-Waals radii (C 1.70, N 1.55, O 1.52, S 1.80, Zn 1.39 A);
  * a 0.5 A grid over a box around the whole structure is scored by clearance
    = distance to the nearest obstacle atom minus its vdW radius;
  * the S1' "pocket seed" is the highest-clearance grid point within 4 A of the
    centroid of the 18 S1' contact residues (F7b alignment table);
  * probe-accessible cells are clearance >= r; with a 1.4 A probe the S1' pocket
    volume is the number of cells in the seed's connected component that lie
    within 4 A of any contact-residue atom;
  * the bottleneck radius is the largest r for which the seed component still
    reaches the boundary of the search box (open to bulk solvent).

Outputs: results/f7/F7e_pocket_geometry.csv / .md
Usage  : python scripts/f7e_pocket_geometry.py
"""
import csv
import os

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STRUC = os.path.join(ROOT, "data", "structures")
F7 = os.path.join(ROOT, "results", "f7")
TARGETS = [("MMP14", "5H0U"), ("MMP2", "8H78"), ("MMP9", "4WZV"), ("MMP13", "830C")]
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47,
       "CL": 1.75, "BR": 1.85, "I": 1.98, "ZN": 1.39, "MG": 1.30, "CA": 1.30,
       "NA": 1.30, "K": 1.52, "FE": 1.30}
STEP = 0.5
PROBE = 1.4
SHELL = 4.0


def parse_atoms(path, chain="A"):
    """Return protein heavy atoms (ATOM) + Zn (HETATM ZN) as (coords, radii)."""
    xyz, rad = [], []
    for line in open(path, errors="ignore"):
        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM"):
            continue
        if line[21] != chain:
            continue
        name = line[12:16].strip()
        resn = line[17:20].strip()
        elem = (line[76:78].strip() or name[0]).upper()
        if elem == "H":
            continue
        if rec == "HETATM" and elem != "ZN":
            continue
        try:
            x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
        except ValueError:
            continue
        xyz.append((x, y, z))
        rad.append(VDW.get(elem, 1.70))
    return np.array(xyz), np.array(rad)


def contact_residues():
    """target -> set of residue numbers from the F7b alignment table."""
    out = {}
    rows = list(csv.DictReader(open(os.path.join(F7, "F7b_pocket_alignment.csv"),
                                    encoding="utf-8-sig")))
    for tgt, pdb in TARGETS:
        nums = set()
        for r in rows:
            if r["target"] != tgt:
                continue
            import re
            m = re.search(r"(\d+)$", r["residue"])
            if m:
                nums.add(int(m.group(1)))
        out[tgt] = sorted(nums)
    return out


def main():
    cr = contact_residues()
    rows = []
    for tgt, pdb in TARGETS:
        path = os.path.join(STRUC, pdb + ".pdb")
        coords, rads = parse_atoms(path)
        tree = cKDTree(coords)

        # select contact-residue atoms (by resseq parsed from the PDB lines)
        cres = set(cr[tgt])
        contact_idx = []
        k = -1
        for line in open(path, errors="ignore"):
            if line[:6].strip() not in ("ATOM", "HETATM") or line[21] != "A":
                continue
            name = line[12:16].strip()
            elem = (line[76:78].strip() or name[0]).upper()
            if elem == "H":
                continue
            if line[:6].strip() == "HETATM" and elem != "ZN":
                continue
            k += 1
            if int(line[22:26]) in cres and line[:6].strip() == "ATOM":
                contact_idx.append(k)
        contact_idx = np.array(contact_idx)
        cen = coords[contact_idx].mean(axis=0)

        lo = coords.min(axis=0) - 8.0
        hi = coords.max(axis=0) + 8.0
        axes = [np.arange(lo[i], hi[i] + STEP, STEP) for i in range(3)]
        X, Y, Z = np.meshgrid(*axes, indexing="ij")
        pts = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

        d, idx = tree.query(pts, k=1)
        clearance = d - rads[idx]
        grid_shape = X.shape
        clearance = clearance.reshape(grid_shape)

        # seed = highest clearance within 4 A of contact-residue centroid
        dcen = np.linalg.norm(pts - cen, axis=1).reshape(grid_shape)
        near = np.where(dcen <= 4.0)
        j = np.argmax(clearance[near])
        seed = (near[0][j], near[1][j], near[2][j])
        seed_clear = clearance[seed]

        # contact-atom distance for the S1' shell
        ct = cKDTree(coords[contact_idx])
        dc, _ = ct.query(pts, k=1)
        dc = dc.reshape(grid_shape)

        # volume at 1.4 A probe: seed component cells within SHELL of contact atoms
        free = clearance >= PROBE
        lab, nlab = ndimage.label(free)
        sl = lab[seed]
        if sl == 0:
            vol = 0.0
        else:
            mask = (lab == sl) & (dc <= SHELL)
            vol = float(mask.sum()) * STEP ** 3

        # bottleneck radius: largest r where seed component touches box boundary
        bottle = None
        for r in np.arange(0.4, 3.01, 0.1):
            f = clearance >= r
            lab, _ = ndimage.label(f)
            l = lab[seed]
            if l == 0:
                continue
            face = np.concatenate([lab[0, :, :].ravel(), lab[-1, :, :].ravel(),
                                   lab[:, 0, :].ravel(), lab[:, -1, :].ravel(),
                                   lab[:, :, 0].ravel(), lab[:, :, -1].ravel()])
            if np.any(face == l):
                bottle = round(float(r), 2)

        rows.append(dict(target=tgt, pdb=pdb, n_contact_residues=len(cres),
                         seed_clearance_A=round(float(seed_clear), 2),
                         pocket_volume_A3=round(vol, 1),
                         bottleneck_radius_A=bottle,
                         probe_A=PROBE, grid_A=STEP, shell_A=SHELL))
        print(rows[-1])

    with open(os.path.join(F7, "F7e_pocket_geometry.csv"), "w", newline="",
              encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

    L = ["# F7e -- S1' pocket volume and bottleneck radius (voxel grid)",
         "",
         "Protein-only obstacles (element vdW radii); 0.5 A grid; 1.4 A probe; S1'",
         "volume = probe-accessible cells in the seed component within 4 A of the 18",
         "contact-residue atoms; bottleneck = largest probe radius at which the seed",
         "component still reaches the grid boundary (open to bulk).",
         "",
         "| isoform | PDB | contact residues | seed clearance (A) | S1' volume (A^3) | bottleneck radius (A) |",
         "|---|---|---|---|---|---|"]
    for r in rows:
        L.append("| %s | %s | %d | %.2f | %.1f | %s |" % (
            r["target"], r["pdb"], r["n_contact_residues"], r["seed_clearance_A"],
            r["pocket_volume_A3"], r["bottleneck_radius_A"]))
    L += ["", "Source: scripts/f7e_pocket_geometry.py; contact positions from",
          "`results/f7/F7b_pocket_alignment.csv`."]
    open(os.path.join(F7, "F7e_pocket_geometry.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
