# F7e -- S1' pocket volume and bottleneck radius (voxel grid)

Protein-only obstacles (element vdW radii); 0.5 A grid; 1.4 A probe; S1'
volume = probe-accessible cells in the seed component within 4 A of the 18
contact-residue atoms; bottleneck = largest probe radius at which the seed
component still reaches the grid boundary (open to bulk).

| isoform | PDB | contact residues | seed clearance (A) | S1' volume (A^3) | bottleneck radius (A) |
|---|---|---|---|---|---|
| MMP14 | 5H0U | 18 | 2.80 | 806.0 | 2.2 |
| MMP2 | 8H78 | 18 | 2.97 | 712.1 | 2.8 |
| MMP9 | 4WZV | 18 | 2.97 | 823.6 | 2.7 |
| MMP13 | 830C | 18 | 2.77 | 811.9 | 2.5 |

Source: scripts/f7e_pocket_geometry.py; contact positions from
`results/f7/F7b_pocket_alignment.csv`.
