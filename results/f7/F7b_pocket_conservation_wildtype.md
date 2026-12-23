# F7c -- wild-type conservation at the 18 S1' contact positions

The 18 positions come from `results/f7/F7b_pocket_alignment.csv`; the classification reproduces `F7b_pocket_conservation.csv` except at offset +1.

## Correction

- PDB **8H78** (MMP2) is an engineered catalytic-domain construct: it lacks the fibronectin type II repeats and carries **E404A** at the catalytic glutamate. In 8H78 local numbering this is residue **Ala122**; wild-type human MMP2 (UniProt P08253) has **Glu404** (motif 403-407 HEFGH; 8H78 SEQRES 121-125 HAFGH).
- The other three deposited structures carry the wild-type glutamate at offset +1: 5H0U Glu240 (MMP14), 4WZV Glu227 (MMP9), 830C Glu223 (MMP13).
- Restoring the wild-type residue at +1 changes the count from 13 identical / 4 conservative / 1 divergent to **14 identical / 4 conservative / 0 divergent**.

## Checks

- 8H78 chain A residue 122 is ALA in ATOM and SEQRES records; SEQRES 121-125 = HIS ALA PHE GLY HIS.
- 5H0U/4WZV/830C residues at +1 are GLU.
- All other 17 positions are unchanged from F7b.
- Counts: 14 identical, 4 conservative, 0 divergent.

Source: `scripts/f7c_wildtype_conservation.py`. The deposited-structure table `F7b_pocket_conservation.csv` is retained unchanged.
