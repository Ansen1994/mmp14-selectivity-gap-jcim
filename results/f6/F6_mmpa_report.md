# F6 MMPA — matched molecular pairs and selectivity cliffs

Single-bond matched molecular pairs among the 721 curated MMP14 molecules;
shared core must have >= 10 non-dummy heavy atoms. For every pair the
change in selectivity is d_delta = ddelta = delta(i) - delta(j) with
delta = pIC50(MMP14) - pIC50(anti-target), sign-positive = MMP14 preferred.

| quantity | n |
|---|---|
| unique matched pairs (core >= 10 heavy) | 5764 |
| pairs with both members measured on >=1 anti-target | 4771 |
| pairs with |d_delta| >= 1 (10-fold) | 1723 |
| pairs with |d_delta| >= 2 (100-fold) | 319 |
| pairs with |d_pIC50(MMP14)| >= 1 | 1988 |

By target (pairs with |d_delta| >= 1, using the pair's largest-shift target):
- MMP2: 540
- MMP9: 452
- MMP13: 447
- MMP1: 284

## Top 15 selectivity cliffs

| rank | id_i | id_j | target | d_delta | d_pIC50(MMP14) | pIC50_MMP14 i/j |
|---|---|---|---|---|---|---|
| 1 | CHEMBL43152 | CHEMBL508335 | MMP9 | +5.27 | +1.85 | 6.62 / 4.77 |
| 2 | CHEMBL237078 | CHEMBL508335 | MMP2 | +5.17 | +1.27 | 6.04 / 4.77 |
| 3 | CHEMBL178590 | CHEMBL2431032 | MMP9 | +5.13 | +2.64 | 6.78 / 4.14 |
| 4 | CHEMBL178590 | CHEMBL5182668 | MMP9 | +5.11 | +0.53 | 6.78 / 6.25 |
| 5 | CHEMBL4442617 | CHEMBL178590 | MMP9 | -4.91 | +0.32 | 7.10 / 6.78 |
| 6 | CHEMBL510694 | CHEMBL508335 | MMP9 | +4.83 | +2.21 | 6.98 / 4.77 |
| 7 | CHEMBL1801050 | CHEMBL178590 | MMP13 | -4.69 | +0.92 | 7.70 / 6.78 |
| 8 | CHEMBL178590 | CHEMBL1939845 | MMP13 | +4.66 | +1.37 | 6.78 / 5.41 |
| 9 | CHEMBL5198463 | CHEMBL178590 | MMP13 | -4.64 | +0.41 | 7.19 / 6.78 |
| 10 | CHEMBL178590 | CHEMBL181244 | MMP13 | +4.62 | +1.14 | 6.78 / 5.64 |
| 11 | CHEMBL178590 | CHEMBL563679 | MMP13 | +4.62 | +1.23 | 6.78 / 5.55 |
| 12 | CHEMBL3617402 | CHEMBL178590 | MMP13 | -4.57 | +0.60 | 7.39 / 6.78 |
| 13 | CHEMBL3617403 | CHEMBL178590 | MMP13 | -4.55 | +0.31 | 7.09 / 6.78 |
| 14 | CHEMBL3617401 | CHEMBL178590 | MMP13 | -4.42 | +0.24 | 7.02 / 6.78 |
| 15 | CHEMBL237078 | CHEMBL1795859 | MMP2 | +4.39 | +0.27 | 6.04 / 5.77 |

## Selectivity window reaches
pairs at |d_delta|>=1 in which the better member has delta >= 0 on that target: 746

