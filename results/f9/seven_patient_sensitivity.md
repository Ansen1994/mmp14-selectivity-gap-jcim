# F9j — seven-patient sensitivity (sections without a cell-type column excluded)

BC_01_1 and BC_11_1 lack the cell-type column; their CopyKAT calls could not be
restricted to epithelial cells (349 of 4,350 cells, 8.0%). Dropping both leaves
seven patients (STE+ 3, STE- 4; C(7,3)=35). Patient-level MMP14 = mean of per-cell
log-normalized expression; exact permutation over all 35 assignments; 5,000
patient-level bootstrap resamples for the confidence intervals. The nine-patient CI
(0.0376–0.2168) is from this script's NumPy RNG (seed 1); the manuscript quotes the
primary R implementation's CI (0.036–0.213). Point estimate, Cliff's δ and exact p agree
to the reported digits; only the bootstrap Monte Carlo differs.

| set | n | STE+ / STE− | diff | 95% CI | Cliff δ | 95% CI | exact p |
|---|---|---|---|---|---|---|---|
| nine-patient primary | 9 | 4 / 5 | 0.1302 | 0.0376–0.2168 | 0.80 | 0.20–1.00 | 0.0238 |
| seven-patient (minus BC_01, BC_11) | 7 | 3 / 4 | 0.0874 | 0.0007–0.1516 | 0.67 | 0.00–1.00 | 0.0857 |

The nine-patient row reproduces the primary result in `gene_level_selfcheck.csv`
(0.1302, δ 0.80, p 0.0238) by assertion.

Source: `scripts/f9j_seven_patient_sensitivity.py`.
