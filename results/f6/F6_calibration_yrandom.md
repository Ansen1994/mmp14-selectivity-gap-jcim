# F6 add-on: held-out calibration and y-randomisation

Script: `scripts/f6_qsar_calibration.py`. Feature matrix and scaffold split are
rebuilt exactly as in `scripts/f6_qsar.py` and asserted (721 molecules, 195
descriptors, 1,024 Morgan bits, 577 training / 144 held-out; base RF R2 0.286,
PLS R2 0.290). Seed 42; 2000 bootstrap resamples; 100 RF and 200 PLS permutations.

## 1. Calibration of held-out predictions (n = 144)

| model | slope (95% CI) | intercept (95% CI) | mean pred - mean obs (95% CI) | mean obs / pred | SD obs / pred | RMSE |
|---|---|---|---|---|---|---|
| RandomForest | 0.90 (0.64 to 1.15) | +0.72 (-0.84 to 2.41) | -0.13 (-0.30 to 0.03) | 6.24 / 6.11 | 1.20 / 0.73 | 1.011 |
| PLS | 0.80 (0.63 to 0.98) | +1.43 (0.33 to 2.47) | -0.24 (-0.40 to -0.09) | 6.24 / 6.00 | 1.20 / 0.88 | 1.008 |

Slope is the OLS coefficient of measured on predicted pIC50. A slope near 1 with
a small calibration-in-the-large would indicate that the predictions are
calibrated for ranking; a slope below 1 indicates regression to the mean
(predictions compressed relative to measurement).

## 2. Y-randomisation

| model | N | R2 (full shuffle): mean +- SD | 95th pct | max | empirical p | R2 (train shuffle): mean +- SD | max | empirical p |
|---|---|---|---|---|---|---|---|---|
| RandomForest (observed 0.286) | 100 | -0.070 +- 0.047 | -0.004 | 0.059 | 0.010 | -0.150 +- 0.101 | 0.128 | 0.010 |
| PLS (observed 0.290) | 200 | -0.249 +- 0.154 | -0.061 | 0.002 | 0.005 | -0.342 +- 0.225 | 0.112 | 0.005 |

Full shuffle: the response is permuted across all 721 molecules, the model is
retrained on the permuted training labels and scored on the permuted held-out
labels. Train shuffle: only the training labels are permuted and the model is
scored against the real held-out labels. The empirical p is
(1 + number of permuted R2 >= observed) / (1 + N).

Distribution saved to `F6_yrandom_distribution.csv`; all numbers to
`F6_calibration_yrandom.json`.
