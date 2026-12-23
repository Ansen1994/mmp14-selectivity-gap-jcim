# F6 — baselines, scaffold GroupKFold and assay-type sensitivity

## Held-out scaffold split (577 train / 144 test), R²/RMSE/MAE

| model | R² | RMSE | MAE | n |
|---|---|---|---|---|
| RF (desc+FP, 500 trees) | 0.286 | 1.011 | 0.763 | 144 |
| PLS (8 comp, descriptors) | 0.286 | 1.011 | 0.836 | 144 |
| mean predictor | -0.089 | 1.249 | 1.018 | 144 |
| Ridge (descriptors) | 0.305 | 0.998 | 0.826 | 144 |
| 1-NN (Morgan Tanimoto) | 0.015 | 1.188 | 0.876 | 144 |

## Scaffold GroupKFold (5 folds), mean ± SD across folds

| model | R² mean ± SD | RMSE mean ± SD | MAE mean |
|---|---|---|---|
| RF | 0.473 ± 0.112 | 0.899 ± 0.089 | 0.683 |
| PLS | 0.357 ± 0.067 | 0.997 ± 0.046 | 0.779 |
| Ridge | 0.411 ± 0.073 | 0.953 ± 0.038 | 0.746 |
| mean | -0.004 ± 0.004 | 1.248 ± 0.054 | 1.011 |
| 1NN | 0.208 ± 0.180 | 1.099 ± 0.094 | 0.793 |

PLS and Ridge use standardised descriptors clipped at ±10 SD (one macrocyclic
molecule has Ipc ≈ 10^21, 6,300 SD from the training mean; unclipped, the
GroupKFold fold containing it gives PLS R² −483 and Ridge R² −87). RF does not
need clipping.

## Assay-type sensitivity

- biochemical-only subset: **656 molecules** (exact nM, assay_type B); same greedy scaffold split;
  RF R² 0.330 (RMSE 1.013), PLS R² 0.326 (RMSE 1.016) on n=131 held-out.
- full 721 molecules + fraction-biochemical covariate: RF R² 0.290 (RMSE 1.008), PLS R² 0.285 (RMSE 1.012).
- reference (full, no covariate): RF R² 0.286, PLS R² 0.286.

