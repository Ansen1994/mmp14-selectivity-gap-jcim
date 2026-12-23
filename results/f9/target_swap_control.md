# F9m — internal target-swap control for the 10x selectivity audit

Same 721-molecule matrix (`family_audit_matrix.csv`), same exact-IC50 criterion, each
isoform in turn as the target; the other three are anti-targets. Denominator =
molecules with the target measured and at least one anti-target measured. Clear =
pIC50(target) - pIC50(anti) >= 1.0 for ALL measured anti-targets. 95% CI =
Clopper-Pearson exact. Right-most columns give absolute potency of the clearing
molecules (median; min-max; number >=7 and >=8).

| Target | n | clear | % | 95% CI | n (>=2 anti) | clear | % | 95% CI | median pIC50 | range | >=7 | >=8 |
|---|---:|---:|---:|---|---:|---:|---:|---|---:|---|---:|---:|
| MMP14 | 567 | 4 | 0.7% | 0.2–1.8% | 405 | 1 | 0.2% | 0.0–1.4% | 6.48 | 6.00–6.78 | 0 | 0 |
| MMP2 | 481 | 59 | 12.3% | 9.5–15.5% | 397 | 40 | 10.1% | 7.3–13.5% | 7.39 | 5.42–10.26 | 40 | 16 |
| MMP9 | 315 | 5 | 1.6% | 0.5–3.7% | 308 | 1 | 0.3% | 0.0–1.8% | 9.70 | 7.75–10.00 | 5 | 4 |
| MMP13 | 338 | 73 | 21.6% | 17.3–26.4% | 267 | 24 | 9.0% | 5.8–13.1% | 8.48 | 5.62–11.49 | 67 | 57 |

Caveats: all 721 molecules are from the MMP14 ChEMBL activity set (same-set control, not
a random sample of each target's chemistry); denominators differ across targets because
measurements differ; missingness is not random and spans assays/labs; min-over-measured
permits a single measured anti-target. Absolute potency must be read with the counts.

Source: scripts/f9m_target_swap.py.
