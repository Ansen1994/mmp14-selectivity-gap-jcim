#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
F9m -- internal target-swap control for the selectivity audit (2026-12-22).

Question: is the near-absence of 10-fold selectivity windows specific to MMP14,
or an artefact of the audit criterion? Apply the identical criterion with each
of the four measured isoforms (MMP14, MMP2, MMP9, MMP13) as the target and the
other three as anti-targets, in the same 721-molecule ChEMBL set.

Primary definition (same as F9/f6): for target T, include every molecule with
pIC50(T) and at least one other isoform measured; a molecule clears if
pIC50(T) - pIC50(anti) >= 1.0 for ALL measured anti-targets.
Sensitivity definition: same, restricted to molecules with >=2 anti-targets measured.
Clopper-Pearson exact 95% CIs.

Outputs: results/f9/target_swap_control.csv
         results/f9/target_swap_control.md
         results/f9/target_swap_clearers.csv
"""
import os

import numpy as np
import pandas as pd
from scipy.stats import beta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "results", "f9", "family_audit_matrix.csv")
OUT = os.path.join(ROOT, "results", "f9")
TARGETS = ["MMP14", "MMP2", "MMP9", "MMP13"]


def cp_ci(k, n, alpha=0.05):
    """Clopper-Pearson exact interval."""
    if n == 0:
        return (np.nan, np.nan)
    lo = 0.0 if k == 0 else beta.ppf(alpha / 2, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(1 - alpha / 2, k + 1, n - k)
    return float(lo), float(hi)


d = pd.read_csv(SRC)
assert len(d) == 721, len(d)
assert all(("pIC50_" + t) in d.columns for t in TARGETS)

rows, clearers = [], []
for t in TARGETS:
    anti = [a for a in TARGETS if a != t]
    tv = d["pIC50_" + t]
    av = d[["pIC50_" + a for a in anti]].to_numpy(float)
    any_meas = ~np.isnan(tv.to_numpy(float)) & (np.sum(~np.isnan(av), axis=1) >= 1)
    ge2_meas = ~np.isnan(tv.to_numpy(float)) & (np.sum(~np.isnan(av), axis=1) >= 2)

    def calc(mask):
        vals = tv.to_numpy(float)[mask]
        aa = av[mask]
        # max measured anti-target pIC50 -> worst anti-target (largest); delta to it
        mx = np.nanmax(aa, axis=1)
        delta = vals - mx
        clear = delta >= 1.0
        n, k = int(mask.sum()), int(clear.sum())
        lo, hi = cp_ci(k, n)
        return n, k, lo, hi, vals[clear], delta[clear]

    n1, k1, lo1, hi1, p1, delta1 = calc(any_meas)
    n2, k2, lo2, hi2, p2, delta2 = calc(ge2_meas)

    rows.append(dict(
        target=t, n_any=n1, n_clear=k1,
        pct_clear=100.0 * k1 / n1, ci_low=100.0 * lo1, ci_high=100.0 * hi1,
        n_ge2=n2, n_clear_ge2=k2,
        pct_clear_ge2=100.0 * k2 / n2, ci_low_ge2=100.0 * lo2, ci_high_ge2=100.0 * hi2,
        median_pIC50_clearers=float(np.median(p1)) if k1 else np.nan,
        min_pIC50_clearers=float(p1.min()) if k1 else np.nan,
        max_pIC50_clearers=float(p1.max()) if k1 else np.nan,
        n_clearers_ge7=int((p1 >= 7.0).sum()),
        n_clearers_ge8=int((p1 >= 8.0).sum()),
    ))

    sel_idx = np.where(any_meas)[0][(tv.to_numpy(float)[any_meas] - np.nanmax(av[any_meas], axis=1)) >= 1.0]
    for idx in sel_idx:
        clearers.append(dict(target=t, chembl_id=d.at[idx, "chembl_id"],
                             pIC50_target=float(tv.iloc[idx]),
                             min_delta=float(tv.iloc[idx] - np.nanmax(av[idx])),
                             in_shortlist=bool(pd.notna(d.at[idx, "in_shortlist"]))))

res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "target_swap_control.csv"), index=False)
pd.DataFrame(clearers).to_csv(os.path.join(OUT, "target_swap_clearers.csv"), index=False)

L = [
    "# F9m — internal target-swap control for the 10x selectivity audit",
    "",
    "Same 721-molecule matrix (`family_audit_matrix.csv`), same exact-IC50 criterion, each",
    "isoform in turn as the target; the other three are anti-targets. Denominator =",
    "molecules with the target measured and at least one anti-target measured. Clear =",
    "pIC50(target) - pIC50(anti) >= 1.0 for ALL measured anti-targets. 95% CI =",
    "Clopper-Pearson exact. Right-most columns give absolute potency of the clearing",
    "molecules (median; min-max; number >=7 and >=8).",
    "",
    "| Target | n | clear | % | 95% CI | n (>=2 anti) | clear | % | 95% CI | median pIC50 | range | >=7 | >=8 |",
    "|---|---:|---:|---:|---|---:|---:|---:|---|---:|---|---:|---:|",
]
for r in rows:
    L.append("| %s | %d | %d | %.1f%% | %.1f–%.1f%% | %d | %d | %.1f%% | %.1f–%.1f%% | %s | %s | %d | %d |" % (
        r["target"], r["n_any"], r["n_clear"], r["pct_clear"], r["ci_low"], r["ci_high"],
        r["n_ge2"], r["n_clear_ge2"], r["pct_clear_ge2"], r["ci_low_ge2"], r["ci_high_ge2"],
        ("%.2f" % r["median_pIC50_clearers"]) if r["n_clear"] else "—",
        ("%.2f–%.2f" % (r["min_pIC50_clearers"], r["max_pIC50_clearers"])) if r["n_clear"] else "—",
        r["n_clearers_ge7"], r["n_clearers_ge8"]))
L += ["", "Caveats: all 721 molecules are from the MMP14 ChEMBL activity set (same-set control, not",
      "a random sample of each target's chemistry); denominators differ across targets because",
      "measurements differ; missingness is not random and spans assays/labs; min-over-measured",
      "permits a single measured anti-target. Absolute potency must be read with the counts.",
      "", "Source: scripts/f9m_target_swap.py."]
open(os.path.join(OUT, "target_swap_control.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")

print(res.to_string(index=False))
print("\n".join(L))
print("wrote target_swap_control.csv/.md, target_swap_clearers.csv")
