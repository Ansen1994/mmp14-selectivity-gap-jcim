#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
F7 Gate 0 -- zero-cost preflight audit for the comparative-docking figure.

Purpose
-------
Before spending any docking compute, decide whether comparative docking CAN
in principle resolve MMP14-vs-anti-target selectivity in this compound set.
Two questions, both answerable from data already on disk:

  G0  Is the measured selectivity effect large enough to be detectable?
      -> effect-size inventory on results/f6/selectivity_matrix.csv
  G1  Is the ligand set compatible with zinc-chelating docking at all?
      -> pharmacophore audit on results/f6/f7_docking_shortlist.csv

Plus the theoretical ceiling: given the measured signal SD and the typical
scoring-function error, what is the maximum attainable correlation between
docking dScore and measured delta-pIC50?  This is the attenuation ceiling
(r_max = SD_sig / sqrt(SD_sig^2 + sigma_score^2)); no docking protocol can
exceed it.  If r_max is low, the figure is a weak figure no matter how much
compute is thrown at it.

Outputs (results/f7/)
---------------------
  F7_gateA_effect_size.csv     per-anti-target effect-size summary
  F7_gateA_ceiling.csv         attenuation ceiling vs assumed score error
  F7_gate0_verdict.txt         pass/fail lines, copy-paste into the thesis

Run:  python scripts/f7_gate0_audit.py
"""
import os
import sys
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F6 = os.path.join(ROOT, "results", "f6")
OUT = os.path.join(ROOT, "results", "f7")
os.makedirs(OUT, exist_ok=True)

# 1 pIC50 unit = 2.303 RT = 1.364 kcal/mol at 298 K
KCAL_PER_PIC50 = 1.364

# Typical reported scoring-function error for cross-target / homologous-pocket
# comparative docking.  Vina and Glide-SP both sit near 2.0-2.5 kcal/mol on
# congeneric series; MM-GBSA rescoring near 1.5.  We tabulate the whole range
# rather than committing to one number.
SIGMA_GRID = [1.0, 1.5, 2.0, 2.5, 3.0]

# Pre-registered thresholds -- fixed BEFORE looking at the numbers in anger.
TH_SIGNAL_SD = 0.60      # pooled SD of delta-pIC50 must reach this
TH_HYDROXAMATE = 0.70    # fraction of ligands carrying a ZBG
TH_RMAX_MIN = 0.50       # ceiling must clear this or the figure is not worth it


def load():
    sm = pd.read_csv(os.path.join(F6, "selectivity_matrix.csv"))
    sm.columns = [c.strip().lstrip("\ufeff") for c in sm.columns]
    sl = pd.read_csv(os.path.join(F6, "f7_docking_shortlist.csv"))
    sl.columns = [c.strip().lstrip("\ufeff") for c in sl.columns]
    return sm, sl


def gate_a(sm):
    """Effect-size inventory on the measured selectivity deltas."""
    rows = []
    for t, name in [("d_MMP2", "MMP2"), ("d_MMP9", "MMP9"), ("d_MMP13", "MMP13")]:
        x = sm[t].dropna()
        rows.append(dict(
            anti_target=name, n=len(x),
            mean=round(x.mean(), 3), sd=round(x.std(), 3),
            median=round(x.median(), 3),
            q25=round(x.quantile(.25), 3), q75=round(x.quantile(.75), 3),
            min=round(x.min(), 3), max=round(x.max(), 3),
        ))
    tab = pd.DataFrame(rows)

    pooled_signed = pd.concat([sm["d_MMP2"], sm["d_MMP9"], sm["d_MMP13"]]).dropna()
    pooled_abs = pooled_signed.abs()

    # per-compound worst case over its measured anti-targets
    sm = sm.copy()
    sm["max_abs_d"] = sm[["d_MMP2", "d_MMP9", "d_MMP13"]].abs().max(axis=1)
    m = sm["max_abs_d"].dropna()

    summary = dict(
        n_compounds=len(sm),
        n_pairs=len(pooled_signed),
        pooled_signed_sd=round(pooled_signed.std(), 3),
        pooled_signed_sd_kcal=round(pooled_signed.std() * KCAL_PER_PIC50, 3),
        pooled_abs_median=round(pooled_abs.median(), 3),
        pooled_abs_median_fold=round(10 ** pooled_abs.median(), 2),
        pooled_abs_p90=round(pooled_abs.quantile(.90), 3),
        pooled_abs_p90_fold=round(10 ** pooled_abs.quantile(.90), 2),
        percpd_max_median=round(m.median(), 3),
        percpd_max_median_fold=round(10 ** m.median(), 2),
        n_ge_10x=int((m >= 1.0).sum()),
        n_ge_3x=int((m >= 0.5).sum()),
        n_lt_2x=int((m < 0.3).sum()),
        n_with_maxtarget=int(len(m)),
    )
    return tab, summary, pooled_signed.std()


def gate_b(sl):
    """Pharmacophore audit: can these ligands be docked against a zinc site?"""
    in_range = ((sl.mw >= 300) & (sl.mw <= 550)).sum()
    return dict(
        n=len(sl),
        n_hydroxamate=int(sl.hydroxamate.sum()),
        frac_hydroxamate=round(sl.hydroxamate.mean(), 3),
        n_mw_300_550=int(in_range),
        frac_mw_300_550=round(in_range / len(sl), 3),
        n_mw_gt500=int((sl.mw > 500).sum()),
        n_clogp_gt4=int((sl.clogp > 4).sum()),
        n_tpsa_gt140=int((sl.tpsa > 140).sum()),
        n_rotb_gt10=int((sl.rotb > 10).sum()),
        n_unique_scaffold=int(sl.scaffold.nunique()),
        mw_median=round(sl.mw.median(), 1),
        in_domain_all=bool(sl.in_domain.all()),
    )


def ceiling(sd_sig):
    """Attenuation ceiling: max attainable r given signal SD and score error."""
    rows = []
    for e in SIGMA_GRID:
        sp = e / KCAL_PER_PIC50
        r = sd_sig / np.sqrt(sd_sig ** 2 + sp ** 2)
        rows.append(dict(
            score_rmse_kcal=e,
            score_rmse_pic50=round(sp, 3),
            r_max=round(r, 3),
            var_explained_pct=round(r ** 2 * 100, 1),
            # SNR available for the very effect the figure must resolve:
            # a 10-fold window = 1.0 pIC50 = 1.364 kcal/mol.
            # SNR < 1 means the tool cannot see the thing it is asked to explain.
            snr_10fold=round(1.364 / e, 2),
            snr_3fold=round(0.652 / e, 2),
        ))
    return pd.DataFrame(rows)


def main():
    sm, sl = load()
    tab, a, sd_sig = gate_a(sm)
    b = gate_b(sl)
    c = ceiling(sd_sig)

    tab.to_csv(os.path.join(OUT, "F7_gateA_effect_size.csv"), index=False, encoding="utf-8-sig")
    c.to_csv(os.path.join(OUT, "F7_gateA_ceiling.csv"), index=False, encoding="utf-8-sig")

    L = []
    L.append("F7 GATE 0 -- PREFLIGHT AUDIT")
    L.append("=" * 72)
    L.append("")
    L.append("[G0] Is the measured selectivity effect big enough to detect?")
    L.append(f"  compounds                : {a['n_compounds']}")
    L.append(f"  compound x anti-target   : {a['n_pairs']} measured delta values")
    L.append(f"  pooled SD of delta-pIC50 : {a['pooled_signed_sd']:.3f}"
             f"  (= {a['pooled_signed_sd_kcal']:.2f} kcal/mol)")
    L.append(f"  median |delta|           : {a['pooled_abs_median']:.3f}"
             f"  ({a['pooled_abs_median_fold']:.1f}x)")
    L.append(f"  90th pct |delta|         : {a['pooled_abs_p90']:.3f}"
             f"  ({a['pooled_abs_p90_fold']:.0f}x)")
    L.append(f"  per-compound max |delta| : median {a['percpd_max_median']:.2f}"
             f" ({a['percpd_max_median_fold']:.1f}x)")
    L.append(f"    >= 10x window          : {a['n_ge_10x']} / {a['n_with_maxtarget']}")
    L.append(f"    >= 3x window           : {a['n_ge_3x']} / {a['n_with_maxtarget']}")
    L.append(f"    < 2x (flat)            : {a['n_lt_2x']} / {a['n_with_maxtarget']}")
    g0 = a["pooled_signed_sd"] >= TH_SIGNAL_SD
    L.append(f"  threshold SD >= {TH_SIGNAL_SD:.2f}  -> {'PASS' if g0 else 'FAIL'}")
    L.append("")
    L.append("[G1] Is the ligand set dockable against a catalytic zinc?")
    L.append(f"  hydroxamate / ZBG        : {b['n_hydroxamate']}/{b['n']}"
             f" = {b['frac_hydroxamate']*100:.1f}%")
    L.append(f"  MW in 300-550            : {b['n_mw_300_550']}/{b['n']}"
             f" = {b['frac_mw_300_550']*100:.1f}%  (median {b['mw_median']})")
    L.append(f"  MW>500 / cLogP>4 / TPSA>140 / rotB>10 : "
             f"{b['n_mw_gt500']} / {b['n_clogp_gt4']} / {b['n_tpsa_gt140']} / {b['n_rotb_gt10']}")
    L.append(f"  unique scaffolds         : {b['n_unique_scaffold']}/{b['n']}")
    L.append(f"  all inside QSAR domain   : {b['in_domain_all']}")
    g1 = b["frac_hydroxamate"] >= TH_HYDROXAMATE
    L.append(f"  threshold ZBG >= {TH_HYDROXAMATE*100:.0f}%  -> {'PASS' if g1 else 'FAIL'}")
    L.append("")
    L.append("[CEILING] Max attainable correlation between dScore and delta-pIC50")
    L.append("  (attenuation: r_max = SD_sig / sqrt(SD_sig^2 + sigma_score^2))")
    L.append(f"  {'score RMSE':>11s} {'pIC50 eq.':>10s} {'r_max':>7s} {'R2':>6s} "
             f"{'SNR@10x':>8s} {'SNR@3x':>7s}")
    for _, r in c.iterrows():
        L.append(f"  {r.score_rmse_kcal:10.1f}  {r.score_rmse_pic50:9.2f} "
                 f"{r.r_max:7.2f} {r.var_explained_pct:5.0f}% "
                 f"{r.snr_10fold:8.2f} {r.snr_3fold:7.2f}")
    r_at_2 = float(c.loc[c.score_rmse_kcal == 2.0, "r_max"].iloc[0])
    snr_10_2 = float(c.loc[c.score_rmse_kcal == 2.0, "snr_10fold"].iloc[0])
    L.append(f"  at the usual 2.0 kcal/mol error: ceiling r = {r_at_2:.2f}, "
             f"SNR for a 10x window = {snr_10_2:.2f}  (< 1 = cannot resolve)")
    L.append(f"  threshold r_max >= {TH_RMAX_MIN:.2f}  -> "
             f"{'PASS' if r_at_2 >= TH_RMAX_MIN else 'FAIL'}")
    L.append("")
    L.append("  Read the SNR column as: to resolve the effect the figure is")
    L.append("  about, the score error must be smaller than the effect. At")
    L.append("  2.0 kcal/mol it is not -- the tool's noise is larger than the")
    L.append("  signal it is being asked to explain. Only MM-GBSA-class")
    L.append("  rescoring (1.0-1.5) gets close to break-even.")
    L.append("")
    L.append("VERDICT")
    L.append("-" * 72)
    if g0 and g1:
        L.append("  G0 PASS, G1 PASS.")
        L.append("  Comparative docking is NOT ruled out by principle. The measured")
        L.append(f"  selectivity signal ({a['pooled_signed_sd']:.2f} pIC50 units) is large")
        L.append("  enough to be detectable, and the ligand set is zinc-competent.")
        L.append("")
        L.append(f"  BUT the ceiling is binding: at realistic score error the best")
        L.append(f"  attainable correlation is r ~ {r_at_2:.2f} (R2 ~ {r_at_2**2*100:.0f}%).")
        L.append("  A figure built on that correlation is WEAK EVIDENCE by")
        L.append("  construction -- it can say 'pocket differences explain part of")
        L.append("  the selectivity', never 'pocket differences explain the")
        L.append("  selectivity'. Plan the narrative accordingly, or do not build")
        L.append("  the figure.")
    else:
        L.append("  STOP. A preflight gate failed; do not acquire structures.")
    L.append("")
    L.append("  Next gate requiring new input: G2 redocking (needs structures).")
    L.append("=" * 72)

    txt = "\n".join(L)
    with open(os.path.join(OUT, "F7_gate0_verdict.txt"), "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)
    return 0 if (g0 and g1) else 1


if __name__ == "__main__":
    sys.exit(main())
