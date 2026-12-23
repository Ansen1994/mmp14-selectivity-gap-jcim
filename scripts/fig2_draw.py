"""Figure 2 -- the chemical data base and the limits of the model built on it.

Six panels, each answering a question a reviewer will ask about the QSAR section:

  a  how did 1,179 ChEMBL records become 721 molecules, and what was thrown away
  b  is it legitimate to pool all of those measurements (no: assay type matters)
  c  how diverse is the chemistry, and what does the split actually hold out
  d  how well does the model rank a NEW chemotype (with a bootstrap interval)
  e  where does the applicability domain actually bite (D², not similarity)
  f  what does a prediction error of 1 log unit look like

Two things this figure deliberately does NOT do:
  * it does not plot a bar chart without points or intervals -- every effect size
    carries either a bootstrap interval or the individual observations;
  * it does not quote the old "93% in domain" figure. The applicability panel uses
    the corrected table and shows the two domain criteria separately.

Data sources (read-only):
  results/f6/chembl_CHEMBL3869_activities.csv   raw records, assay_type
  results/f6/curation_report.txt                funnel counts
  results/f6/mmp14_curated.csv                  deduplicated molecules
  results/f6/scaffold_split.csv                 per-molecule scaffold and split
  results/f6/qsar_report.txt                    CV and random-split R2
  results/f6/qsar_test_predictions.csv          per-molecule held-out predictions
  results/f6/qsar_applicability_fixed.csv       corrected applicability domain

Usage: python scripts/fig2_draw.py
Output: results/figs/fig2.pdf, fig2.png, fig2_panel{a..f}.pdf/.png
"""
import json
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from matplotlib.patches import FancyArrowPatch

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 7,
    "axes.linewidth": 0.6,
    "axes.labelsize": 7.5,
    "axes.titlesize": 7.5,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.2,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.pad_inches": 0.02,
})

OUT = os.path.join("results", "figs")
os.makedirs(OUT, exist_ok=True)
SEED = 42
rng = np.random.default_rng(SEED)

RAW = pd.read_csv("results/f6/chembl_CHEMBL3869_activities.csv")
CUR = pd.read_csv("results/f6/mmp14_curated.csv", encoding="utf-8-sig")
SCAF = pd.read_csv("results/f6/scaffold_split.csv", encoding="utf-8-sig")
TEST = pd.read_csv("results/f6/qsar_test_predictions.csv")
APPL = pd.read_csv("results/f6/qsar_applicability_fixed.csv")
QSAR_TXT = open("results/f6/qsar_report.txt", encoding="utf-8").read()
CAL = json.load(open("results/f6/F6_calibration_yrandom.json", encoding="utf-8"))
BASEL = json.load(open("results/f6/F6_baselines_summary.json", encoding="utf-8"))
YR = pd.read_csv("results/f6/F6_yrandom_distribution.csv")

C_A, C_B = "#0072B2", "#D55E00"
C_ACC, C_GREY = "#7d3c98", "0.55"


def letter(ax, s, dx=-0.175, dy=1.11):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9,
            fontweight="bold", va="top", ha="left")


## ---------------------------------------------------------------- panel a
def panel_a(ax):
    # horizontal waterfall of the ChEMBL curation; bar lengths are to scale
    rows = [("raw records", 1179, None, "#0072B2"),
            ("after unit filter", 1147, 32, "#0072B2"),
            ("exact IC50s", 798, 349, "#0072B2"),
            ("unique molecules", 721, 77, "#00527D")]
    ys = [3, 2, 1, 0]
    for (label, count, drop, col), y in zip(rows, ys):
        ax.barh(y, count, height=0.58, color=col, zorder=2)
        if drop:
            ax.barh(y, drop, left=count, height=0.58, color="#d9d9d9",
                    edgecolor="#8c8c8c", hatch="///", lw=0.5, zorder=1)
            ax.text(count + drop / 2, y + 0.36, "−%d" % drop, fontsize=6.0,
                    ha="center", va="bottom", color="#8C2D04")
        ax.text(count + (18 if drop else 18), y, "{:,}".format(count), fontsize=6.6,
                ha="left", va="center",
                color="#00527D" if drop else "#0b4f8a", fontweight="bold")

    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in rows], fontsize=6.4)
    ax.tick_params(axis="y", length=0, pad=2)
    ax.set_xlim(0, 1350)
    ax.set_ylim(-0.55, 3.75)
    ax.set_xlabel("ChEMBL IC50 records", labelpad=2)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="x", length=2, width=0.5)
    letter(ax, "a", dx=-0.14, dy=1.12)


## ---------------------------------------------------------------- panel b
def panel_b(ax):
    u = RAW[(RAW.standard_units == "nM") & (RAW.standard_relation == "=") &
            RAW.standard_value.notna() & (RAW.standard_value > 0)].copy()
    u["pIC50"] = 9 - np.log10(u.standard_value)
    assert len(u) == 798, len(u)

    order = ["B", "F", "A"]
    lab = {"B": "biochemical", "F": "functional", "A": "other"}
    cols = {"B": C_B, "F": C_A, "A": C_GREY}
    for i, k in enumerate(order):
        v = u.loc[u.assay_type == k, "pIC50"].values
        jit = rng.normal(0, 0.075, len(v))
        ax.scatter(np.full(len(v), i) + jit, v, s=4.5, color=cols[k],
                   alpha=0.35, lw=0, zorder=2)
        bp = ax.boxplot([v], positions=[i], widths=0.42, showfliers=False,
                        patch_artist=True, zorder=3)
        for b in bp["boxes"]:
            b.set(facecolor="none", edgecolor=cols[k], lw=0.9)
        for w in bp["whiskers"] + bp["caps"]:
            w.set(color=cols[k], lw=0.7)
        for m in bp["medians"]:
            m.set(color=cols[k], lw=1.4)
        ax.text(i, 9.85, "n = %d\nmed %.2f" % (len(v), np.median(v)),
                ha="center", va="top", fontsize=6, color=cols[k])

    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(["biochem.", "functional", "other"])
    ax.set_ylabel("pIC50", labelpad=2)
    ax.set_ylim(3.0, 10.1)
    ax.set_xlim(-0.55, len(order) - 0.45)
    ax.spines[["top", "right"]].set_visible(False)
    med_b = float(np.median(u.loc[u.assay_type == "B", "pIC50"]))
    med_f = float(np.median(u.loc[u.assay_type == "F", "pIC50"]))
    ax.annotate("", xy=(0.5, med_f), xytext=(0.5, med_b),
                arrowprops=dict(arrowstyle="<->", lw=0.7, color="0.4"))
    ax.text(0.55, (med_b + med_f) / 2, "%.2f\nlog" % (med_b - med_f),
            fontsize=6, ha="left", va="center", color="0.35",
            linespacing=1.25)
    letter(ax, "b")


## ---------------------------------------------------------------- panel c
def panel_c(ax):
    for st, col, lab_ in [("train", C_B, "train"), ("test", C_A, "held-out")]:
        vc = SCAF.loc[SCAF.set == st, "scaffold"].value_counts().values
        ax.plot(np.arange(1, len(vc) + 1), vc, marker="o", ms=2.4, lw=0.9,
                color=col, label="%s · %d scaffolds" % (lab_, len(vc)))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("scaffold rank by size", labelpad=2)
    ax.set_ylabel("molecules per scaffold", labelpad=2)
    ax.legend(frameon=False, loc="upper right", handlelength=1.1,
              borderpad=0.15, labelspacing=0.25, fontsize=6)
    ax.spines[["top", "right"]].set_visible(False)

    ## "72% of the 315 training scaffolds are singletons" is in the caption; inside the
    ## axes the only vacant strip at that height is the curve itself
    letter(ax, "c")


## ---------------------------------------------------------------- panel d
def r2(yt, yp):
    return 1 - np.sum((yt - yp) ** 2) / np.sum((yt - yt.mean()) ** 2)


def boot_r2(yt, yp, n=2000):
    out = []
    for _ in range(n):
        i = rng.integers(0, len(yt), len(yt))
        if len(np.unique(yt[i])) < 3:
            continue
        out.append(r2(yt[i], yp[i]))
    return np.percentile(out, [2.5, 97.5])


def panel_d(ax):
    rows = {}
    for line in QSAR_TXT.splitlines():
        m = re.match(r"^(PLS \(descriptors\)|RandomForest \(desc\+FP\)|"
                     r"RF 5-fold CV \(train\)|RandomForest, RANDOM split)\s+"
                     r"(-?\d+\.\d+)", line.strip())
        if m:
            rows[m.group(1)] = float(m.group(2))
    assert len(rows) == 4, rows

    yt, yp_rf = TEST.pIC50_obs.values, TEST.pIC50_RF.values
    yp_pls = TEST.pIC50_PLS.values
    ridge = BASEL["heldout_144"]["ridge_desc"]["R2"]
    gkf_rf = BASEL["groupkfold_5"]["RF"]
    items = [
        ("RF scaffold", r2(yt, yp_rf), boot_r2(yt, yp_rf), C_B),
        ("PLS scaffold", r2(yt, yp_pls), boot_r2(yt, yp_pls), C_B),
        ("Ridge desc. (linear)", ridge, None, C_ACC),
        ("RF GKF (5-fold)", gkf_rf["R2_mean"],
         (gkf_rf["R2_mean"] - gkf_rf["R2_sd"],
          gkf_rf["R2_mean"] + gkf_rf["R2_sd"]), "#009E73"),
        ("RF 5-fold CV", rows["RF 5-fold CV (train)"], None, C_GREY),
        ("RF random", rows["RandomForest, RANDOM split"], None, "#E69F00"),
    ]
    for i, (lab_, v, ci, col) in enumerate(items):
        y = len(items) - 1 - i
        if ci is not None:
            ax.plot([ci[0], ci[1]], [y, y], color=col, lw=1.1, alpha=0.55,
                    solid_capstyle="round", zorder=2)
        ax.scatter(v, y, s=30, color=col, zorder=3)
        txt = "%.3f" % v
        if ci is not None:
            txt += "  [%.2f, %.2f]" % (ci[0], ci[1])
        ax.text(v, y + 0.20, txt, fontsize=5.6, ha="center", color=col)

    ax.set_yticks(range(len(items)))
    ax.set_yticklabels([it[0] for it in items][::-1], fontsize=6.2)
    ax.set_xlabel("$R^2$ by evaluation set (labelled)", labelpad=2)
    ax.set_xlim(0, 0.72)
    ax.set_ylim(-0.55, len(items) - 0.35)
    ax.spines[["top", "right"]].set_visible(False)

    letter(ax, "d")


## ---------------------------------------------------------------- panel e
def panel_e(ax):
    te = APPL[APPL.group.str.startswith("test")].copy()
    lev_cut = 425.5
    inside = te.in_domain_fixed.values
    ax.axhline(lev_cut, color="0.45", lw=0.7, ls=(0, (4, 2)), zorder=1)
    ax.axvline(0.35, color="0.45", lw=0.7, ls=(0, (4, 2)), zorder=1)

    ax.scatter(te.max_tanimoto_train_fixed[inside],
               te.leverage[inside], s=9, color=C_B, alpha=0.7, lw=0,
               label="in domain (%d)" % inside.sum(), zorder=3)
    ax.scatter(te.max_tanimoto_train_fixed[~inside],
               te.leverage[~inside], s=9, color=C_A, alpha=0.7, lw=0,
               label="outside (%d)" % (~inside).sum(), zorder=3)

    ax.set_yscale("log")
    ax.set_xlabel("nearest-neighbour Tanimoto to train", labelpad=2)
    ax.set_ylabel("descriptor distance $D^2$ (log)", labelpad=2)
    ax.set_xlim(0.10, 0.95)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="lower left", handletextpad=0.3, borderpad=0.15,
              labelspacing=0.25)
    ax.text(0.115, lev_cut * 1.10, "p95 = %.1f" % lev_cut,
            fontsize=6, color="0.4", ha="left", va="bottom")
    ax.text(0.362, 620, "Tanimoto 0.35", fontsize=6, color="0.4", rotation=90,
            va="bottom", ha="left")
    ## the three applicability percentages are in the caption (Fig. 2 legend, "125 of
    ## 144 (86.8%) pass both"): inside the panel every horizontal strip of that width
    ## crosses points
    letter(ax, "e")


## ---------------------------------------------------------------- panel f
def panel_f(ax):
    o, p = TEST.pIC50_obs.values, TEST.pIC50_RF.values
    ins = TEST.in_domain.values.astype(bool)
    lim = (3.0, 10.2)
    ax.plot(lim, lim, color="0.55", lw=0.7, ls=(0, (4, 2)), zorder=1)
    ax.scatter(o[ins], p[ins], s=10, color=C_B, alpha=0.7, lw=0,
               label="in domain (n=%d)" % ins.sum(), zorder=3)
    ax.scatter(o[~ins], p[~ins], s=10, color=C_A, alpha=0.7, lw=0,
               label="outside (n=%d)" % (~ins).sum(), zorder=3)

    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("measured pIC50", labelpad=2)
    ax.set_ylabel("predicted pIC50 (RF)", labelpad=2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="upper left", handletextpad=0.3, borderpad=0.15,
              labelspacing=0.25)
    ax.text(0.97, 0.06,
            "$R^2$ = 0.286\nRMSE = 1.01 log\n$\\rho$ = 0.53",
            transform=ax.transAxes, fontsize=6.0, ha="right", va="bottom",
            color="0.25", linespacing=1.35)
    letter(ax, "f")


## ---------------------------------------------------------------- panel g
def panel_g(ax):
    """Held-out calibration: binned mean observed against mean predicted."""
    obs = TEST.pIC50_obs.values
    lim = (3.4, 9.7)
    ax.plot(lim, lim, color="0.55", lw=0.7, ls=(0, (4, 2)), zorder=1)
    for key, col, mk, nm in [("pIC50_RF", C_B, "o", "RF"),
                             ("pIC50_PLS", C_A, "s", "PLS")]:
        pred = TEST[key].values
        qb = pd.qcut(pred, 6, duplicates="drop")
        g = pd.DataFrame({"p": pred, "o": obs, "b": qb}).groupby(
            "b", observed=True).agg(x=("p", "mean"), y=("o", "mean"),
                                    n=("o", "size"), sd=("o", "std"))
        se = 1.96 * g.sd / np.sqrt(g.n)
        cal = CAL["calibration_" + nm.lower()]
        ax.errorbar(g.x, g.y, yerr=se, fmt=mk, ms=3.4, color=col, lw=0.9,
                    capsize=1.8, elinewidth=0.7,
                    label="%s  slope %.2f (%.2f–%.2f)" % (
                        nm, cal["slope"], cal["slope_ci"][0], cal["slope_ci"][1]),
                    zorder=3)
        xx = np.linspace(g.x.min(), g.x.max(), 50)
        ax.plot(xx, cal["intercept"] + cal["slope"] * xx, color=col, lw=0.7,
                alpha=0.75, zorder=2)
    ax.set_xlim(*lim)
    ax.set_ylim(3.6, 9.4)
    ax.set_xlabel("mean predicted pIC50 (binned, 6 bins)", labelpad=2)
    ax.set_ylabel("mean measured pIC50 ± 95% CI", labelpad=2)
    ax.set_title("held-out calibration (n = 144)", loc="left", fontsize=6.8, pad=3)
    ax.legend(frameon=False, loc="upper left", fontsize=5.6,
              handlelength=1.2, borderpad=0.1, labelspacing=0.25)
    ax.spines[["top", "right"]].set_visible(False)
    letter(ax, "g", dx=-0.13)


## ---------------------------------------------------------------- panel h
def panel_h(ax):
    """Y-randomization null distribution (full response shuffle)."""
    lo = min(YR.r2_full.min(), -0.8)
    bins = np.linspace(lo - 0.02, 0.35, 30)
    for nm, col in [("RF", C_B), ("PLS", C_A)]:
        v = YR.loc[YR.model == nm, "r2_full"].values
        ax.hist(v, bins=bins, color=col, alpha=0.35, edgecolor=col,
                lw=0.6, label="%s · %d shuffles" % (nm, len(v)))
    ax.axvline(CAL["calibration_rf"]["r2"], color=C_B, lw=1.0, ls="-")
    ax.axvline(CAL["calibration_pls"]["r2"], color=C_A, lw=1.0, ls=(0, (3, 2)))
    ax.axvline(0, color="0.55", lw=0.5)
    ax.text(0.985, 0.96,
            "observed\nRF 0.286\nPLS 0.290",
            transform=ax.transAxes, ha="right", va="top", fontsize=5.6,
            color="0.25", linespacing=1.25)
    ax.set_xlim(lo - 0.02, 0.35)
    ax.set_xlabel("shuffled-response $R^2$", labelpad=2)
    ax.set_ylabel("permutations", labelpad=2)
    ax.set_title("y-randomization", loc="left", fontsize=6.8, pad=3)
    ax.legend(frameon=False, loc="upper left", fontsize=5.6,
              handlelength=1.2, borderpad=0.1, labelspacing=0.25)
    ax.spines[["top", "right"]].set_visible(False)
    letter(ax, "h", dx=-0.16)


## ---------------------------------------------------------------- assemble
fig = plt.figure(figsize=(7.2, 7.8))
gs = GridSpec(3, 3, figure=fig, hspace=0.62, wspace=0.50,
              left=0.175, right=0.985, top=0.97, bottom=0.075)

panel_a(fig.add_subplot(gs[0, 0]))
panel_b(fig.add_subplot(gs[0, 1]))
panel_c(fig.add_subplot(gs[0, 2]))
panel_d(fig.add_subplot(gs[1, 0]))
panel_e(fig.add_subplot(gs[1, 1]))
panel_f(fig.add_subplot(gs[1, 2]))
panel_g(fig.add_subplot(gs[2, :2]))
panel_h(fig.add_subplot(gs[2, 2]))

fig.savefig(os.path.join(OUT, "fig2.pdf"))
fig.savefig(os.path.join(OUT, "fig2.png"), dpi=400)
print("wrote fig2.pdf / fig2.png")

for name, fn in [("a", panel_a), ("b", panel_b), ("c", panel_c),
                 ("d", panel_d), ("e", panel_e), ("f", panel_f),
                 ("g", panel_g), ("h", panel_h)]:
    f, ax = plt.subplots(figsize=(3.4, 2.9) if name != "g" else (4.8, 2.7))
    fn(ax)
    f.subplots_adjust(left=0.20, right=0.97, top=0.90, bottom=0.16)
    if name == "g":
        f.subplots_adjust(left=0.10, right=0.985, top=0.90, bottom=0.17)
    f.savefig(os.path.join(OUT, "fig2_panel%s.pdf" % name))
    f.savefig(os.path.join(OUT, "fig2_panel%s.png" % name), dpi=400)
    plt.close(f)
print("wrote 8 individual panels")

print("\nnumbers for the legend:")
print("  funnel 1179 -> 1147 -> 798 -> 721")
_u = RAW[(RAW.standard_units == "nM") & (RAW.standard_relation == "=") &
         RAW.standard_value.notna() & (RAW.standard_value > 0)].copy()
_u["pIC50"] = 9 - np.log10(_u.standard_value)
print("  assay_type: %s"
      % {k: (int((_u.assay_type == k).sum()),
             round(float(np.median(_u.loc[_u.assay_type == k, "pIC50"])), 2))
         for k in ["B", "F", "A"]})
print("  scaffolds train %d / test %d | test largest %d"
      % (SCAF.loc[SCAF.set == "train", "scaffold"].nunique(),
         SCAF.loc[SCAF.set == "test", "scaffold"].nunique(),
         SCAF.loc[SCAF.set == "test", "scaffold"].value_counts().iloc[0]))
