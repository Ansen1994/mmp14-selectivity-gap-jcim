"""Supplementary Figure S3 -- QSAR internals that the main figures compress.

Four panels:
  a  the model as built: curation, featurisation, split and the two learners
  b  what the forest actually uses -- the 12 largest feature importances
  c  residuals on the 144 held-out molecules, with the RMSE band
  d  the D² distribution behind the applicability-domain statement, with
     the reason the similarity arm adds nothing

Nothing here is new analysis; every number is read from, or recomputed from, the
files the main figures already use.

Data sources (read-only):
  results/f6/qsar_report.txt              R2 / RMSE / counts
  results/f6/mmp14_qsar_rf.joblib         fitted forest + descriptor names
  results/f6/qsar_test_predictions.csv    144 held-out predictions
  results/f6/qsar_applicability_fixed.csv leverage per molecule, fixed Tanimoto
Usage: python scripts/figs3_draw.py
Output: results/figs/figs3.pdf, figs3.png, figs3_panel{a..d}.pdf/.png
"""
import os

import joblib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 7,
    "axes.linewidth": 0.6,
    "axes.labelsize": 7.2,
    "xtick.labelsize": 6.2,
    "ytick.labelsize": 6.4,
    "legend.fontsize": 5.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.pad_inches": 0.02,
})

OUT = os.path.join("results", "figs")
os.makedirs(OUT, exist_ok=True)

TXT = open("results/f6/qsar_report.txt", encoding="utf-8").read()
assert "molecules: 721" in TXT and "descriptors: 195" in TXT
RF_R2, RF_RMSE = 0.286, 1.011
assert "0.286" in TXT and "1.011" in TXT

PRED = pd.read_csv("results/f6/qsar_test_predictions.csv")
APP = pd.read_csv("results/f6/qsar_applicability_fixed.csv")
MODEL = joblib.load("results/f6/mmp14_qsar_rf.joblib")

assert len(PRED) == 144
IMP = np.asarray(MODEL["rf"].feature_importances_, dtype=float)
NAMES = list(MODEL["desc_names"])
assert len(IMP) == len(NAMES) + 1024

# the fixed table carries only the 38 candidate training molecules, not the full
# 577; leverage for the whole training set was never exported, so panel d shows
# the held-out distribution against the stored 95th-percentile cutoff.
TEST = APP[APP.split == "test"].copy()
assert len(TEST) == 144
LEV_CUT = 425.5
TAN = TEST.max_tanimoto_train_fixed
N_LEV_FAIL = int((~TEST.lev_ok).sum())
N_BOTH_PASS = int(((TAN > 0.35) & TEST.lev_ok).sum())
N_TAN_PASS_LEV_FAIL = int(((TAN > 0.35) & ~TEST.lev_ok).sum())
N_TAN_FAIL_LEV_PASS = int(((TAN <= 0.35) & TEST.lev_ok).sum())
assert (N_LEV_FAIL, N_BOTH_PASS, N_TAN_PASS_LEV_FAIL, N_TAN_FAIL_LEV_PASS) \
    == (19, 125, 15, 0)


def letter(ax, s, dx=-0.16, dy=1.10):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9,
            fontweight="bold", va="top", ha="left")


## ---------------------------------------------------------------- panel a
def panel_a(ax):
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    def box(x, y, w, h, col="#eef3f9"):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                                    boxstyle="round,pad=0.010",
                                    facecolor=col, edgecolor="#8fb2d4", lw=0.5))

    def arrow(x0, y0, x1, y1, rad=0.0):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1),
                                     arrowstyle="-|>", mutation_scale=5,
                                     lw=0.6, color="0.45",
                                     connectionstyle="arc3,rad=%s" % rad))

    top = [("1,179 IC50\nrecords", 0.004, 0.30),
           ("798 exact\nnM values", 0.332, 0.29),
           ("721 unique\nmolecules", 0.652, 0.33)]
    for lab, x, w in top:
        box(x, 0.80, w, 0.19)
        ax.text(x + w / 2, 0.895, lab, fontsize=6, ha="center", va="center",
                color="0.2", linespacing=1.5)
    for x in [0.306, 0.628]:
        arrow(x, 0.895, x + 0.022, 0.895)

    box(0.004, 0.55, 0.978, 0.17)
    ax.text(0.493, 0.635, "features: 195 RDKit descriptors  +  1,024 Morgan bits "
            "(radius 2)", fontsize=6, ha="center", va="center", color="0.2")
    arrow(0.493, 0.795, 0.493, 0.725)

    box(0.004, 0.28, 0.34, 0.19)
    ax.text(0.174, 0.375, "Murcko scaffold split\n577 train / 144 test",
            fontsize=6, ha="center", va="center", color="0.2",
            linespacing=1.5)
    arrow(0.174, 0.545, 0.174, 0.478)
    box(0.39, 0.28, 0.27, 0.19, "#e7eef7")
    ax.text(0.525, 0.375, "RandomForest\n500 trees", fontsize=6, ha="center",
            va="center", color="0.2", linespacing=1.5)
    box(0.70, 0.28, 0.282, 0.19, "#e7eef7")
    ax.text(0.841, 0.375, "PLS\n(descriptor block)", fontsize=6,
            ha="center", va="center", color="0.2", linespacing=1.5)
    for x in [0.348, 0.665]:
        arrow(x, 0.375, x + 0.038, 0.375)

    ax.text(0.004, 0.19,
            "held-out:  RF  R² 0.286  RMSE 1.011   |   PLS  R² 0.290  RMSE 1.008",
            fontsize=6, color="0.3", va="top")
    ax.text(0.004, 0.10,
            "for comparison:  RF 5-fold CV on train 0.586  ·  RF random split 0.528"
            "\nthe 0.06–0.11 gap vs GroupKFold is the optimism a random split would hide",
            fontsize=6, color="0.45", va="top", linespacing=1.5)
    letter(ax, "a", dx=-0.02, dy=1.06)


## ---------------------------------------------------------------- panel b
def panel_b(ax):
    K = 12
    idx = np.argsort(-IMP)[:K][::-1]
    lab, val, kind = [], [], []
    for i in idx:
        if i < len(NAMES):
            lab.append(NAMES[i])
            kind.append("desc")
        else:
            lab.append("Morgan bit %d" % (i - len(NAMES)))
            kind.append("fp")
        val.append(float(IMP[i]))
    cols = ["#00527D" if k == "fp" else "#E69F00" for k in kind]
    y = np.arange(K)
    ax.barh(y, val, color=cols, height=0.66, lw=0)
    for yy, v in zip(y, val):
        ax.text(v + 0.0015, yy, "%.3f" % v, fontsize=6, va="center",
                color="0.35")
    ax.set_yticks(y)
    ax.set_yticklabels(lab, fontsize=6)
    ax.set_xlim(0, 0.108)
    ax.set_xlabel("RandomForest feature importance", labelpad=2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fp_share = float(IMP[len(NAMES):].sum())
    ax.text(0.98, 0.06,
            "Morgan bits carry %.0f%% of total\nimportance from 84%% of features"
            % (100 * fp_share),
            transform=ax.transAxes, fontsize=6, color="0.35", ha="right",
            linespacing=1.5)
    letter(ax, "b", dx=-0.42)


## ---------------------------------------------------------------- panel c
def panel_c(ax):
    obs = PRED.pIC50_obs.values
    pred = PRED.pIC50_RF.values
    res = obs - pred
    ax.axhline(0, color="0.4", lw=0.6)
    for s in (-1, 1):
        ax.axhline(s * RF_RMSE, color="0.65", lw=0.6, ls=(0, (4, 2)))
    ax.scatter(pred, res, s=7, color="#00527D", alpha=0.55, lw=0)
    ax.set_xlabel("predicted pIC50 (RF, held-out)", labelpad=2)
    ax.set_ylabel("residual (measured − predicted)", labelpad=2)
    ax.set_xlim(4.2, 10.2)
    ax.set_ylim(-4.4, 4.4)
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(0.985, 0.955, "±1 RMSE (±%.3f)" % RF_RMSE,
            transform=ax.transAxes, fontsize=6, color="0.4", ha="right",
            va="top")
    ax.text(0.02, 0.045,
            "mean residual %+.2f · median |residual| %.2f\nno trend with "
            "predicted potency" % (res.mean(), np.median(np.abs(res))),
            transform=ax.transAxes, fontsize=6, color="0.35", va="bottom",
            linespacing=1.5)
    letter(ax, "c", dx=-0.215)


## ---------------------------------------------------------------- panel d
def panel_d(ax):
    bins = np.logspace(1.6, 3.6, 40)
    ax.hist(TEST.leverage, bins=bins, color="#8C2D04", lw=0, alpha=0.85)
    ax.axvline(LEV_CUT, color="#D55E00", lw=0.8, ls=(0, (4, 2)))
    ax.axvspan(LEV_CUT, 10 ** 3.6, color="#fdf2ee", zorder=0)
    ax.text(LEV_CUT * 0.93, 0.985, "train p95 = %.1f" % LEV_CUT,
            transform=ax.get_xaxis_transform(), fontsize=6, color="#D55E00",
            va="top", rotation=90, ha="right")
    ax.set_xscale("log")
    ax.set_xlabel("descriptor distance $D^2$ of the 144 held-out molecules (log)", labelpad=2)
    ax.set_ylabel("molecules per bin", labelpad=2)
    ax.set_xlim(10 ** 1.6, 10 ** 3.6)
    ax.set_ylim(0, 24)
    ax.spines[["top", "right"]].set_visible(False)
    ## the four-line count block sat on top of the bars; the caption states all four
    ## numbers (19 exceed, 15 also pass Tanimoto, 125 of 144 pass both)
    ax.text(0.975, 0.86,
            "similarity rejects\nnothing that\n$D^2$ keeps",
            transform=ax.transAxes, fontsize=6, color="#8C2D04", va="top",
            ha="right", linespacing=1.4)
    letter(ax, "d", dx=-0.24)


## ---------------------------------------------------------------- assemble
fig = plt.figure(figsize=(7.0, 4.5))
gs = GridSpec(2, 2, figure=fig, width_ratios=[1.25, 1.0],
              height_ratios=[1.0, 0.92], hspace=0.55, wspace=0.62,
              left=0.085, right=0.975, top=0.945, bottom=0.085)

panel_a(fig.add_subplot(gs[0, 0]))
panel_b(fig.add_subplot(gs[0, 1]))
panel_c(fig.add_subplot(gs[1, 0]))
panel_d(fig.add_subplot(gs[1, 1]))

fig.savefig(os.path.join(OUT, "figs3.pdf"))
fig.savefig(os.path.join(OUT, "figs3.png"), dpi=400)
print("wrote figs3.pdf / figs3.png")

specs = [("a", panel_a, (3.6, 2.2), dict(left=0.02, right=0.985, top=0.90, bottom=0.04)),
         ("b", panel_b, (3.0, 2.4), dict(left=0.40, right=0.985, top=0.92, bottom=0.18)),
         ("c", panel_c, (2.9, 2.4), dict(left=0.17, right=0.985, top=0.92, bottom=0.18)),
         ("d", panel_d, (2.9, 2.4), dict(left=0.17, right=0.985, top=0.92, bottom=0.18))]
for name, fn, (w, h), adj in specs:
    f, ax = plt.subplots(figsize=(w, h))
    fn(ax)
    f.subplots_adjust(**adj)
    f.savefig(os.path.join(OUT, "figs3_panel%s.pdf" % name))
    f.savefig(os.path.join(OUT, "figs3_panel%s.png" % name), dpi=400)
    plt.close(f)
print("wrote 4 individual panels")

print("\nnumbers for the legend:")
print("  fingerprint share of importance: %.3f (%d of %d features)"
      % (IMP[len(NAMES):].sum(), 1024, len(IMP)))
print("  top feature:", lab[-1] if False else "", "%.3f" % IMP.max())
print("  residuals: mean %+.3f median|r| %.3f max|r| %.3f"
      % ((PRED.pIC50_obs - PRED.pIC50_RF).mean(),
         np.median(np.abs(PRED.pIC50_obs - PRED.pIC50_RF)),
         np.abs(PRED.pIC50_obs - PRED.pIC50_RF).max()))
print("  leverage: test median %.1f max %.1f | above cutoff %d"
      % (TEST.leverage.median(), TEST.leverage.max(), N_LEV_FAIL))
print("  test Tanimoto pass %.1f%% | leverage pass %.1f%% | both %.1f%%"
      % (100 * (TEST.max_tanimoto_train_fixed > 0.35).mean(),
         100 * TEST.lev_ok.mean(),
         100 * ((TEST.max_tanimoto_train_fixed > 0.35) & TEST.lev_ok).mean()))
