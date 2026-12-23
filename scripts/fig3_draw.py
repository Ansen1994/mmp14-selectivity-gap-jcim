"""Figure 3 -- the selectivity gap. The strongest panel in the paper.

The argument the figure has to make, in order:
  a  every candidate is potent against MMP14 (that is how they were selected)
  b  but almost all of them are MORE potent against a sister protease; the
     selectivity window delta is negative nearly everywhere
  c  the accounting: zero compounds clear a 10x window over every anti-target
     they were measured against, one clears 3-10x, and that one has a hole
  d  what the worst offenders look like -- recognised hydroxamate chemotypes,
     not exotic scaffolds
  e  the single 3-10x compound, and why even that claim is conditional on an
     unmeasured anti-target

Correction to the figure skeleton: panel a was specified as "ranked by predicted
pIC50", but f6_select_report.txt states explicitly that ranking is by MEASURED
pIC50 because all 721 molecules already carry a measurement and ranking by the
model would be circular. Panel a therefore plots measured potency, and the model
prediction is not used at all in this figure.

Data sources (read-only):
  results/f6/selectivity_matrix.csv      per-compound pIC50 and delta vs MMP2/9/13
  results/f6/f7_docking_shortlist.csv    tier assignment
  results/f6/selectivity_report.txt      accounting text (cross-checked)

Usage: python scripts/fig3_draw.py
Output: results/figs/fig3.pdf, fig3.png, fig3_panel{a..e}.pdf/.png
"""
import collections
import io
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.gridspec import GridSpec
from rdkit import Chem, RDLogger
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")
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

SEL = pd.read_csv("results/f6/selectivity_matrix.csv")
assert len(SEL) == 42
TSC = pd.read_csv("results/f9/target_swap_control.csv")
assert len(TSC) == 4

# full-set background (was Supplementary Figure S4a)
FAM = pd.read_csv("results/f9/family_audit_matrix.csv")
FAM["min_delta"] = pd.to_numeric(FAM["min_delta_primary"], errors="coerce")
AUD = FAM.dropna(subset=["min_delta"]).copy()
assert len(AUD) == 567 and int((AUD.min_delta >= 1.0).sum()) == 4
assert abs(float(AUD.min_delta.median()) + 1.18) < 0.01

# MMPA pairs with same-document flag (same logic as f6_mmpa_controls.py)
MMPA = pd.read_csv("results/f6/F6_mmpa_pairs.csv")
_acts = json.load(open("results/f9/family_activities_v2.json"))
_docs = collections.defaultdict(set)
for _k, _v in _acts.items():
    _g = _k.split("|")[0]
    for _r in _v:
        _docs[(_g, _r["molecule"])].add(_r["doc"])
MMPA["same_doc"] = [bool(_docs.get((r.target, r.id_i), set())
                         & _docs.get((r.target, r.id_j), set()))
                    for _, r in MMPA.iterrows()]
assert len(MMPA) == 4771 and int(MMPA.same_doc.sum()) == 2358
assert int((MMPA.d_delta_max.abs() >= 1).sum()) == 1723
assert int((MMPA.loc[MMPA.same_doc, "d_delta_max"].abs() >= 1).sum()) == 606

TIERS = ["A_potent_cell_permeable", "B_potent_permeability_risk",
         "C_moderate_series_walk", "D_weak_control"]
TLAB = {"A_potent_cell_permeable": "A potent, permeable",
        "B_potent_permeability_risk": "B potent, flagged",
        "C_moderate_series_walk": "C moderate",
        "D_weak_control": "D weak control"}
TCOL = {"A_potent_cell_permeable": "#0072B2",
        "B_potent_permeability_risk": "#E69F00",
        "C_moderate_series_walk": "#009E73",
        "D_weak_control": "0.55"}

# diverging map: blue = MMP14-preferring (good), red = anti-target-preferring
DIV = LinearSegmentedColormap.from_list(
    "sel", ["#8C2D04", "#D55E00", "#f3d9d6", "#ffffff",
            "#cfe0f2", "#56B4E9", "#00527D"])


def letter(ax, s, dx=-0.18, dy=1.10):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9,
            fontweight="bold", va="top", ha="left")


## ---------------------------------------------------------------- panel a
def panel_a(ax):
    d = SEL.copy()
    order = {t: i for i, t in enumerate(TIERS)}
    d["t_rank"] = d.role.map(order)
    d = d.sort_values(["t_rank", "pIC50_MMP14"], ascending=[True, False]).reset_index(drop=True)

    y = np.arange(len(d))[::-1]
    ax.scatter(d.pIC50_MMP14.values, y, s=10 + 7 * d.mmp14_n.values,
               color=[TCOL[r] for r in d.role], alpha=0.85, lw=0, zorder=3)

    ax.axvline(8.0, color="0.45", lw=0.7, ls=(0, (4, 2)), zorder=1)
    ax.text(8.10, 0.2, "10 nM", fontsize=6, color="0.45", va="bottom",
            ha="left")

    ax.set_yticks([])
    ax.set_xlim(4.7, 9.9)
    ax.set_ylim(-0.8, len(d) + 0.2)
    ax.set_xlabel("measured pIC50 vs MMP14", labelpad=2)
    ax.spines[["top", "right", "left"]].set_visible(False)

    for t in TIERS:
        n = int((d.role == t).sum())
        ax.scatter([], [], s=24, color=TCOL[t], label="%s (n=%d)" % (TLAB[t], n))
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.42, -0.205),
              ncol=2, handletextpad=0.22, columnspacing=0.7,
              borderpad=0.0, labelspacing=0.26, fontsize=6)
    ## the "marker area is proportional to n" note lives in the caption: at 6 pt it
    ## is as wide as the panel and runs into the high-pIC50 points
    letter(ax, "a", dx=-0.10)


## ---------------------------------------------------------------- panel b
def panel_b(ax):
    d = SEL.copy()
    d["minfill"] = d.min_delta.fillna(9)
    d = d.sort_values("minfill", ascending=True).reset_index(drop=True)

    M = d[["d_MMP2", "d_MMP9", "d_MMP13"]].values.astype(float)
    masked = np.ma.masked_invalid(M)
    cmap = DIV.copy()
    cmap.set_bad("#e8e8e8")
    im = ax.imshow(masked, aspect="auto", cmap=cmap,
                   norm=TwoSlopeNorm(vmin=-3.8, vcenter=0.0, vmax=1.0),
                   interpolation="nearest")

    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["MMP2", "MMP9", "MMP13"])
    ax.set_yticks([])
    ax.set_ylabel("42 compounds", labelpad=2)

    # thin tier strip on the left
    ax.set_xlim(-0.78, 2.5)
    for i, r in d.iterrows():
        ax.add_patch(plt.Rectangle((-0.72, i - 0.5), 0.18, 1.0,
                                   color=TCOL[r.role], lw=0))

    # hatch the missing cells so they read as "not measured", not as zero
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isnan(M[i, j]):
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1,
                                           facecolor="#e8e8e8", edgecolor="0.75",
                                           hatch="///", lw=0.3))

    ax.axhline(0.5, color="0.2", lw=0.4)
    cb = plt.colorbar(im, ax=ax, fraction=0.036, pad=0.02,
                      ticks=[-3, -2, -1, 0, 1])
    cb.ax.tick_params(labelsize=6, length=2, pad=1.5)
    cb.outline.set_linewidth(0.4)
    ax.text(0.0, -0.155, "ΔpIC50 (MMP14 − anti-target): red = anti-target wins",
            transform=ax.transAxes, fontsize=6, ha="left", color="#8C2D04")
    letter(ax, "b", dx=-0.235)


## ---------------------------------------------------------------- panel c
def panel_c(ax):
    d = SEL.selectivity.astype(str)
    rows = [
        ("MMP14 >10x (all)", int(d.str.startswith("MMP14 >10x").sum()), "#00527D"),
        ("MMP14 3–10x", int((d == "MMP14 3-10x").sum()), "#56B4E9"),
        ("non-selective", int((d == "non-selective (<3x)").sum()), "0.55"),
        ("anti-target 3–10x", int((d == "anti-target 3-10x").sum()), "#E69F00"),
        ("anti-target >10x", int((d == "anti-target >10x").sum()), "#8C2D04"),
        ("not measured", int((d == "no anti-target data").sum()), "#c8c8c8"),
    ]
    y = np.arange(len(rows))[::-1]
    for (lab, v, col), yy in zip(rows, y):
        ax.plot([0, v], [yy, yy], color=col, lw=1.2, alpha=0.55,
                solid_capstyle="round", zorder=2)
        ax.scatter(v, yy, s=34, color=col, zorder=3)
        ax.text(v + 0.7, yy, "%d" % v, fontsize=6.6, va="center", color=col,
                fontweight="bold")

    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=6.0, linespacing=1.15)
    ax.set_xlim(0, 24)
    ax.set_xlabel("number of compounds (of 42)", labelpad=2)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.spines[["top", "right"]].set_visible(False)
    ax.axvline(0, color="0.3", lw=0.6)
    ax.text(0.40, 0.97, "0 of 42 clear 10x\nover every\nmeasured anti-target",
            transform=ax.transAxes, fontsize=6, ha="left", va="top",
            color="#8C2D04", linespacing=1.3)
    letter(ax, "c")


## ---------------------------------------------------------------- panel d
def mol_png(smiles, w=620, h=420):
    m = Chem.MolFromSmiles(smiles)
    d = rdMolDraw2D.MolDraw2DCairo(w, h)
    o = d.drawOptions()
    o.bondLineWidth = 2
    o.minFontSize = 15
    o.maxFontSize = 20
    o.padding = 0.06
    d.DrawMolecule(m)
    d.FinishDrawing()
    return plt.imread(io.BytesIO(d.GetDrawingText()))


def panel_d(ax):
    bins = np.arange(-5.0, 2.01, 0.25)
    ax.hist(AUD["min_delta"], bins=bins, color="#0072B2", edgecolor="white",
            linewidth=0.4, zorder=2)
    ax.axvline(0, color="0.55", lw=0.6, ls=(0, (2, 2)), zorder=1)
    ax.axvline(1.0, color="#D55E00", lw=0.9, zorder=3)
    ax.set_xlabel("ΔpIC50 = pIC50(MMP14) − pIC50(anti-target)", labelpad=2)
    ax.set_ylabel("molecules", labelpad=2)
    ax.set_xlim(-5.0, 2.1)
    ax.set_ylim(0, 74)
    med = float(AUD.min_delta.median())
    ax.annotate("median %+.2f" % med, xy=(med, 34), xytext=(-4.75, 64),
                fontsize=6.5, color="black", ha="left",
                arrowprops=dict(arrowstyle="-", lw=0.5, color="0.55"))
    ax.text(1.06, 71, "10×", fontsize=6.5, color="#D55E00", ha="left", va="top")
    win = AUD[AUD.min_delta >= 1.0]
    ax.scatter(win.min_delta, np.full(len(win), 2.0), s=14, color="#D55E00", zorder=5)
    ax.set_title("full 721-molecule set: 567 with ≥1 anti-target IC50",
                 loc="left", fontsize=6.5, pad=3)
    ax.text(0.985, 0.70, "4 of 567 clear 10×", transform=ax.transAxes,
            ha="right", fontsize=6, color="#D55E00")
    ax.spines[["top", "right"]].set_visible(False)
    letter(ax, "d", dx=-0.08, dy=1.08)


## ---------------------------------------------------------------- panel e
def panel_e(ax):
    r = SEL[SEL.chembl_id == "CHEMBL16520"].iloc[0]
    names = ["MMP2", "MMP9", "MMP13"]
    vals = [r.d_MMP2, r.d_MMP9, r.d_MMP13]
    y = [2, 1, 0]

    ax.axvline(0, color="0.3", lw=0.6)
    ax.axvspan(0.5, 1.0, color="#cfe0f2", alpha=0.45, lw=0, zorder=0)
    ax.text(0.75, 2.62, "3–10x", fontsize=6, ha="center", color="#00527D")
    ax.text(-0.75, 2.62, "3–10x", fontsize=6, ha="center", color="#8C2D04")

    for nm, v, yy in zip(names, vals, y):
        if pd.isna(v):
            ax.scatter(-1.52, yy, s=38, marker="x", color="0.45", lw=1.1, zorder=3)
            ax.text(-1.30, yy, "not measured", fontsize=6, va="center",
                    color="0.35", style="italic")
        else:
            ax.plot([0, v], [yy, yy], color="#00527D", lw=1.4,
                    solid_capstyle="round", zorder=2)
            ax.scatter(v, yy, s=34, color="#00527D", zorder=3)
            ax.text(v + 0.16, yy, "%+.2f  (%.1fx)" % (v, 10 ** v),
                    fontsize=6, va="center", color="#00527D")

    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=6.6)
    ax.set_xticks([-1, 0, 1])
    ax.set_xlim(-1.68, 2.62)
    ax.set_ylim(-1.48, 2.85)
    ax.set_xlabel("ΔpIC50 (MMP14 − anti-target)", labelpad=2)
    ax.spines[["top", "right"]].set_visible(False)

    ax.text(0.02, 0.012,
            "the only 3–10× call rests\non 2 of 3 anti-targets",
            transform=ax.transAxes, fontsize=6, color="0.25", va="bottom",
            linespacing=1.4, zorder=6,
            bbox=dict(boxstyle="round,pad=.15", fc="white", ec="none", alpha=.92))
    ax.set_title("CHEMBL16520 · pIC50 %.2f · MW %.0f"
                 % (r.pIC50_MMP14, r.mw), fontsize=5.6, loc="left", pad=3)
    letter(ax, "e")


## ---------------------------------------------------------------- panel f
def panel_f(ax):
    d = TSC.set_index("target")
    order = ["MMP13", "MMP2", "MMP9", "MMP14"]
    y = np.arange(len(order))[::-1]
    for yy, t in zip(y, order):
        r = d.loc[t]
        col = "#00527D" if t == "MMP14" else "#8fa8bb"
        ax.barh(yy + 0.17, r.pct_clear, height=0.30, color=col, zorder=2,
                label="all measured anti-targets" if t == order[0] else None)
        ax.barh(yy - 0.17, r.pct_clear_ge2, height=0.30, color="white",
                edgecolor=col, hatch="////", lw=0.7, zorder=2,
                label="≥2 measured anti-targets" if t == order[0] else None)
        ax.errorbar(r.pct_clear, yy + 0.17,
                    xerr=[[r.pct_clear - r.ci_low], [r.ci_high - r.pct_clear]],
                    fmt="none", ecolor="0.25", elinewidth=0.8, capsize=2, zorder=4)
        ax.errorbar(r.pct_clear_ge2, yy - 0.17,
                    xerr=[[r.pct_clear_ge2 - r.ci_low_ge2],
                          [r.ci_high_ge2 - r.pct_clear_ge2]],
                    fmt="none", ecolor="0.45", elinewidth=0.8, capsize=2, zorder=4)
        ax.text(max(r.ci_high, r.pct_clear_ge2) + 0.6, yy,
                "%d/%d (%.1f%%); ≥2: %d/%d" % (
                    r.n_clear, r.n_any, r.pct_clear, r.n_clear_ge2, r.n_ge2),
                fontsize=5.4, va="center", color="0.20")

    ax.set_yticks(y)
    ax.set_yticklabels(order, fontsize=6.8)
    ax.set_xlim(0, 36)
    ax.set_xlabel("molecules clearing a 10-fold window (%)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("same audit, each isoform as target (721-molecule set)\n"
                 "solid: all measured anti-targets; hatched: ≥2 measured anti-targets",
                 loc="left", fontsize=5.8, pad=3, linespacing=1.25)
    letter(ax, "f", dx=-0.085, dy=1.18)


## ---------------------------------------------------------------- panel g
def panel_g(ax):
    bins = np.arange(0.0, 5.26, 0.25)

    def frac(v):
        return np.ones(len(v)) / len(v)

    ax.hist(MMPA.d_delta_max.abs(), bins=bins, weights=frac(MMPA),
            color="#0072B2", alpha=0.35, edgecolor="#0072B2", lw=0.6,
            label="all pairs (n = 4,771)")
    doc = MMPA.loc[MMPA.same_doc, "d_delta_max"].abs()
    ax.hist(doc, bins=bins, weights=frac(doc), color="#D55E00", alpha=0.30,
            edgecolor="#D55E00", lw=0.6,
            label="same-document anti-target (n = 2,358)")
    ax.axvline(1.0, color="#D55E00", lw=0.8, ls=(0, (3, 2)))
    ax.axvline(2.0, color="0.35", lw=0.7, ls=(0, (1, 1.5)))
    ax.text(1.06, 0.955, "≥1 log: 36.1% / 25.7%", transform=ax.get_xaxis_transform(),
            fontsize=6.0, color="#D55E00", ha="left", va="top")
    ax.text(2.06, 0.80, "≥2 log: 6.7% / 3.8%", transform=ax.get_xaxis_transform(),
            fontsize=6.0, color="0.35", ha="left", va="top")
    ax.set_xlim(0.0, 5.2)
    ax.set_xlabel("|Δ(ΔpIC50)| between matched molecular pairs (log units)", labelpad=2)
    ax.set_ylabel("fraction of pairs per 0.25-log bin", labelpad=2)
    ax.set_title("matched molecular pairs: selectivity cliffs, all pairs vs same-document",
                 loc="left", fontsize=6.5, pad=3)
    ax.legend(frameon=False, loc="upper right", fontsize=5.8,
              handlelength=1.4, borderpad=0.1)
    ax.spines[["top", "right"]].set_visible(False)
    letter(ax, "g", dx=-0.070, dy=1.10)


## ---------------------------------------------------------------- assemble
fig = plt.figure(figsize=(7.2, 9.2))
gs = GridSpec(4, 3, figure=fig, height_ratios=[1.0, 1.05, 0.85, 0.85],
              width_ratios=[1.0, 1.0, 1.05],
              hspace=0.55, wspace=0.86,
              left=0.085, right=0.975, top=0.965, bottom=0.06)

panel_a(fig.add_subplot(gs[0, 0]))
panel_b(fig.add_subplot(gs[0, 1]))
panel_c(fig.add_subplot(gs[0, 2]))
ax_d = fig.add_subplot(gs[1, :2])
panel_d(ax_d)
panel_e(fig.add_subplot(gs[1, 2]))
panel_f(fig.add_subplot(gs[2, :]))
panel_g(fig.add_subplot(gs[3, :]))

fig.savefig(os.path.join(OUT, "fig3.pdf"))
fig.savefig(os.path.join(OUT, "fig3.png"), dpi=400)
print("wrote fig3.pdf / fig3.png")

specs = [("a", panel_a, (3.0, 2.9)), ("b", panel_b, (3.0, 2.9)),
         ("c", panel_c, (3.4, 2.9)), ("d", panel_d, (5.4, 3.1)),
         ("e", panel_e, (3.2, 2.9)), ("f", panel_f, (7.2, 2.3)),
         ("g", panel_g, (7.2, 2.5))]
for name, fn, (w, h) in specs:
    f, ax = plt.subplots(figsize=(w, h))
    fn(ax)
    if name == "d":
        f.subplots_adjust(left=0.10, right=0.985, top=0.90, bottom=0.20)
    elif name == "a":
        f.subplots_adjust(left=0.06, right=0.98, top=0.93, bottom=0.35)
    elif name == "b":
        f.subplots_adjust(left=0.09, right=0.88, top=0.93, bottom=0.20)
    elif name == "c":
        f.subplots_adjust(left=0.30, right=0.97, top=0.93, bottom=0.17)
    elif name == "f":
        f.subplots_adjust(left=0.08, right=0.985, top=0.85, bottom=0.30)
    elif name == "g":
        f.subplots_adjust(left=0.075, right=0.985, top=0.88, bottom=0.24)
    else:
        f.subplots_adjust(left=0.21, right=0.97, top=0.93, bottom=0.17)
    f.savefig(os.path.join(OUT, "fig3_panel%s.pdf" % name))
    f.savefig(os.path.join(OUT, "fig3_panel%s.png" % name), dpi=400)
    plt.close(f)
print("wrote 7 individual panels")

print("\nnumbers for the legend:")
print("  counts:", SEL.selectivity.value_counts().to_dict())
print("  delta medians: MMP2 %.2f | MMP9 %.2f | MMP13 %.2f"
      % (SEL.d_MMP2.median(), SEL.d_MMP9.median(), SEL.d_MMP13.median()))
print("  worst three:", SEL.nsmallest(3, "min_delta")[["chembl_id", "min_delta"]]
      .to_dict("records"))
