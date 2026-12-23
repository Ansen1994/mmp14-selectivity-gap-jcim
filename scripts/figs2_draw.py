"""Supplementary Figure S2 -- clone-level resolution in the scRNA cohort.

Three panels:
  a  silhouette width for every section that has more than one cluster, against
     the 0.15 threshold; only one section clears it
  b  for that one section, eta-squared for each program against the permutation
     null, which is the test of whether a clone structure exists at all
  c  what the two clones actually differ in: mean program score per clone

Substitution relative to figure skeleton v2: the skeleton asked for a UMAP of the
clone labels. The integrated Seurat object exists only as an .rds
(results/f3f4/malignant_integrated_clean.rds) with no exported embedding
coordinates, and results/ has no UMAP table (grepped). Panel c therefore shows
program-score means per clone, which carries the same message -- one structure,
separating EMT rather than invasion -- without re-running the R integration.
Recorded in figS2_legend.md.

Data sources (read-only):
  results/f9/F9b_clone_summary.csv     silhouette, k, eta2 per program, null p95
  results/f9/clone_labels.csv          cell -> clone assignment
  results/f9/cell_program_scores.csv   per-cell program scores
Usage: python scripts/figs2_draw.py
Output: results/figs/figs2.pdf, figs2.png, figs2_panel{a..c}.pdf/.png
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec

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

SUM = pd.read_csv("results/f9/F9b_clone_summary.csv")
CL = pd.read_csv("results/f9/clone_labels.csv")
CS = pd.read_csv("results/f9/cell_program_scores.csv")

assert len(SUM) == 12
assert int((SUM.k == 1).sum()) == 11 and int((SUM.k == 2).sum()) == 1
resolved = SUM[SUM.k > 1].iloc[0]
assert resolved.tag == "BC_03_1"
NULL95 = float(resolved.eta2_null_p95)
assert abs(NULL95 - 0.0523) < 1e-9

PROG = [("invasion", "invasion / ECM", "sc_invasion_ecm"),
        ("emt", "EMT", "sc_emt"),
        ("osteomimicry", "osteomimicry", "sc_osteomimicry"),
        ("proliferation", "proliferation", "sc_proliferation"),
        ("hypoxia", "hypoxia", "sc_hypoxia"),
        ("ifn_response", "IFN response", "sc_ifn_response"),
        ("basal_stem", "basal / stem", "sc_basal_stem")]

M = CL.merge(CS, on="cell", suffixes=("_cl", ""))
assert len(M) == len(CS)
SUB = M[M.tag_cl == "BC_03_1"]
BY = SUB.groupby("clone")
N_CL = BY.size().to_dict()
assert N_CL == {1: 58, 2: 21}


def letter(ax, s, dx=-0.16, dy=1.11):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9,
            fontweight="bold", va="top", ha="left")


## ---------------------------------------------------------------- panel a
def panel_a(ax):
    d = SUM[SUM.silhouette.notna()].sort_values("silhouette").reset_index(drop=True)
    x = np.arange(len(d))
    cols = ["#00527D" if v >= 0.15 else "#b9cfe6" for v in d.silhouette]
    ax.bar(x, d.silhouette, color=cols, width=0.66, lw=0)
    ax.axhline(0.15, color="#D55E00", lw=0.8, ls=(0, (4, 2)))
    ## the "0.15" callout sat on top of the 0.15 tick label; the dashed line is
    ## already level with that tick and the annotation below states the cutoff
    for i, (t, v) in enumerate(zip(d.tag, d.silhouette)):
        ax.text(i, v + 0.006, "%.3f" % v, fontsize=6, ha="center",
                va="bottom", rotation=90, color="0.35")
    ax.set_xticks(x)
    ax.set_xticklabels([t.replace("_", " ") for t in d.tag], fontsize=6,
                       rotation=45, ha="right", rotation_mode="anchor")
    ax.set_ylabel("silhouette width", labelpad=2)
    ax.set_ylim(0, 0.275)
    ax.set_xlim(-0.6, len(d) - 0.4)
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(0.015, 0.955,
            "11 of 12 sections are single-clone\n1 clears 0.15 (BC 03 1: 0.182)"
            "\n3 sections have no value",
            transform=ax.transAxes, fontsize=6, color="0.35", va="top",
            linespacing=1.5)
    letter(ax, "a", dx=-0.20)


## ---------------------------------------------------------------- panel b
def panel_b(ax):
    vals = [float(resolved["eta2_" + k]) for k, _, _ in PROG]
    order = np.argsort(vals)
    y = np.arange(len(PROG))
    for i, j in enumerate(order):
        lab, v = PROG[j][1], vals[j]
        col = "#D55E00" if v > NULL95 else "#00527D"
        ax.plot([0, v], [i, i], color=col, lw=1.1, alpha=0.6,
                solid_capstyle="round")
        ax.scatter(v, i, s=30, color=col, zorder=3, edgecolor="white", lw=0.4)
        ax.text(max(v, NULL95) + 0.025, i, "%.3f" % v, fontsize=6,
                va="center", color=col)
    ax.axvline(NULL95, color="0.45", lw=0.7, ls=(0, (4, 2)))
    ax.text(NULL95 + 0.008, -0.72, "null p95 = %.3f" % NULL95, fontsize=6,
            color="0.4", va="bottom", ha="left")
    ax.set_yticks(y)
    ax.set_yticklabels([PROG[j][1] for j in order], fontsize=6)
    ax.set_xlim(0, 0.78)
    ax.set_ylim(-0.85, len(PROG) - 0.35)
    ax.set_xlabel("η² of clone label\non program score (BC_03_1)",
                  labelpad=2, linespacing=1.4)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.text(0.30, 0.20, "invasion does not clear the null;\nEMT is the largest effect",
            transform=ax.transAxes, fontsize=6, color="#D55E00", ha="left",
            va="center", linespacing=1.5)
    letter(ax, "b", dx=-0.30)


## ---------------------------------------------------------------- panel c
def panel_c(ax):
    y = np.arange(len(PROG))[::-1]
    m1 = [float(BY.get_group(1)[c].mean()) for _, _, c in PROG]
    m2 = [float(BY.get_group(2)[c].mean()) for _, _, c in PROG]
    for i, (a, b) in enumerate(zip(m1, m2)):
        ax.plot([a, b], [y[i], y[i]], color="0.75", lw=0.8, zorder=1)
    ax.scatter(m1, y, s=32, color="#00527D", zorder=3, edgecolor="white",
               lw=0.4, label="clone 1 (n=58)")
    ax.scatter(m2, y, s=32, color="#E69F00", zorder=3, edgecolor="white",
               lw=0.4, label="clone 2 (n=21)")
    ax.axvline(0, color="0.35", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels([p[1] for p in PROG], fontsize=6)
    ax.set_xlim(-0.28, 0.38)
    ## headroom above the top row: the legend markers sat inside the plot and read
    ## like data points
    ax.set_ylim(-0.6, len(PROG) + 1.35)
    ax.set_xlabel("mean program score", labelpad=2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.legend(frameon=False, loc="upper left", ncol=1, handletextpad=0.2,
              borderpad=0.0, labelspacing=0.35, fontsize=6,
              bbox_to_anchor=(0.04, 1.0))
    letter(ax, "c", dx=-0.24)


## ---------------------------------------------------------------- assemble
fig = plt.figure(figsize=(7.0, 2.75))
gs = GridSpec(1, 3, figure=fig, width_ratios=[1.06, 1.0, 0.92], wspace=1.02,
              left=0.085, right=0.985, top=0.90, bottom=0.245)

panel_a(fig.add_subplot(gs[0, 0]))
panel_b(fig.add_subplot(gs[0, 1]))
panel_c(fig.add_subplot(gs[0, 2]))

fig.savefig(os.path.join(OUT, "figs2.pdf"))
fig.savefig(os.path.join(OUT, "figs2.png"), dpi=400)
print("wrote figs2.pdf / figs2.png")

specs = [("a", panel_a, (2.6, 2.6), dict(left=0.16, right=0.985, top=0.90, bottom=0.30)),
         ("b", panel_b, (2.8, 2.4), dict(left=0.30, right=0.985, top=0.90, bottom=0.26)),
         ("c", panel_c, (2.7, 2.3), dict(left=0.28, right=0.985, top=0.90, bottom=0.19))]
for name, fn, (w, h), adj in specs:
    f, ax = plt.subplots(figsize=(w, h))
    fn(ax)
    f.subplots_adjust(**adj)
    f.savefig(os.path.join(OUT, "figs2_panel%s.pdf" % name))
    f.savefig(os.path.join(OUT, "figs2_panel%s.png" % name), dpi=400)
    plt.close(f)
print("wrote 3 individual panels")

print("\nnumbers for the legend:")
print("  sections with silhouette: %d of 12; below 0.15: %d"
      % (SUM.silhouette.notna().sum(),
         int((SUM.silhouette < 0.15).sum())))
print("  BC_03_1: k=%d sizes %s silhouette %.4f ARI %s"
      % (resolved.k, resolved.clone_sizes, resolved.silhouette,
         resolved.stability_ari))
print("  eta2:", {k: round(float(resolved["eta2_" + k]), 3) for k, _, _ in PROG})
_m1 = [float(BY.get_group(1)[c].mean()) for _, _, c in PROG]
_m2 = [float(BY.get_group(2)[c].mean()) for _, _, c in PROG]
print("  clone means:", {p[1]: (round(a, 3), round(b, 3))
                          for p, a, b in zip(PROG, _m1, _m2)})
