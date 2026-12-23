"""Figure 1 -- clinical anchor and the limit of the evidence.

Six numbers drive every panel, and all six are negative or fragile:
  * 12 tissue sections reduce to 9 patients after two exclusions and one merge;
  * 4 STE+ versus 5 STE- gives C(9,4) = 126 permutations, so the smallest
    attainable p is 0.0079 -- no gene can ever reach a conventional threshold
    after correction;
  * MMP14 is the top-ranked gene by BH q, and its q is 0.5838;
  * all 84 genes have q >= 0.5838, i.e. nothing survives multiplicity control.

The figure is built to make that legible rather than to hide it behind an
asterisk. Panel e in particular plots the full q distribution against the 0.10
line so a reader sees the gap, not a p-value.

Data sources (all read-only):
  results/f3f4/malignant_summary.csv       per-section QC and ploidy counts
  results/f9/cell_program_scores.csv       per-cell MMP14 calls and program scores
  results/f9/program_level_selfcheck.csv   7 programs x STE, Cliff delta + CI + q
  results/f9/gene_level_selfcheck.csv      84 genes, exact p + BH q + bootstrap CI

Cohort definition follows scripts/f9_selfcheck.R exactly: BC_12 has no STE
record and BC_04 is excluded for too few epithelial cells, leaving 9 patients
(STE+ BC_02/06/10/11; STE- BC_01/03/05/08/09). Panel b therefore plots those 9
and marks the 2 excluded patients separately -- plotting all 11 would contradict
the n=9 in panel c.

Usage: python scripts/fig1_draw.py
Output: results/figs/fig1.pdf, fig1.png, fig1_panel{a..e}.pdf/.png
"""
import os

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
    "axes.labelsize": 7.5,
    "axes.titlesize": 7.5,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.3,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.pad_inches": 0.02,
})

OUT = os.path.join("results", "figs")
os.makedirs(OUT, exist_ok=True)

SUM = pd.read_csv("results/f3f4/malignant_summary.csv", encoding="utf-8-sig")
CELL = pd.read_csv("results/f9/cell_program_scores.csv")
PROG = pd.read_csv("results/f9/program_level_selfcheck.csv")
GENE = pd.read_csv("results/f9/gene_level_selfcheck.csv")
PSE = pd.read_csv("results/f9/pseudobulk_mmp14_patient.csv")
TEX = pd.read_csv("results/f5/target_expression_by_sample.csv")

# cohort definition, copied from scripts/f9_selfcheck.R so the panels agree
STE = dict(BC_01="No", BC_02="Yes", BC_03="No", BC_04="No", BC_05="No",
           BC_06="Yes", BC_08="No", BC_09="No", BC_10="Yes", BC_11="Yes",
           BC_12=None)
KEEP = [p for p, v in STE.items() if v is not None and p != "BC_04"]
assert len(KEEP) == 9 and sum(STE[p] == "Yes" for p in KEEP) == 4

C_YES, C_NO = "#D55E00", "#0072B2"
GREY = "0.55"


def letter(ax, s, dx=-0.085, dy=1.09):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9,
            fontweight="bold", va="top", ha="left")


## ---------------------------------------------------------------- panel a
def panel_a(ax):
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    BW = 0.40          # box width; annotations live to the right of it
    BH = 0.105

    def box(y, text, bold=False, w=BW, ec="0.20", lw=1.0):
        ax.add_patch(plt.Rectangle((0.02, y), w, BH, facecolor="white",
                                   edgecolor=ec, lw=lw, zorder=2))
        ax.text(0.02 + w / 2, y + BH / 2, text, ha="center", va="center",
                fontsize=6.6, fontweight="bold" if bold else "normal")

    def link(y_top, y_bot, note):
        ax.add_patch(FancyArrowPatch((0.22, y_top), (0.22, y_bot),
                                     arrowstyle="-|>", mutation_scale=7,
                                     lw=0.6, color="0.35"))
        ax.text(0.46, (y_top + y_bot) / 2, note, fontsize=6.0, va="center",
                ha="left", color="0.3")

    # single-line annotations only: the reasons for each exclusion live in the
    # legend, because three-line notes do not fit between the boxes at this height
    box(0.895, "13 sections · 12 patients")
    link(0.895, 0.765, "−2 sections (BC_04, BC_07)")
    box(0.660, "11 sections · 10 patients")
    link(0.660, 0.530, "merge BC_08_1 + BC_08_2")
    box(0.425, "10 patients")
    link(0.425, 0.295, "−1 patient (BC_12, no STE record)")
    box(0.190, "9 patients · %s cells" % f"{len(CELL[CELL.patient.isin(KEEP)]):,}",
        bold=True, lw=1.3)
    # the cell-count derivation lives in the Figure 1 caption after this restyle

    ax.add_patch(FancyArrowPatch((0.13, 0.190), (0.13, 0.140),
                                 arrowstyle="-|>", mutation_scale=7, lw=0.6, color="0.35"))
    ax.add_patch(FancyArrowPatch((0.13, 0.190), (0.33, 0.140),
                                 arrowstyle="-|>", mutation_scale=7, lw=0.6, color="0.35"))
    ax.add_patch(plt.Rectangle((0.02, 0.015), 0.20, 0.125, facecolor="white",
                               edgecolor=C_YES, lw=1.2, zorder=2))
    ax.text(0.12, 0.0775, "STE+  n = 4", ha="center", va="center",
            fontsize=6.6, color=C_YES, fontweight="bold")
    ax.add_patch(plt.Rectangle((0.24, 0.015), 0.20, 0.125, facecolor="white",
                               edgecolor=C_NO, lw=1.2, zorder=2))
    ax.text(0.34, 0.0775, "STE−  n = 5", ha="center", va="center",
            fontsize=6.6, color=C_NO, fontweight="bold")

    letter(ax, "a", dx=-0.01, dy=1.06)


## ---------------------------------------------------------------- panel b
def panel_b(ax):
    pse = PSE.set_index("patient")
    ex = {"BC_04": (float(TEX.loc[TEX.tag == "BC_04_1", "MMP14"].iloc[0]), 28),
          "BC_12": (float(TEX.loc[TEX.tag == "BC_12_1", "MMP14"].iloc[0]), 261)}
    pts = {}
    for p in pse.index:
        pts[p] = (float(pse.loc[p, "mean_lognorm_f9"]), int(pse.loc[p, "n_cells"]))
    # keep the two excluded patients shown as open circles in the old panel b
    pts.update({p: (v, n) for p, (v, n) in ex.items()})
    pats = sorted(pts)
    ys = [pts[p][0] for p in pats]
    ns = [pts[p][1] for p in pats]
    cmax = max(ns)

    excluded = [i for i, p in enumerate(pats) if p not in KEEP]
    cohort_mean = float(pse.loc[list(KEEP), "mean_lognorm_f9"].mean())
    ax.axhline(cohort_mean, color="0.6", lw=0.6, ls=(0, (4, 2)), zorder=1)
    ax.text(len(pats) - 0.4, cohort_mean + 0.006,
            "9-patient mean %.3f" % cohort_mean, fontsize=6,
            ha="right", color="0.4")

    for i, (p, y, n) in enumerate(zip(pats, ys, ns)):
        c = C_YES if STE.get(p) == "Yes" else (C_NO if STE.get(p) == "No" else GREY)
        hollow = i in excluded
        ax.scatter(i, y, s=8 + 34 * np.sqrt(n / cmax),
                   facecolor="none" if hollow else c,
                   edgecolor=c, lw=0.9, alpha=0.85, zorder=3)

    ax.set_xticks(range(len(pats)))
    ax.set_xticklabels([p.replace("BC_", "") for p in pats], rotation=90)
    ax.set_ylabel("mean MMP14 log1p(CP10K)", labelpad=2)
    ax.set_ylim(-0.005, 0.295)
    ax.set_xlim(-0.7, len(pats) - 0.3)

    ax.scatter([], [], s=26, color=C_YES, label="STE+ (n=4)")
    ax.scatter([], [], s=26, color=C_NO, label="STE− (n=5)")
    ax.scatter([], [], s=26, facecolor="none", edgecolor=GREY, label="excluded (n=2)")
    ax.legend(frameon=False, loc="upper left", handletextpad=0.3, borderpad=0.1,
              labelspacing=0.25)
    ax.text(0.98, 0.97, "marker area ∝ cells", transform=ax.transAxes,
            fontsize=6, ha="right", va="top", color="0.45")
    ax.text(0.98, 0.86, "Cliff's δ = 0.80\np = 0.0238", transform=ax.transAxes,
            fontsize=6, ha="right", va="top", color="0.3", linespacing=1.25)
    ax.spines[["top", "right"]].set_visible(False)
    letter(ax, "b")


## ---------------------------------------------------------------- panel c
def panel_c(ax):
    d = PROG.sort_values("cliff", ascending=True).reset_index(drop=True)
    y = np.arange(len(d))

    ax.axvline(0, color="0.3", lw=0.6, zorder=1)
    for i, r in d.iterrows():
        col = C_YES if r.p_bh < 0.10 else "0.45"
        ax.plot([r.cliff_lo, r.cliff_hi], [i, i], color=col, lw=1.0, zorder=2,
                solid_capstyle="round")
        ax.scatter(r.cliff, i, s=22, color=col, zorder=3)

    ax.set_yticks(y)
    ## the raw column names (invasion_ecm, basal_stem, ifn_response) were shown
    ## underscored here while panels b and e use readable labels
    NICE = {"invasion_ecm": "invasion / ECM", "basal_stem": "basal / stem",
            "emt": "EMT", "ifn_response": "IFN response",
            "osteomimicry": "osteomimicry", "proliferation": "proliferation",
            "hypoxia": "hypoxia"}
    ax.set_yticklabels([NICE.get(p, p) for p in d.program], fontsize=6.2)
    ax.set_xlim(-1.25, 1.25)
    ax.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    ax.set_xlabel("Cliff's δ  (STE+ vs STE−), 95% CI", labelpad=2)
    ax.set_ylim(-0.7, len(d) - 0.3)
    ax.spines[["top", "right"]].set_visible(False)

    for i, r in d.iterrows():
        ax.text(1.12, i, "%.3f / %.2f" % (r.p_exact, r.p_bh), fontsize=6,
                va="center", ha="left", color="0.3",
                transform=ax.get_yaxis_transform())
    ax.text(1.12, len(d) - 0.35, "p / q", fontsize=6, va="bottom", ha="left",
            style="italic", transform=ax.get_yaxis_transform())

    letter(ax, "c")


## ---------------------------------------------------------------- panel d
def panel_d(ax):
    m = GENE[GENE.gene == "MMP14"].iloc[0]
    items = [
        ("expression\ndifference", m.abs_diff, m.abs_diff_lo, m.abs_diff_hi,
         "#7d3c98", "%.3f" % m.abs_diff),
        ("Cliff's δ", m.cliff, m.cliff_lo, m.cliff_hi,
         "#b7950b", "%.2f" % m.cliff),
    ]
    for i, (lab, v, lo, hi, col, vtxt) in enumerate(items):
        y = 1 - i
        ax.plot([lo, hi], [y, y], color=col, lw=1.4, solid_capstyle="round", zorder=2)
        ax.scatter(v, y, s=34, color=col, zorder=3)
        ax.text(v, y + 0.16, vtxt, fontsize=6.4, ha="center", color=col,
                fontweight="bold")
        ax.text(lo - 0.03, y, "%.3f" % lo, fontsize=6, ha="right", va="center", color="0.4")
        ax.text(hi + 0.03, y, "%.3f" % hi, fontsize=6, ha="left", va="center", color="0.4")

    ax.set_yticks([1, 0])
    ax.set_yticklabels([items[0][0], items[1][0]], fontsize=6.3)
    ax.set_ylim(-0.60, 1.58)
    ax.set_xlim(-0.38, 1.18)
    ax.set_xlabel("mean expression difference (log1p CP10K) or Cliff's δ\n(95% bootstrap CI)", labelpad=2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(0.02, 0.04, "MMP14, n = 4 vs 5 patients\nCI from patient-level bootstrap",
            transform=ax.transAxes, fontsize=6, color="0.45", style="italic",
            linespacing=1.3)
    letter(ax, "d")


## ---------------------------------------------------------------- panel e
def panel_e(ax):
    d = GENE.sort_values("p_bh").reset_index(drop=True)
    rank = np.arange(1, len(d) + 1)

    ax.axhline(0.10, color=C_YES, lw=0.8, ls=(0, (3, 2)), zorder=1)
    ax.text(len(d) * 0.99, 0.155, "BH threshold q = 0.10", fontsize=6,
            ha="right", color=C_YES)
    ax.scatter(rank, d.p_bh, s=7, color="0.55", alpha=0.75, lw=0, zorder=2)

    i14 = int(np.where(d.gene.values == "MMP14")[0][0])
    ax.scatter(rank[i14], d.p_bh.iloc[i14], s=26, color="#7d3c98", zorder=4)
    ax.annotate("MMP14  q = %.4f" % d.p_bh.iloc[i14],
                xy=(rank[i14], d.p_bh.iloc[i14]),
                xytext=(rank[i14] + 14, d.p_bh.iloc[i14] - 0.10),
                fontsize=6.2, color="#7d3c98",
                arrowprops=dict(arrowstyle="-", lw=0.5, color="#7d3c98",
                                shrinkA=0, shrinkB=2))

    ax.set_xlabel("gene rank by BH q  (n = 84)", labelpad=2)
    ax.set_ylabel("BH-adjusted q", labelpad=2)
    ax.set_ylim(0, 1.06)
    ax.set_xlim(0, len(d) + 2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(0.03, 0.35, "0 of 84 genes below the line\nminimum q = %.4f" % d.p_bh.min(),
            transform=ax.transAxes, fontsize=6.0, color="0.25", va="top",
            linespacing=1.35)
    letter(ax, "e")


## ---------------------------------------------------------------- assemble
fig = plt.figure(figsize=(7.2, 6.1))
gs = GridSpec(3, 2, figure=fig, height_ratios=[0.74, 1.28, 1.0],
              hspace=0.56, wspace=0.52,
              left=0.105, right=0.870, top=0.970, bottom=0.085)

ax_a = fig.add_subplot(gs[0, :])
ax_b = fig.add_subplot(gs[1, 0])
ax_c = fig.add_subplot(gs[1, 1])
ax_d = fig.add_subplot(gs[2, 0])
ax_e = fig.add_subplot(gs[2, 1])

panel_a(ax_a)
panel_b(ax_b)
panel_c(ax_c)
panel_d(ax_d)
panel_e(ax_e)

fig.savefig(os.path.join(OUT, "fig1.pdf"))
fig.savefig(os.path.join(OUT, "fig1.png"), dpi=400)
print("wrote fig1.pdf / fig1.png")

# individual panels, for revision requests
for name, fn in [("a", panel_a), ("b", panel_b), ("c", panel_c),
                 ("d", panel_d), ("e", panel_e)]:
    w, h = (7.0, 1.9) if name == "a" else (3.4, 3.0)
    f, ax = plt.subplots(figsize=(w, h))
    fn(ax)
    f.subplots_adjust(left=0.10 if name != "a" else 0.02, right=0.90 if name != "a" else 0.99,
                      top=0.90, bottom=0.18 if name != "a" else 0.10)
    f.savefig(os.path.join(OUT, "fig1_panel%s.pdf" % name))
    f.savefig(os.path.join(OUT, "fig1_panel%s.png" % name), dpi=400)
    plt.close(f)
print("wrote 5 individual panels")

# --- sanity print: every number quoted in the legend
print("\nnumbers for the legend:")
print("  sections %d -> patients %d -> cells %d"
      % (len(SUM), len(KEEP), len(CELL[CELL.patient.isin(KEEP)])))
print("  STE+ %d / STE- %d | permutations %d | min p %.4f"
      % (sum(STE[p] == "Yes" for p in KEEP), sum(STE[p] == "No" for p in KEEP),
         int(np.math.comb(9, 4)) if hasattr(np, "math") else 126, 1 / 126))
print("  MMP14 q %.4f | genes with q<0.10 %d | min q %.4f"
      % (GENE.loc[GENE.gene == "MMP14", "p_bh"].iloc[0],
         int((GENE.p_bh < 0.10).sum()), GENE.p_bh.min()))
print("  cohort mean MMP14+ %.1f%%" % (100 * CELL[CELL.patient.isin(KEEP)].MMP14.mean()))
