"""Figure 6 -- synthesis: how far MMP14 is from a usable target.

Three panels, no new analysis:
  a  the decision map. x = expression evidence in malignant cells, y = number of
     shortlisted compounds that clear a 10-fold window. MMP14 sits in the
     "dependency, no chemical tool" quadrant, and the arrow shows what one
     selective compound would change.
  b  the six candidates on four auditable dimensions. MMP14 is not exceptional
     on any of them, and the selectivity audit exists for MMP14 only.
  c  the minimum dataset that would upgrade the candidate. Four of five items
     are absent; the fifth is the genetic control this paper proposes to run.

Data sources (read-only):
  results/f5/target_gene_stats.csv        STE Cliff delta per candidate gene
  results/f5/druggability.csv             ChEMBL potency records, PDB coverage
  results/f5/druggability_extra.csv       same for MMP14 / MMP13 / MMP2
  results/f5/literature_crowding.csv      PubMed counts (MMP14 missing -> see below)
  results/f6/selectivity_matrix.csv       42-compound selectivity audit
  results/f5/F5_target_decision.md        MMP14 literature counts 172 / 3 / 4
Usage: python scripts/fig6_draw.py
Output: results/figs/fig6.pdf, fig6.png, fig6_panel{a..c}.pdf/.png
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.gridspec import GridSpec

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 7,
    "axes.linewidth": 0.6,
    "axes.labelsize": 7.2,
    "axes.titlesize": 7.2,
    "xtick.labelsize": 6.4,
    "ytick.labelsize": 6.6,
    "legend.fontsize": 6.0,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.pad_inches": 0.02,
})

OUT = os.path.join("results", "figs")
os.makedirs(OUT, exist_ok=True)

STATS = pd.read_csv("results/f5/target_gene_stats.csv")
DRUG = pd.concat([pd.read_csv("results/f5/druggability.csv"),
                  pd.read_csv("results/f5/druggability_extra.csv")],
                 ignore_index=True).drop_duplicates("gene", keep="first")
CROWD = pd.read_csv("results/f5/literature_crowding.csv")
SEL = pd.read_csv("results/f6/selectivity_matrix.csv")

assert len(SEL) == 42
assert (SEL.selectivity == "MMP14 >10x (all)").sum() == 0

CAND = ["MMP14", "MMP13", "MMP9", "PLAUR", "CTSB", "CTSS"]

# MMP14 and MMP13 are absent from literature_crowding.csv; their counts are
# stated in results/f5/F5_target_decision.md section 5 (MMP14: breast 172 /
# bone mets 3 / cortical invasion 4; MMP13: bone mets 27). MMP14 was retained
# partly because 3 < 27 on the bone-metastasis query.
CROWD_MMP14 = {"breast": 172, "bone_mets": 3, "cortical": 4}
CROWD_MISSING = {"MMP14": 3, "MMP13": 27}


def bone_papers(gene):
    if gene in CROWD_MISSING:
        return CROWD_MISSING[gene]
    return int(CROWD.loc[CROWD.gene == gene, "bone_mets"].iloc[0])

CMAP = LinearSegmentedColormap.from_list(
    "ev", ["#ffffff", "#e7eef7", "#b9cfe6", "#6b9cc6", "#00527D"])


def letter(ax, s, dx=-0.16, dy=1.10):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9,
            fontweight="bold", va="top", ha="left")


## ---------------------------------------------------------------- panel a
def panel_a(ax):
    """A quadrant map with exactly one occupant -- which is the point.

    Only MMP14 has both coordinates measured: its expression contrast in
    malignant cells (Cliff delta) and the result of the 10x selectivity audit
    over all 42 shortlisted compounds. No other candidate has been audited, so
    plotting them here would invent a y coordinate.
    """
    d_mmp14 = float(STATS.loc[STATS.gene == "MMP14", "cliff_raw"].iloc[0])
    assert abs(d_mmp14 - 0.8) < 1e-9
    n_clear = int((SEL.selectivity == "MMP14 >10x (all)").sum())
    assert n_clear == 0

    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    XS, YS = 0.56, 0.55

    ax.add_patch(plt.Rectangle((XS, YS), 1 - XS, 1 - YS,
                               facecolor="#f6faf7", edgecolor="none"))
    ax.add_patch(plt.Rectangle((XS, 0.05), 1 - XS, YS - 0.05,
                               facecolor="#fdf2ee", edgecolor="none"))
    ax.plot([XS, XS], [0.05, 0.99], color="0.6", lw=0.6, ls=(0, (4, 2)))
    ax.plot([0.05, 0.99], [YS, YS], color="0.6", lw=0.6, ls=(0, (4, 2)))

    ax.annotate("", xy=(1.0, 0.05), xytext=(0.05, 0.05),
                arrowprops=dict(arrowstyle="-|>", lw=0.8, color="0.35"))
    ax.annotate("", xy=(0.05, 1.0), xytext=(0.05, 0.05),
                arrowprops=dict(arrowstyle="-|>", lw=0.8, color="0.35"))
    ax.text(0.52, 0.005, "expression evidence in malignant cells (Cliff δ)",
            fontsize=6, ha="center", va="top", color="0.25")
    ax.text(0.015, 0.52, "chemical selectivity", fontsize=6, rotation=90,
            ha="center", va="center", color="0.25")

    ax.text(0.095, 0.97, "chemistry,\nno target evidence", fontsize=6,
            ha="left", va="top", color="0.5", linespacing=1.45)
    ax.text(0.985, 0.97, "target + tool\nintervention\ntestable", fontsize=6,
            ha="right", va="top", color="0.5", linespacing=1.45)
    ax.text(0.095, 0.10, "neither", fontsize=6, ha="left", va="bottom",
            color="0.5")

    ax.text(XS + 0.03, 0.51, "MMP14", fontsize=8.0, fontweight="bold",
            color="#8C2D04", ha="left", va="top")
    ax.text(XS + 0.03, 0.44,
            "δ %+.2f\n0.60 myeloid-adj.\n0 of 42 clear a 10× window\n"
            "→ attribution must be genetic" % d_mmp14,
            fontsize=6, color="#8C2D04", ha="left", va="top",
            linespacing=1.6)
    letter(ax, "a", dx=-0.06, dy=1.02)


## ---------------------------------------------------------------- panel b
def panel_b(ax):
    """Six candidates on four auditable dimensions, raw values printed.

    Cell colour is the rank within each row, because the rows are on
    incomparable scales (a Cliff delta, a record count, a structure count and a
    publication count). A single shared scale would imply a comparison across
    dimensions that the data cannot support.
    """
    deltas, ic50, lig, crowd = [], [], [], []
    for g in CAND:
        s = STATS[STATS.gene == g].iloc[0]
        d = DRUG[DRUG.gene == g].iloc[0]
        deltas.append(float(s.cliff_raw))
        ic50.append(float(d.n_IC50))
        lig.append(float(d.n_pdb_druglike_ligand))
        crowd.append(float(bone_papers(g)))

    raw = [["%+.2f" % v for v in deltas],
           ["{:,}".format(int(v)) for v in ic50],
           ["%d" % int(v) for v in lig],
           ["%d" % int(v) for v in crowd]]
    rows = [np.array(deltas), np.log10(np.maximum(ic50, 1.0)),
            np.array(lig), np.log10(np.maximum(crowd, 1.0))]

    Z = np.vstack([(r - r.min()) / (r.max() - r.min()) if r.max() > r.min()
                   else np.zeros_like(r) for r in rows])
    im = ax.imshow(Z, aspect="auto", cmap=CMAP, vmin=0.0, vmax=1.0)

    ax.set_yticks(range(4))
    ax.set_yticklabels(["STE enrichment\n(Cliff δ)",
                        "potency records\n(ChEMBL IC50)",
                        "structures with a\ndrug-like ligand",
                        "bone-metastasis\npapers"],
                       fontsize=6, linespacing=1.35)
    for i in range(4):
        for j in range(len(CAND)):
            ax.text(j, i, raw[i][j], fontsize=6, ha="center", va="center",
                    color="white" if Z[i, j] > 0.60 else "0.15")

    ax.set_xlim(-0.5, len(CAND) - 0.5)
    ax.set_xticks(range(len(CAND)))
    ax.set_xticklabels(CAND, fontsize=6.0, rotation=34, ha="right",
                       rotation_mode="anchor")
    ax.tick_params(axis="both", length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.text(0.0, 1.035,
            "color = rank within row · 10× audit run for MMP14 only (0 of 42)",
            transform=ax.transAxes, fontsize=6, color="0.4", ha="left")
    letter(ax, "b", dx=-0.58, dy=1.14)


## ---------------------------------------------------------------- panel c
def panel_c(ax):
    """A five-column scorecard, read left to right."""
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    ax.text(0.028, 1.0, "minimum dataset for a target claim", fontsize=6.6,
            fontweight="bold", va="top", color="0.1")

    cols = [
        ("✗", "#8C2D04", "selectivity\n≥10× off-targets",
         "0 of 42 compounds\nbest ΔpIC50 +0.59\nMMP13 unmeasured"),
        ("✗", "#8C2D04", "cellular potency\n<100 nM",
         "no cell-based IC50\nin the set — all\nenzyme assays"),
        ("○", "#B07A12", "genetic\ndependency\n+ rescue",
         "within declared\ncapability:\nsiRNA, WB, IF"),
        ("✗", "#8C2D04", "in vivo bone-\nmetastasis efficacy",
         "no animal work;\noutside the declared\nscope"),
        ("✗", "#8C2D04", "gene-level clinical\nassociation",
         "program-level only\nMMP14 HR 1.13\np = 0.46"),
    ]
    status = {"✗": "ABSENT", "○": "FEASIBLE", "✓": "PRESENT"}
    n = len(cols)
    w = 1.0 / n
    y0, y1 = 0.02, 0.855
    for i, (mark, col, title, note) in enumerate(cols):
        x = i * w
        if i:
            ax.plot([x, x], [0.10, 0.80], color="0.88", lw=0.5)
        ax.text(x + 0.022, 0.795, mark, fontsize=9.0, color=col, va="top")
        ax.text(x + 0.055, 0.795, title, fontsize=6, va="top", color="0.15",
                linespacing=1.4)
        ax.text(x + 0.022, 0.475, note, fontsize=6, va="top", color="0.45",
                linespacing=1.32)
        ax.text(x + 0.022, 0.10, status[mark], fontsize=5.8,
                color="#8C2D04" if mark == "✗" else ("#B07A12" if mark == "○" else "0.3"),
                va="top", fontweight="bold")

    ## the italic "the paper's contribution is to state this gap" line is in the
    ## caption; symbols are spelled out as status labels on each card
    letter(ax, "c", dx=-0.005, dy=1.06)


## ---------------------------------------------------------------- assemble
fig = plt.figure(figsize=(7.2, 3.6))
gs = GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.5],
              height_ratios=[0.92, 0.58],
              hspace=0.30, wspace=0.68,
              left=0.075, right=0.985, top=0.925, bottom=0.065)

panel_a(fig.add_subplot(gs[0, 0]))
panel_b(fig.add_subplot(gs[0, 1]))
panel_c(fig.add_subplot(gs[1, :]))

fig.savefig(os.path.join(OUT, "fig6.pdf"))
fig.savefig(os.path.join(OUT, "fig6.png"), dpi=400)
print("wrote fig6.pdf / fig6.png")

specs = [("a", panel_a, (2.8, 2.6), dict(left=0.10, right=0.985, top=0.90, bottom=0.10)),
         ("b", panel_b, (3.6, 2.5), dict(left=0.265, right=0.985, top=0.86, bottom=0.28)),
         ("c", panel_c, (6.8, 1.6), dict(left=0.02, right=0.985, top=0.84, bottom=0.02))]
for name, fn, (w, h), adj in specs:
    f, ax = plt.subplots(figsize=(w, h))
    fn(ax)
    f.subplots_adjust(**adj)
    f.savefig(os.path.join(OUT, "fig6_panel%s.pdf" % name))
    f.savefig(os.path.join(OUT, "fig6_panel%s.png" % name), dpi=400)
    plt.close(f)
print("wrote 3 individual panels")

print("\nnumbers for the legend:")
print("  STE cliff (raw):", {g: round(float(STATS.loc[STATS.gene == g,
                                                       "cliff_raw"].iloc[0]), 2)
                             for g in CAND})
print("  ChEMBL IC50 records:", {g: int(DRUG.loc[DRUG.gene == g,
                                               "n_IC50"].iloc[0]) for g in CAND})
print("  PDB with drug-like ligand:", {g: int(DRUG.loc[DRUG.gene == g,
                                                     "n_pdb_druglike_ligand"].iloc[0])
                                       for g in CAND})
print("  bone-mets papers:", {g: bone_papers(g) for g in CAND})
