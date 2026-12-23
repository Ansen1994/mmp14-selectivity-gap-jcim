"""Supplementary Figure S1 -- quality control and lineage audit of the scRNA cohort.

Four panels:
  a  what fraction of each section's cells were malignant -- the yield that sets
     the power of every downstream comparison
  b  the 18-cluster lineage audit: mean marker score for nine lineage sets, which
     is what decided which clusters were kept
  c  the three rejected clusters, and what they actually were
  d  cells before and after the audit, per section

Substitution relative to figure skeleton v2: the skeleton's panel a was a bar of
"hashing-tag counts as a fraction of total counts (9.9-46.8%)". The range is
recorded in the project compilation (section 2.2, from the CMO301-311 features of
the raw matrices) but no per-sample table was ever exported to results/ (grepped
for hashing / HTO -- no source), so redrawing it would mean going back to the raw
GSE266330 matrices. The panel is therefore replaced by the malignant-cell yield
per section, which is measured, auditable and carries the same QC message.
Recorded in figs1_legend.md.

Data sources (read-only):
  results/f3f4/logs_f3.log                 per-section cell totals (parsed table)
  results/f3f4/cluster_lineage_audit.csv   18 clusters x 9 lineage scores
  results/f3f4/sample_cells_after_audit.csv per-section before/after counts
Usage: python scripts/figs1_draw.py
Output: results/figs/figs1.pdf, figs1.png, figs1_panel{a..d}.pdf/.png
"""
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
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

AUDIT = pd.read_csv("results/f3f4/cluster_lineage_audit.csv")
CELLS = pd.read_csv("results/f3f4/sample_cells_after_audit.csv")
LIN = ["epithelial", "breast", "tcell", "bcells", "myeloid", "erythroid",
       "fibroblast", "endothelial", "pdc"]
LNAME = ["epithelial", "breast luminal", "T cell", "B cell", "myeloid",
         "erythroid", "fibroblast", "endothelial", "pDC"]

assert len(AUDIT) == 18 and len(CELLS) == 12
assert int((AUDIT.verdict == "reject").sum()) == 3
assert int(CELLS.n_after_audit.sum()) == 4639

# per-section epithelial yield, parsed from the f3 log table
LOG = open("results/f3f4/logs_f3.log", encoding="utf-8", errors="replace").read()
# the log prints this table more than once; keep the first record per section
block = LOG.split("tag n_cells_total n_malignant frac_malignant")[1]
_rows = {}
for ln in block.splitlines():
    m = re.match(r"\s*(BC_\d+_\d)\s+\S+\s+(\d+)\s+(\d+)\s+([\d.]+)", ln)
    if m and m.group(1) not in _rows:
        _rows[m.group(1)] = (m.group(1), int(m.group(2)), int(m.group(3)),
                             float(m.group(4)))
YIELD = pd.DataFrame(list(_rows.values()),
                     columns=["sample", "n_total", "n_malignant", "frac"])
assert len(YIELD) == 12 and int(YIELD.n_malignant.sum()) == 4833

CMAP = LinearSegmentedColormap.from_list(
    "lin", ["#ffffff", "#eaf1f8", "#b9cfe6", "#6b9cc6", "#00527D"])


def letter(ax, s, dx=-0.20, dy=1.12):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9,
            fontweight="bold", va="top", ha="left")


## ---------------------------------------------------------------- panel a
def panel_a(ax):
    d = YIELD.sort_values("frac", ascending=True).reset_index(drop=True)
    y = np.arange(len(d))
    cols = ["#D55E00" if f < 0.05 else "#00527D" for f in d.frac]
    ax.barh(y, 100 * d.frac, color=cols, height=0.68, lw=0)
    for yy, f, n in zip(y, d.frac, d.n_malignant):
        ax.text(100 * f + 0.6, yy, "%d" % n, fontsize=6, va="center",
                color="0.35")
    ax.set_yticks(y)
    ax.set_yticklabels(d["sample"], fontsize=6)
    ax.set_xlim(0, 40)
    ax.set_xlabel("malignant cells as % of all cells in the section", labelpad=2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.text(0.985, 0.02, "labels = cells\nper section\norange: <5% yield",
            transform=ax.transAxes, fontsize=6, ha="right", va="bottom",
            color="0.4", linespacing=1.35)
    letter(ax, "a", dx=-0.34)


## ---------------------------------------------------------------- panel b
def panel_b(ax):
    d = AUDIT.sort_values("n", ascending=False).reset_index(drop=True)
    M = d[LIN].values.astype(float)
    im = ax.imshow(M, aspect="auto", cmap=CMAP, vmin=0, vmax=1.6,
                   interpolation="nearest")
    ax.set_xticks(range(len(LIN)))
    ax.set_xticklabels(LNAME, fontsize=6, rotation=45, ha="right",
                       rotation_mode="anchor")
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels(["#%d  n=%d" % (c, n) for c, n in zip(d.cluster, d.n)],
                       fontsize=6)
    for i, v in enumerate(d.verdict):
        if v == "reject":
            ax.get_yticklabels()[i].set_color("#D55E00")
    ax.tick_params(axis="both", length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = plt.colorbar(im, ax=ax, fraction=0.030, pad=0.02, ticks=[0, 0.5, 1.0])
    cb.ax.tick_params(labelsize=6, length=2, pad=1.5)
    cb.outline.set_linewidth(0.4)
    ax.text(1.0, 1.02, "mean marker score · orange label = rejected",
            transform=ax.transAxes, fontsize=6, ha="right", color="0.4")
    letter(ax, "b", dx=-0.62, dy=1.055)


## ---------------------------------------------------------------- panel c
def panel_c(ax):
    d = AUDIT[AUDIT.verdict == "reject"].sort_values("n", ascending=False)
    n = len(d)
    w = 0.26
    cols = ["#8C2D04", "#E69F00", "#00527D"]
    for i, (_, r) in enumerate(d.iterrows()):
        x = np.arange(len(LIN)) + (i - (n - 1) / 2) * w
        ax.bar(x, [max(r[k], 0.008) for k in LIN], width=w, color=cols[i],
               lw=0, label="#%d (%d cells)" % (r.cluster, r.n))
    ax.set_yscale("log")
    ax.set_ylim(0.008, 6)
    ax.set_xticks(range(len(LIN)))
    ax.set_xticklabels(LNAME, fontsize=6, rotation=45, ha="right",
                       rotation_mode="anchor")
    ax.set_ylabel("mean marker score (log)", labelpad=2)
    # direct labels instead of a legend, above each cluster's own dominant lineage
    for i, (_, r) in enumerate(d.iterrows()):
        peak = max(LIN, key=lambda k: r[k])
        xpos = LIN.index(peak) + (i - (n - 1) / 2) * w
        ax.text(xpos, r[peak] * 1.4, "#%d" % r.cluster, fontsize=6,
                color=cols[i], ha="center", va="bottom")
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(0.015, 0.965, "each from one dominant section",
            transform=ax.transAxes, fontsize=6, color="0.4", ha="left",
            va="top", style="italic")
    letter(ax, "c", dx=-0.14)


## ---------------------------------------------------------------- panel d
def panel_d(ax):
    d = CELLS.set_index("sample").loc[
        ["BC_01_1", "BC_02_1", "BC_03_1", "BC_04_1", "BC_05_1", "BC_06_1",
         "BC_08_1", "BC_08_2", "BC_09_1", "BC_10_1", "BC_11_1", "BC_12_1"]]
    x = np.arange(len(d))
    ax.bar(x - 0.19, d.n_integrated, width=0.36, color="#b9cfe6", lw=0,
           label="after integration")
    ax.bar(x + 0.19, d.n_after_audit, width=0.36, color="#00527D", lw=0,
           label="after lineage audit")
    for i, (a, b) in enumerate(zip(d.n_integrated, d.n_after_audit)):
        if b < a:
            pct = 100 * (1 - b / a)
            ## adjacent sections sit 0.36 apart, narrower than "-0.5%" set
            ## horizontally, so the label is set on its side above the taller bar
            ax.text(i + 0.19, max(a, b) + 22,
                    "-%.0f%%" % pct if pct >= 1.5 else "-%.1f%%" % pct,
                    fontsize=6, ha="center", va="bottom", rotation=90,
                    color="#D55E00")
    ax.set_xticks(x)
    ax.set_xticklabels([s.replace("_", " ") for s in d.index], fontsize=6,
                       rotation=45, ha="right", rotation_mode="anchor")
    ax.set_ylabel("cells per section", labelpad=2)
    ax.set_ylim(0, 1620)
    ax.legend(frameon=False, loc="upper right", fontsize=6,
              handlelength=0.9, handletextpad=0.4, borderpad=0.1)
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(0.015, 0.955, "total %d → %d cells" % (d.n_integrated.sum(),
                                                  d.n_after_audit.sum()),
            transform=ax.transAxes, fontsize=6, color="0.3", va="top")
    letter(ax, "d", dx=-0.20)


## ---------------------------------------------------------------- assemble
fig = plt.figure(figsize=(7.0, 5.4))
gs = GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.12],
              height_ratios=[1.0, 0.94], hspace=0.62, wspace=0.92,
              left=0.165, right=0.975, top=0.945, bottom=0.125)

panel_a(fig.add_subplot(gs[0, 0]))
panel_b(fig.add_subplot(gs[0, 1]))
panel_c(fig.add_subplot(gs[1, 0]))
panel_d(fig.add_subplot(gs[1, 1]))

fig.savefig(os.path.join(OUT, "figs1.pdf"))
fig.savefig(os.path.join(OUT, "figs1.png"), dpi=400)
print("wrote figs1.pdf / figs1.png")

specs = [("a", panel_a, (2.7, 2.6), dict(left=0.36, right=0.985, top=0.93, bottom=0.20)),
         ("b", panel_b, (3.2, 2.9), dict(left=0.24, right=0.90, top=0.88, bottom=0.30)),
         ("c", panel_c, (3.0, 2.5), dict(left=0.26, right=0.985, top=0.90, bottom=0.34)),
         ("d", panel_d, (3.4, 2.4), dict(left=0.16, right=0.985, top=0.90, bottom=0.33))]
for name, fn, (w, h), adj in specs:
    f, ax = plt.subplots(figsize=(w, h))
    fn(ax)
    f.subplots_adjust(**adj)
    f.savefig(os.path.join(OUT, "figs1_panel%s.pdf" % name))
    f.savefig(os.path.join(OUT, "figs1_panel%s.png" % name), dpi=400)
    plt.close(f)
print("wrote 4 individual panels")

print("\nnumbers for the legend:")
print("  yield: min %.1f%% (%s) max %.1f%% (%s) median %.1f%%"
      % (100 * YIELD.frac.min(), YIELD.loc[YIELD.frac.idxmin(), "sample"],
         100 * YIELD.frac.max(), YIELD.loc[YIELD.frac.idxmax(), "sample"],
         100 * YIELD.frac.median()))
print("  malignant cells after integration: %d | after audit: %d"
      % (YIELD.n_malignant.sum(), CELLS.n_after_audit.sum()))
print("  clusters: %d epithelial, %d rejected"
      % ((AUDIT.verdict == "epithelial").sum(), (AUDIT.verdict == "reject").sum()))
for _, r in AUDIT[AUDIT.verdict == "reject"].iterrows():
    print("   #%d n=%d -> %s (score %.2f) top section %s (%.0f%%, %d sections)"
          % (r.cluster, r.n, r.lineage, r[r.lineage], r.top_sample,
             100 * r.top_sample_frac, r.n_samples))
