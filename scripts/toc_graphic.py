"""TOC / abstract graphic for the JCIM submission.

Spec (ACS "TOC/Abstract Graphics Guidelines", revised 2024-02-28):
  size      <= 3.25 in wide x 1.75 in tall  (JCIM's older page says 3.5 x 1.375;
            staying inside 3.25 x 1.75 satisfies both upper bounds)
  font      sans-serif (Helvetica / Arial), no smaller than 6 pt, 8 pt preferred
  file      TIFF 300 dpi colour, or EPS with fonts embedded
  wording   labels only; long phrases and sentences are explicitly discouraged

What the graphic has to say, in one glance: the target carries expression
evidence, the tool carries no selectivity window. Two zones, nothing else.

  target   MMP14 mean expression in malignant cells, STE+ (n=4) vs STE- (n=5)
  tool     all 42 shortlisted inhibitors ranked on the selectivity delta against
           MMP2 / MMP9 / MMP13; the >=10x band is empty

No new data are computed here. Every number is read from a stored table and
asserted against the value printed in the manuscript:

  results/f6/selectivity_matrix.csv       42 rows, delta_MMP2/9/13, min_delta
  results/f9/gene_level_selfcheck.csv     MMP14 row: mean_yes, mean_no, cliff

Usage: python scripts/toc_graphic.py
Output: results/figs/toc_graphic.{png,tiff,eps,pdf}
        results/figs/toc_graphic_page.pdf   (one letter page, ACS layout)
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
from PIL import Image

plt.rcParams.update({
    "font.family": "Arial",          # metric-compatible with Helvetica
    "font.size": 6,
    "axes.linewidth": 0.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.pad_inches": 0,
})

OUT = os.path.join("results", "figs")
os.makedirs(OUT, exist_ok=True)

W, H = 3.25, 1.75              # inches -- hard ACS ceiling
DPI = 300

## ------------------------------------------------------------------ data
SEL = pd.read_csv("results/f6/selectivity_matrix.csv")
assert len(SEL) == 42, len(SEL)

BUCKETS = {
    "anti-target >10x":       21,
    "anti-target 3-10x":       9,
    "non-selective (<3x)":     6,
    "no anti-target data":     5,
    "MMP14 3-10x":             1,
    "MMP14 >10x (all)":        0,
}
got = SEL.selectivity.value_counts().to_dict()
for k, v in BUCKETS.items():
    assert int(got.get(k, 0)) == v, (k, got.get(k, 0), v)

## log10 thresholds: 3x = 0.4771, 10x = 1.0 in pIC50 units
T3, T10 = np.log10(3.0), 1.0
d = SEL.min_delta
assert int(d.notna().sum()) == 37
assert int((d >= T10).sum()) == 0, "a compound now clears 10x -- check fig3"
assert int((d >= T3).sum()) == 1
assert abs(float(d.max()) - 0.59) < 1e-9

## MMP14 expression contrast, nine patients
SC = pd.read_csv("results/f9/gene_level_selfcheck.csv")
row = SC[SC.gene == "MMP14"].iloc[0]
mean_yes, mean_no = float(row.mean_yes), float(row.mean_no)
n_yes, n_no = int(row.n_yes), int(row.n_no)
cliff, p_exact = float(row.cliff), float(row.p_exact)
assert (n_yes, n_no) == (4, 5)
assert abs(mean_yes - 0.1452) < 1e-9 and abs(mean_no - 0.0149) < 1e-9
assert abs(cliff - 0.80) < 1e-9 and abs(p_exact - 0.0238) < 1e-9

C_BLUE, C_GREY = "#0072B2", "0.62"
C_RED, C_MID = "#8C2D04", "#56B4E9"
INK = "0.18"

fig = plt.figure(figsize=(W, H))
fig.patch.set_facecolor("white")

## --------------------------------------------------------------- left: target
axL = fig.add_axes([0.31 / W, 0.47 / H, 0.63 / W, 0.80 / H])
x = [0.0, 1.0]
vals = [mean_yes, mean_no]
cols = [C_BLUE, C_GREY]
axL.bar(x, vals, width=0.50, color=cols, lw=0, zorder=2)
for xi, v, c in zip(x, vals, cols):
    axL.text(xi, v + 0.005, "%.3f" % v, ha="center", va="bottom",
             fontsize=6, color=c, fontweight="bold")
axL.set_xlim(-0.5, 1.5)
axL.set_ylim(0, 0.195)
axL.set_xticks(x)
axL.set_xticklabels(["STE+ 4", "STE\u2212 5"], fontsize=6, color=INK)
axL.set_yticks([0, 0.05, 0.10, 0.15])
axL.set_yticklabels(["0", "0.05", "0.10", "0.15"], fontsize=6, color="0.45")
axL.tick_params(axis="x", length=2, pad=2.5, width=0.5)
axL.tick_params(axis="y", length=1.6, pad=1.5, width=0.5)
axL.spines[["top", "right"]].set_visible(False)
axL.spines["left"].set_color("0.7")
axL.spines["bottom"].set_color("0.7")
axL.set_ylabel("mean log1p(CP10K)", fontsize=6.0, labelpad=1)
axL.text(0.98, 0.50, "q = 0.58", fontsize=6.0, color=C_RED,
         ha="right", va="center", fontweight="bold", transform=axL.transAxes)

## --------------------------------------------------------------- right: tool
axR = fig.add_axes([1.30 / W, 0.42 / H, 1.86 / W, 0.90 / H])
XL, XR = -4.0, 2.35
axR.set_xlim(XL, XR)
axR.set_ylim(0, 1.0)
axR.set_axis_off()

axR.add_patch(plt.Rectangle((T10, 0), XR - T10, 1.0, facecolor="#f9eeea",
                            edgecolor="none", zorder=0))
axR.plot([0, 0], [0, 1.0], color="0.6", lw=0.5, zorder=1)
axR.plot([T3, T3], [0, 1.0], color="0.8", lw=0.5, ls=(0, (1, 1.8)), zorder=1)
axR.plot([T10, T10], [0, 1.0], color=C_RED, lw=0.6, ls=(0, (3, 2)), zorder=2)


def bee(v, gap=0.19):
    """Stack a dot only when it would overlap the one before it."""
    v = np.sort(np.asarray(v, dtype=float))
    levels, last, out = [], [], np.zeros(len(v))
    for i, vi in enumerate(v):
        k = 0
        while k < len(levels) and vi - last[k] < gap:
            k += 1
        if k == len(levels):
            levels.append(0)
            last.append(-np.inf)
        last[k] = vi
        out[i] = k
    return v, out


v, lv = bee(d.dropna().values)
axR.scatter(v, 0.235 + 0.105 * lv, s=7, lw=0, zorder=3, color=C_RED)

one = SEL[(SEL.min_delta >= T3) & (SEL.min_delta < T10)]
assert len(one) == 1
x1 = float(one.min_delta.iloc[0])
axR.scatter([x1], [0.235], s=30, lw=0, zorder=4, color=C_MID)
axR.annotate("3\u201310\u00d7", xy=(x1, 0.235), xytext=(x1, 0.58),
             fontsize=6, color=C_MID, ha="center", va="bottom",
             arrowprops=dict(arrowstyle="-", lw=0.5, color=C_MID,
                             shrinkA=1, shrinkB=2))

## the empty band carries the message
axR.text(T10 + 0.11, 0.55, "0", fontsize=17, color=C_RED, ha="left",
         va="center", fontweight="bold")
axR.text(T10 + 0.11, 0.30, "of 42", fontsize=6, color=C_RED, ha="left",
         va="center")
axR.text(T10 + 0.11, 0.93, "10\u00d7", fontsize=6, color=C_RED, ha="left",
         va="center")

axR.text(XL + 0.03, -0.075, "5 not measured", fontsize=6, color="0.55",
         va="top", clip_on=False)
axR.text(0, -0.075, "ΔpIC50 = 0", fontsize=6, color="0.4", va="top", ha="center",
         clip_on=False)

## --------------------------------------------------------------- headers
top = 1.58 / H
fig.text(0.31 / W, top, "target: MMP14 (n = 9)", fontsize=6.2, color="0.3", va="top",
         fontweight="bold")
fig.text(0.31 / W, 1.425 / H, "Cliff's δ = 0.80", fontsize=6.0,
         color="0.45", va="top")
fig.text(1.30 / W, top, "42 shortlisted inhibitors", fontsize=6.5, color="0.3",
         va="top", fontweight="bold")
fig.text(1.30 / W, 1.44 / H, "ΔpIC50 vs MMP2 / MMP9 / MMP13", fontsize=6,
         color="0.45", va="top")

## hairline between the two zones
fig.add_artist(plt.Line2D([1.16 / W, 1.16 / W], [0.13, 0.87], color="0.88",
                          lw=0.5, transform=fig.transFigure))

## ------------------------------------------------------------------ save
png = os.path.join(OUT, "toc_graphic.png")
fig.savefig(png, dpi=DPI, facecolor="white")
fig.savefig(os.path.join(OUT, "toc_graphic.pdf"), facecolor="white")
fig.savefig(os.path.join(OUT, "toc_graphic.eps"), facecolor="white")

im = Image.open(png).convert("RGB")
assert im.size == (int(W * DPI), int(H * DPI)), im.size
im.save(os.path.join(OUT, "toc_graphic.tiff"), format="TIFF",
        compression="tiff_lzw", dpi=(DPI, DPI))

## one-page ACS layout: heading, title, authors, graphic at final size
with PdfPages(os.path.join(OUT, "toc_graphic_page.pdf")) as pdf:
    pg = plt.figure(figsize=(8.5, 11))
    pg.text(0.5, 0.885, "For Table of Contents Only", ha="center",
            fontsize=13, fontweight="bold")
    pg.text(0.5, 0.845, "The selectivity gap for MMP14 in breast-cancer bone "
            "metastasis:\na single-cell and chemical-informatics audit",
            ha="center", va="top", fontsize=11, linespacing=1.35)
    pg.text(0.5, 0.795, "Ansheng Xu, Cheng Chen, Guobing Yin, Jing Luo", ha="center",
            fontsize=8.5, color="0.35")
    ax = pg.add_axes([0.5 - W / 2 / 8.5, 0.60, W / 8.5, H / 11])
    ax.imshow(im)
    ax.set_axis_off()
    ax.text(0, -0.05, "final size 3.25 \u00d7 1.75 in, 300 dpi", transform=ax.transAxes,
            ha="left", va="top", fontsize=6, color="0.6")
    pdf.savefig(pg)
    plt.close(pg)

print("size   %.2f x %.2f in  (%d x %d px @ %d dpi)" % (W, H, im.size[0],
                                                        im.size[1], DPI))
print("target STE+ %.4f (n=%d) vs STE- %.4f (n=%d); cliff %.2f; p %.4f"
      % (mean_yes, n_yes, mean_no, n_no, cliff, p_exact))
print("tool   %d compounds, %d measured, max delta %+.2f, >=10x: %d"
      % (len(SEL), int(d.notna().sum()), float(d.max()),
         int((d >= T10).sum())))
print("wrote  toc_graphic.png / .tiff / .eps / .pdf + toc_graphic_page.pdf")
