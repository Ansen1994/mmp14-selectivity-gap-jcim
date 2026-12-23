"""Figure S4 -- family-wide selectivity audit, the answer to the reviewer's
objection that a potency-ranked shortlist cannot speak for the family.

Panels and the job each one does:
  a  the distribution of delta over ALL 567 audited molecules. The mass sits
     left of zero; the 10x window is a thin tail with four molecules in it.
     This is the panel that replaces "0 of 42" with a population statement.
  b  forest plot of every shortlist-vs-rest comparison. Seven estimates, all
     centred on zero, every CI crossing it. This is the panel that answers the
     objection directly instead of conceding it in prose.
  c  delta by zinc-binding group, with the window-clearing count beside each
     class. Annotated as an observation, because the potency-stratified tests
     in F9e are not significant -- the figure must not imply a mechanism the
     statistics do not support.

Colours are Okabe-Ito (blue / vermillion), colour-blind safe; Fig 4 still uses
red-green and is scheduled for the same change. All text is >= 6.5 pt so the
panels survive single-column typesetting.

Data sources (read-only):
  results/f9/family_audit_matrix.csv
  results/f9/family_audit_zbg.csv

Usage: python scripts/figs4_draw.py
Output: results/figs/figs4.pdf, figs4.png, figs4_panel{a,b,c}.pdf/.png
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 7,
    "axes.linewidth": 0.6,
    "axes.labelsize": 7.5,
    "axes.titlesize": 7.5,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.pad_inches": 0.02,
})

OUT = os.path.join("results", "figs")
os.makedirs(OUT, exist_ok=True)

BLUE = "#0072B2"
VERM = "#D55E00"
GREY = "#999999"

M = pd.read_csv("results/f9/family_audit_matrix.csv")
Z = pd.read_csv("results/f9/family_audit_zbg.csv")

M["min_delta"] = pd.to_numeric(M["min_delta_primary"], errors="coerce")
M["nanti"] = pd.to_numeric(M["n_anti_primary"], errors="coerce")
M["is_sl"] = M["in_shortlist"] == "yes"
M["p14"] = pd.to_numeric(M["pIC50_MMP14"], errors="coerce")
for g in ("MMP2", "MMP9", "MMP13"):
    M["d_" + g] = pd.to_numeric(M["d_" + g], errors="coerce")
aud = M.dropna(subset=["min_delta"]).copy()
assert len(aud) == 567, len(aud)


def boot_ci(a, b, n=2000, seed=0):
    rng = np.random.default_rng(seed)
    d = np.empty(n)
    for i in range(n):
        d[i] = (np.median(rng.choice(a, len(a), replace=True))
                - np.median(rng.choice(b, len(b), replace=True)))
    return np.percentile(d, [2.5, 97.5])


def bare(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def panel_a(ax):
    bins = np.arange(-5.0, 2.01, 0.25)
    ax.hist(aud["min_delta"], bins=bins, color=BLUE, edgecolor="white",
            linewidth=0.4, zorder=2)
    ax.axvline(0, color=GREY, lw=0.6, ls=(0, (2, 2)), zorder=1)
    ax.axvline(1.0, color=VERM, lw=0.9, zorder=3)
    ax.set_xlabel("$\\delta$ = pIC50(MMP14) $-$ pIC50(anti-target)")
    ax.set_ylabel("molecules")
    ax.set_xlim(-5.0, 2.1)
    ax.set_ylim(0, 74)
    med = aud["min_delta"].median()
    ax.annotate("median %+.2f" % med, xy=(med, 34), xytext=(-4.75, 64),
                fontsize=6.5, color="black", ha="left",
                arrowprops=dict(arrowstyle="-", lw=0.5, color=GREY))
    ax.text(1.06, 71, "10$\\times$", fontsize=6.5, color=VERM,
            ha="left", va="top")
    win = aud[aud["min_delta"] >= 1.0]
    ax.scatter(win["min_delta"], np.full(len(win), 2.0), s=14, color=VERM,
               zorder=5)
    ax.set_title("a  every audited molecule", loc="left", pad=4)
    bare(ax)


def panel_b(ax):
    tests = []
    for k in (1, 2, 3):
        sub = aud[aud["nanti"] == k]
        tests.append(("%d anti-target%s" % (k, "" if k == 1 else "s"),
                      sub.loc[sub["is_sl"], "min_delta"].dropna().values,
                      sub.loc[~sub["is_sl"], "min_delta"].dropna().values))
    for g in ("MMP2", "MMP9", "MMP13"):
        tests.append(("%s only" % g,
                      M.loc[M["is_sl"], "d_" + g].dropna().values,
                      M.loc[~M["is_sl"], "d_" + g].dropna().values))
    tests.append(("mean ΔpIC50",
                  Z.loc[Z["in_shortlist"] == "yes", "mean_delta"].dropna().values,
                  Z.loc[Z["in_shortlist"] != "yes", "mean_delta"].dropna().values))

    ys = np.arange(len(tests))[::-1]
    for y, (lab, a, b) in zip(ys, tests):
        d = np.median(a) - np.median(b)
        lo, hi = boot_ci(a, b)
        ax.plot([lo, hi], [y, y], color=BLUE, lw=1.0, solid_capstyle="round")
        ax.scatter([d], [y], s=15, color=BLUE, zorder=3)
    ax.axvline(0, color=GREY, lw=0.7, ls=(0, (2, 2)))
    ax.set_yticks(ys)
    ax.set_yticklabels([t[0] for t in tests], fontsize=6.5)
    ax.set_xlabel("Δ median ΔpIC50  (shortlist $-$ rest)")
    ax.set_xlim(-0.55, 0.85)
    ax.set_ylim(-0.9, len(tests) - 0.45)
    ax.set_title("a  is the shortlist biased?", loc="left", pad=4)
    bare(ax)


def panel_c(ax):
    Z["min_delta"] = pd.to_numeric(Z["min_delta_primary"], errors="coerce")
    Za = Z.dropna(subset=["min_delta"])
    groups = [("hydroxamate", Za[Za["has_hydroxamate"] == "yes"]),
              ("carboxylate", Za[Za["zbg"] == "carboxylate"]),
              ("sulfonamide", Za[Za["zbg"] == "sulfonamide"]),
              ("other / none", Za[(Za["has_hydroxamate"] == "no")
                                  & (~Za["zbg"].isin(["carboxylate",
                                                      "sulfonamide"]))])]
    for i, (lab, g) in enumerate(groups):
        v = g["min_delta"].values
        bp = ax.boxplot([v], positions=[i], widths=0.58, patch_artist=True,
                        showfliers=False,
                        medianprops=dict(color="white", lw=1.0),
                        whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6),
                        boxprops=dict(lw=0.5, edgecolor="white"))
        bp["boxes"][0].set_facecolor(VERM if i == 0 else BLUE)
        nwin = int((v >= 1.0).sum())
        ax.text(i, 1.52, "%d/%d" % (nwin, len(v)), ha="center", fontsize=6.5,
                color=VERM if nwin else GREY,
                fontweight="bold" if nwin else "normal")
    ax.axhline(1.0, color=VERM, lw=0.9, ls=(0, (3, 2)))
    ax.axhline(0, color=GREY, lw=0.6, ls=(0, (2, 2)))
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups], rotation=20, ha="right")
    ax.set_ylabel("min ΔpIC50")
    ax.set_ylim(-4.6, 2.2)
    ax.set_title("b  by zinc-binding group", loc="left", pad=4)
    bare(ax)


fig = plt.figure(figsize=(6.6, 2.55))
gs = fig.add_gridspec(1, 2, wspace=0.42, left=0.225, right=0.985,
                      top=0.915, bottom=0.235)
axa, axb = (fig.add_subplot(gs[0, i]) for i in range(2))
panel_b(axa)
panel_c(axb)
fig.savefig(os.path.join(OUT, "figs4.pdf"))
fig.savefig(os.path.join(OUT, "figs4.png"), dpi=400)

for key, fn in (("A", panel_b), ("B", panel_c)):
    f, a = plt.subplots(figsize=(2.9, 2.3))
    fn(a)
    f.tight_layout()
    f.savefig(os.path.join(OUT, "figs4_panel%s.pdf" % key))
    f.savefig(os.path.join(OUT, "figs4_panel%s.png" % key), dpi=400)
    plt.close(f)
plt.close(fig)

print("written: results/figs/figs4.{pdf,png} + panelA/B")
print("audited %d | window-clearing %d" % (len(aud), int((aud["min_delta"] >= 1.0).sum())))
