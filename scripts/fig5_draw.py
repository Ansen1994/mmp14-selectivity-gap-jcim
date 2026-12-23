"""Figure 5 -- external validation in GSE20685: the program holds, MMP14 does not.

The argument the figure has to make, in order:
  a  what this cohort is, and what part of its annotation can be trusted
  b  the invasion/ECM program score is prognostic for both endpoints, with a
     small effect (+33-37% risk per SD), on top of every other program
  c  the association does not belong to MMP14: removing MMP14 from the program
     leaves the HR unchanged, and MMP14 adds nothing alongside the program
  d  the association is absorbed by stromal content at the MFS endpoint
  e  and within the program it is carried by the collagen/structural half, not
     by the protease half that contains MMP14

This figure is deliberately unflattering. It is the panel set that turns the
external cohort from "support for the target" into "background for the axis".

Data sources (read-only):
  results/f8/gse20685_clinical.csv            cohort counts, age, follow-up
  results/f8/gse20685_survival.csv            Cox HR per 1 SD, age-adjusted
  results/f8/gse20685_loo_stroma.csv          nested / leave-MMP14-out / split models
  results/f8/gse20685_program_correlation.csv Spearman r among scores
  results/f8/gse20685_f8c_report.txt          r(invasion, stroma) and r(protease,
                                              structural), which are printed by the
                                              R script but not exported to a table
Usage: python scripts/fig5_draw.py
Output: results/figs/fig5.pdf, fig5.png, fig5_panel{a..e}.pdf/.png
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.gridspec import GridSpec
from matplotlib.patches import FancyBboxPatch, Rectangle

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

CLIN = pd.read_csv("results/f8/gse20685_clinical.csv")
SURV = pd.read_csv("results/f8/gse20685_survival.csv")
STAGE = pd.read_csv("results/f8/gse20685_stage_adjusted.csv")
LOO = pd.read_csv("results/f8/gse20685_stage_loo_stroma.csv")
CORR = pd.read_csv("results/f8/gse20685_program_correlation.csv", index_col=0)

assert len(CLIN) == 327 and int(CLIN.os_event.sum()) == 83
assert int(CLIN.mfs_event.sum()) == 83
# event_death and event_metastasis are NOT the same vector
assert int((CLIN.os_event != CLIN.mfs_event).sum()) == 22

# printed by gse20685_f8c_report.txt, not exported to a table
R_INV_STROMA = 0.583
R_PROT_STRUCT = 0.858
# not needed for panel b any more; kept for the legacy printout below
R_INV_MMP14 = float(CORR.loc["invasion_ecm", "MMP14_expr"])
R_INV_PROLIF = float(CORR.loc["invasion_ecm", "proliferation"])
assert abs(R_INV_MMP14 - 0.777) < 0.001 and abs(R_INV_PROLIF + 0.080) < 0.001

ENDPOINTS = [("os_event", "OS", "#00527D"), ("mfs_event", "MFS", "#E69F00")]
HR_REF = 1.0


def letter(ax, s, dx=-0.14, dy=1.08):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9,
            fontweight="bold", va="top", ha="left")


def draw_forest(ax, labels, series, xlim, xticks, xlabel, show_p=(),
                ref=HR_REF, gap=0.19, ms=3.6):
    """series = [(name, colour, offset, [(hr, lo, hi, p), ...]), ...]"""
    n = len(labels)
    y = np.arange(n)[::-1].astype(float)
    for name, col, off, vals in series:
        for yy, v in zip(y, vals):
            if v is None:
                continue
            hr, lo, hi, p = v
            ax.plot([lo, hi], [yy + off] * 2, color=col, lw=0.9, alpha=0.85,
                    solid_capstyle="butt", zorder=2)
            ax.scatter(hr, yy + off, s=ms ** 2 * 3.0, color=col, zorder=3,
                       edgecolor="white", linewidth=0.3)
    ax.axvline(ref, color="0.35", lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=6.5)
    ax.set_ylim(-0.6, n - 0.4 + (gap if any(s[3] for s in series) else 0))
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.set_xlabel(xlabel, labelpad=2)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    if show_p:
        for lab, txt in show_p.items():
            i = labels.index(lab)
            ax.text(xlim[1] * 0.995, i, txt, fontsize=6, color="0.3",
                    ha="right", va="center")


def pick(df, endpoint, model, term):
    r = df[(df.endpoint == endpoint) & (df.model == model) & (df.term == term)]
    assert len(r) == 1, (endpoint, model, term, len(r))
    r = r.iloc[0]
    return (float(r.HR), float(r.lo), float(r.hi), float(r.p))


## ---------------------------------------------------------------- panel a
def panel_a(ax):
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    n = len(CLIN)
    deaths = int(CLIN.os_event.sum())
    mets = int(CLIN.mfs_event.sum())
    fu = CLIN.time_m.median()          # months: the column is already in months
    age = CLIN.age_at_diagnosis.mean()
    agesd = CLIN.age_at_diagnosis.std()

    ax.text(0.0, 0.995, "GSE20685 · breast cancer · GPL570",
            fontsize=6.1, fontweight="bold", va="top", color="0.1")
    ax.text(0.0, 0.945, "one array per tumor · 22,172 symbols",
            fontsize=6, va="top", color="0.45")

    rows = [("tumors", "%d" % n),
            ("deaths", "%d (%.0f%%)" % (deaths, 100 * deaths / n)),
            ("distant metastases", "%d (%.0f%%)" % (mets, 100 * mets / n)),
            ("age", "%.1f ± %.1f y" % (age, agesd)),
            ("median follow-up", "%.1f months" % fu),
            ("adjuvant therapy", "CAF/CMF era")]
    y = 0.845
    for lab, val in rows:
        ax.text(0.0, y, lab, fontsize=6, va="center", color="0.35")
        ax.text(1.0, y, val, fontsize=6, va="center", color="0.15",
                ha="right")
        y -= 0.072

    ax.plot([0, 1], [0.385, 0.385], color="0.78", lw=0.6)
    ax.text(0.0, 0.358, "usable: age, stage, subtype, events",
            fontsize=5.8, va="top", color="#00527D")

    box = FancyBboxPatch((0.0, 0.0), 1.0, 0.300, boxstyle="round,pad=0.004",
                         facecolor="#EDF3E4", edgecolor="#4C7A2E", lw=0.5,
                         transform=ax.transAxes, clip_on=False)
    ax.add_patch(box)
    ax.text(0.025, 0.285,
            "83/327 blocks offset one slot;\n"
            "key:value parse → T/N/M stage\n"
            "for all 327 → age + stage models",
            fontsize=5.6, va="top", color="#2F5D1E", linespacing=1.4)
    letter(ax, "a", dx=-0.01, dy=1.09)


## ---------------------------------------------------------------- panel a
def panel_b(ax):
    """Marginal age+stage HRs as an 8 x 2 heatmap (OS/MFS)."""
    order = ["invasion_ecm", "hypoxia", "MMP14_expr", "proliferation",
             "emt", "osteomimicry", "ifn_response", "basal_stem"]
    nice = {"invasion_ecm": "invasion / ECM", "hypoxia": "hypoxia",
            "MMP14_expr": "MMP14 alone", "proliferation": "proliferation",
            "emt": "EMT", "osteomimicry": "osteomimicry",
            "ifn_response": "IFN response", "basal_stem": "basal / stem"}
    hr = {v: float(STAGE[(STAGE.endpoint == "os_event") & (STAGE.variable == v)]
                   .HR_stage.iloc[0]) for v in order}
    order = sorted(order, key=lambda v: -hr[v])
    labels = [nice[v] for v in order]
    n = len(order)

    M = np.zeros((n, 2))
    ann = [[""] * 2 for _ in range(n)]
    for i, v in enumerate(order):
        for j, (ep, nm, col) in enumerate(ENDPOINTS):
            r = STAGE[(STAGE.endpoint == ep) & (STAGE.variable == v)].iloc[0]
            M[i, j] = np.log2(r.HR_stage)
            star = "**" if r.p_stage < 0.0031 else ("*" if r.p_stage < 0.05 else "")
            ann[i][j] = "%.2f%s\n%.2f–%.2f" % (r.HR_stage, star,
                                              r.lo_stage, r.hi_stage)

    im = ax.imshow(M, cmap="RdBu_r", aspect="auto",
                   norm=TwoSlopeNorm(vmin=-0.65, vcenter=0.0, vmax=0.65))
    for i in range(n):
        for j in range(2):
            col = "white" if abs(M[i, j]) > 0.43 else "#1b2631"
            ax.text(j, i, ann[i][j], ha="center", va="center", fontsize=5.8,
                    color=col, linespacing=1.12)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["OS", "MFS"], fontsize=6.6)
    ax.set_yticks(range(n))
    ax.set_yticklabels(labels, fontsize=6.3)
    ax.tick_params(length=0, pad=1)
    for s in ax.spines.values():
        s.set_visible(False)
    idx = order.index("MMP14_expr")
    ax.add_patch(Rectangle((-0.5, idx - 0.5), 2, 1, fill=False,
                           edgecolor="#8C2D04", lw=1.0, zorder=5))
    ax.set_title("age + stage-adjusted HR per 1 SD (marginal models)",
                 loc="left", fontsize=6.8, pad=3)
    cb = plt.colorbar(im, ax=ax, fraction=0.036, pad=0.025)
    cb.set_label("log2 HR", fontsize=6)
    cb.ax.tick_params(labelsize=5.4, length=2, pad=1)
    cb.outline.set_linewidth(0.4)
    ax.text(0.0, -0.18, "* p < 0.05;  ** p < 0.0031 (Bonferroni over 16 marginal tests)",
            transform=ax.transAxes, fontsize=5.8, color="0.4", va="top")
    letter(ax, "a", dx=-0.22, dy=1.06)


## ---------------------------------------------------------------- panel c
# one combined model-sequence panel (former c–e); all age- and stage-adjusted
def panel_c(ax):
    labels = ["program (all genes)", "program − MMP14",
              "program + MMP14: program", "program + MMP14: MMP14",
              "+ proliferation", "+ proliferation + stroma",
              "protease only", "structural only",
              "both: protease", "both: structural"]
    models = [("inv_full", "z_inv_full"),
              ("inv_lo14", "z_inv_lo14"),
              ("inv_lo14 + MMP14", "z_inv_lo14"),
              ("inv_lo14 + MMP14", "z_MMP14"),
              ("inv_lo14 + prolif", "z_inv_lo14"),
              ("inv_lo14 + prolif + stroma", "z_inv_lo14"),
              ("protease only", "z_inv_prot"),
              ("structural only", "z_inv_str"),
              ("protease + structural", "z_inv_prot"),
              ("protease + structural", "z_inv_str")]

    series = []
    for j, (ep, nm, col) in enumerate(ENDPOINTS):
        vals = [pick(LOO, ep, m, t) for m, t in models]
        series.append((nm, col, 0.17 if j == 0 else -0.17, vals))

    draw_forest(ax, labels, series, (0.45, 2.65),
                [0.5, 1.0, 1.5, 2.0, 2.5],
                "HR per 1 SD (95% CI, age + stage-adjusted)")
    ax.set_ylim(-0.55, 10.55)
    for yline in (5.5, 3.5):
        ax.axhline(yline, color="0.82", lw=0.6, zorder=1)
    bbox = dict(boxstyle="round,pad=.15", fc="white", ec="none", alpha=.92)
    ax.text(0.47, 9.80, "1. program vs gene", fontsize=5.8, color="0.4",
            style="italic", bbox=bbox, zorder=20)
    ax.text(0.47, 5.40, "2. covariate adjustment", fontsize=5.8, color="0.4",
            style="italic", bbox=bbox, zorder=20)
    ax.text(0.47, 3.40, "3. program halves", fontsize=5.8, color="0.4",
            style="italic", bbox=bbox, zorder=20)

    ax.text(0.985, 0.985, "LRT adding MMP14:\np = 0.46 (OS) · 0.41 (MFS)",
            transform=ax.transAxes, fontsize=6, color="#8C2D04", ha="right",
            va="top", linespacing=1.35, zorder=6,
            bbox=dict(boxstyle="round,pad=.15", fc="white", ec="none", alpha=.92))
    ax.text(0.985, 0.485, "r = %.2f with stroma" % R_INV_STROMA,
            transform=ax.transAxes, fontsize=6, color="#8C2D04", ha="right",
            va="top", zorder=6,
            bbox=dict(boxstyle="round,pad=.15", fc="white", ec="none", alpha=.92))
    ax.text(0.985, 0.295, "r = %.2f between halves" % R_PROT_STRUCT,
            transform=ax.transAxes, fontsize=6, color="#8C2D04", ha="right",
            va="top", zorder=6,
            bbox=dict(boxstyle="round,pad=.15", fc="white", ec="none", alpha=.92))

    handles = [plt.Line2D([], [], marker="o", ls="", color=c, ms=3.6, label=n)
               for _, n, c in ENDPOINTS]
    ax.legend(handles=handles, frameon=True, framealpha=.92, edgecolor="none",
              loc="upper right", bbox_to_anchor=(0.995, 0.86),
              handletextpad=0.25, borderpad=0.2, labelspacing=0.25, fontsize=6)
    letter(ax, "b")


## ---------------------------------------------------------------- panel c
def panel_d(ax):
    """GSE176078: tissue admixture attenuates the bulk correlation."""
    ax.set_axis_off()
    axL = ax.inset_axes([0.03, 0.16, 0.48, 0.80])
    axR = ax.inset_axes([0.57, 0.16, 0.41, 0.80])

    rows = [("bulk RNA (24 tumors)", 0.950, "#00527D"),
            ("bulk, stromal/immune partial", 0.927, "#4C9F70"),
            ("malignant epithelium (20)", 0.544, "#D55E00")]
    ys = [2, 1, 0]
    for (lab, rho, col), y in zip(rows, ys):
        axL.plot([0.40, rho], [y, y], color="0.85", lw=1.2, zorder=1)
        axL.scatter(rho, y, s=34, color=col, zorder=3)
        if rho > 0.90:
            axL.text(rho - 0.012, y, "%.3f" % rho, fontsize=5.8, va="center",
                     ha="right", color=col)
        else:
            axL.text(rho + 0.012, y, "%.3f" % rho, fontsize=5.8, va="center",
                     ha="left", color=col)
    axL.axvline(0.767, color="#8C2D04", lw=0.8, ls=(0, (3, 2)), zorder=0)
    axL.text(0.762, 2.62, "null max 0.767", fontsize=5.6, color="#8C2D04", ha="right", va="top")
    axL.set_yticks(ys)
    axL.set_yticklabels([r[0] for r in rows], fontsize=5.8)
    axL.tick_params(axis="y", length=0, pad=1)
    axL.set_xlim(0.40, 1.00)
    axL.set_ylim(-0.5, 2.8)
    axL.set_xlabel("Spearman ρ with invasion score", fontsize=6.0, labelpad=2)
    axL.set_title("GSE176078: tissue admixture", loc="left", fontsize=6.6, pad=3)
    axL.spines[["top", "right"]].set_visible(False)

    pair = pd.read_csv("results/f9/sec_sc_pseudobulk_paired.csv")
    c = pair["MMP14_cancer"].astype(float).values
    n = pair["MMP14_normal"].astype(float).values
    for ci, ni in zip(c, n):
        axR.plot([0, 1], [ni, ci], color="0.78", lw=0.6, alpha=0.85, zorder=1)
    axR.scatter(np.zeros(len(n)), n, s=18, color="#0072B2", zorder=3)
    axR.scatter(np.ones(len(c)), c, s=18, color="#D55E00", zorder=3)
    axR.set_xticks([0, 1])
    axR.set_xticklabels(["normal", "malignant"], fontsize=6.0)
    axR.set_xlim(-0.2, 1.2)
    axR.set_ylabel("MMP14 expression (normalized)", fontsize=6.0, labelpad=2)
    axR.set_title("paired epithelium (n=10)", loc="left", fontsize=6.6, pad=3)
    med = float(np.median(c - n))
    axR.text(0.5, 0.98, "9/10 lower\nmedian Δ = %.2f" % med,
             transform=axR.transAxes, fontsize=5.8, ha="center", va="top",
             color="0.35", linespacing=1.2)
    axR.tick_params(labelsize=5.8, length=2, width=.4)
    axR.spines[["top", "right"]].set_visible(False)
    letter(ax, "c", dx=-0.015, dy=1.08)


## ---------------------------------------------------------------- assemble
fig = plt.figure(figsize=(7.2, 10.2))
gs = GridSpec(3, 1, figure=fig, height_ratios=[0.95, 1.15, 0.95],
              hspace=0.42, left=0.215, right=0.940, top=0.965, bottom=0.065)

panel_b(fig.add_subplot(gs[0]))
panel_c(fig.add_subplot(gs[1]))
panel_d(fig.add_subplot(gs[2]))

fig.savefig(os.path.join(OUT, "fig5.pdf"))
fig.savefig(os.path.join(OUT, "fig5.png"), dpi=400)
print("wrote fig5.pdf / fig5.png")

specs = [("a", panel_b, (6.8, 3.6), dict(left=0.20, right=0.925, top=0.90, bottom=0.20)),
         ("b", panel_c, (6.8, 4.4), dict(left=0.235, right=0.985, top=0.95, bottom=0.11)),
         ("c", panel_d, (7.0, 2.9), dict(left=0.015, right=0.985, top=0.92, bottom=0.16))]
for name, fn, (w, h), adj in specs:
    f, ax = plt.subplots(figsize=(w, h))
    fn(ax)
    f.subplots_adjust(**adj)
    f.savefig(os.path.join(OUT, "fig5_panel%s.pdf" % name))
    f.savefig(os.path.join(OUT, "fig5_panel%s.png" % name), dpi=400)
    plt.close(f)
print("wrote 3 individual panels")

print("\nnumbers for the legend:")
print("  n=%d deaths=%d mets=%d median FU=%.1f mo age=%.1f±%.1f"
      % (len(CLIN), CLIN.os_event.sum(), CLIN.mfs_event.sum(),
         CLIN.time_m.median(), CLIN.age_at_diagnosis.mean(),
         CLIN.age_at_diagnosis.std()))
for ep, nm, _ in ENDPOINTS:
    r = STAGE[(STAGE.endpoint == ep) & (STAGE.variable == "invasion_ecm")].iloc[0]
    m = STAGE[(STAGE.endpoint == ep) & (STAGE.variable == "MMP14_expr")].iloc[0]
    print("  %s: invasion stage HR %.2f (%.2f-%.2f) p=%.4f | MMP14 %.2f "
          "(%.2f-%.2f) p=%.4f"
          % (nm, r.HR_stage, r.lo_stage, r.hi_stage, r.p_stage,
             m.HR_stage, m.lo_stage, m.hi_stage, m.p_stage))
print("  joint model, MMP14 term: OS %.2f p=%.3f | MFS %.2f p=%.3f"
      % (pick(LOO, "os_event", "inv_lo14 + MMP14", "z_MMP14")[0],
         pick(LOO, "os_event", "inv_lo14 + MMP14", "z_MMP14")[3],
         pick(LOO, "mfs_event", "inv_lo14 + MMP14", "z_MMP14")[0],
         pick(LOO, "mfs_event", "inv_lo14 + MMP14", "z_MMP14")[3]))
