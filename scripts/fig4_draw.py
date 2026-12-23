#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Fig 4 -- S1' pocket: why the family is hard to discriminate.

All five panels are built from experimental structures and measured IC50s.
No docking score, no homology model, no predicted pose appears anywhere.

  a  catalytic domain with the 18 S1' contact positions mapped on it (830C)
  b  conservation matrix of those 18 positions across MMP14/2/9/13
  c  CHEMBL440498 (= RS1) bound in MMP13 830C, 1.60 A
  d  CHEMBL3617407 (= E40) bound in MMP9 4WZV, 1.65 A
  e  pocket mouth x pocket floor, coloured by measured delta-pIC50

Outputs: results/figs/fig4_panel{a..e}.pdf/.png and results/figs/fig4.pdf
Run: python scripts/fig4_draw.py
"""
import os
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, Ellipse
from matplotlib.lines import Line2D
import matplotlib.gridspec as gridspec

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STRUC = os.path.join(ROOT, "data", "structures")
F7 = os.path.join(ROOT, "results", "f7")
F6 = os.path.join(ROOT, "results", "f6")
OUT = os.path.join(ROOT, "results", "figs")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 7,
    "axes.linewidth": 0.6,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
})

AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
       "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
       "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V","MSE":"M"}
AA1_3 = {v: k for k, v in AA3.items()}
WATER = {"HOH","WAT"}
IONS = {"ZN","CA","NA","CL","MG","SO4","GOL","EDO","PEG","PGO","DMS","FMT","ACT"}
LIG_C = {"C":"#d35400","N":"#2980b9","O":"#c0392b","S":"#f1c40f","CL":"#27ae60","F":"#16a085"}
RAD = {"C":0.76,"N":0.71,"O":0.66,"S":1.05,"F":0.57,"CL":1.02,"ZN":1.22}

# Zamyatnin side-chain volumes, A^3
SCV = {"ALA":88.6,"VAL":140.0,"LEU":166.7,"ILE":166.7,"PHE":189.9,
       "TYR":193.6,"MET":162.9,"PRO":112.7,"THR":116.1,"SER":89.0,
       "GLY":60.1,"HIS":153.2,"GLU":138.4,"ASP":111.1,"ASN":114.1,
       "GLN":143.8,"LYS":168.6,"ARG":173.4,"TRP":227.8,"CYS":108.5}

# measured delta-pIC50 of CHEMBL440498 against each anti-target
DELTA = {"MMP14": 0.0, "MMP2": -1.58, "MMP9": -1.00, "MMP13": -0.41}


# ------------------------------------------------------------------ helpers
def parse(path):
    prot, het, zn = {}, {}, []
    for line in open(path, errors="ignore"):
        if line[:6] not in ("ATOM  ", "HETATM") or line[16] not in (" ", "A"):
            continue
        name = line[12:16].strip(); resn = line[17:20].strip(); ch = line[21]
        try:
            rs = int(line[22:26])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        except ValueError:
            continue
        el = line[76:78].strip().upper() or name[0]
        if el == "H":
            continue
        if resn in AA3:
            prot.setdefault((ch, rs, resn), {})[name] = (xyz, el)
        elif el == "ZN":
            zn.append(xyz)
        elif resn not in WATER and resn not in IONS:
            het.setdefault((ch, rs, resn), {})[name] = (xyz, el)
    return prot, het, zn


def blist(atoms, tol=0.45):
    n = list(atoms); out = []
    for i in range(len(n)):
        for j in range(i + 1, len(n)):
            pi, ei = atoms[n[i]]; pj, ej = atoms[n[j]]
            if np.linalg.norm(pi - pj) < RAD.get(ei, .8) + RAD.get(ej, .8) + tol:
                out.append((n[i], n[j]))
    return out


def frame(origin, target, up=(0, 0, 1)):
    v = np.asarray(target, float) - np.asarray(origin, float)
    v /= np.linalg.norm(v)
    up = np.array(up, float)
    if abs(v @ up) > .93:
        up = np.array([0., 1., 0.])
    u = np.cross(up, v); u /= np.linalg.norm(u)
    w = np.cross(v, u)
    return v, u, w


def pr(P, o, u, w, v):
    d = np.asarray(P, float) - o
    return float(d @ u), float(d @ w), float(d @ v)


def load_align():
    rows = list(csv.DictReader(open(os.path.join(F7, "F7b_pocket_alignment.csv"), encoding="utf-8-sig")))
    bypos = {}
    for r in rows:
        bypos.setdefault(int(r["position"]), {})[r["target"]] = r["residue"]
    return bypos


def load_cons():
    # wild-type isoform conservation: 8H78 is an E404A construct, corrected in f7c
    rows = list(csv.DictReader(open(os.path.join(F7, "F7b_pocket_conservation_wildtype.csv"), encoding="utf-8-sig")))
    assert sum(r["verdict"] == "identical" for r in rows) == 14
    assert sum(r["verdict"] == "DIVERGENT" for r in rows) == 0
    return rows


# --------------------------------------------------------------- panel a
def panel_a(ax):
    """Where the S1' positions sit on the catalytic domain."""
    prot, het, zn = parse(os.path.join(STRUC, "830C.pdb"))
    lig = next(a for k, a in het.items() if k[2] == "RS1")
    L = np.array([c for c, e in lig.values()])
    ctr = L.mean(axis=0)
    zn0 = zn[0]
    v, u, w = frame(zn0, ctr, up=(0, 0, 1))

    ca = [(k[1], at["CA"][0]) for k, at in prot.items() if k[0] == "A" and "CA" in at]
    ca.sort()
    # a CA cloud reads as a domain silhouette; a trace of 164 segments reads as scribble
    xs, ys = [], []
    for _, c in ca:
        p = pr(c, zn0, u, w, v)
        xs.append(p[0]); ys.append(p[1])
    ax.scatter(xs, ys, s=9, color="0.72", alpha=.55, linewidth=0, zorder=1)

    # S1' contact residues
    cons = load_cons()
    mmp13 = {r["position"]: r["MMP13"] for r in cons}
    for k, at in prot.items():
        if k[0] != "A" or k[2] != "PHE":
            continue
    pocket = [241, 184, 238, 243, 244, 242, 239, 218, 219, 222, 223, 226, 232, 245]
    seen, px, py = set(), [], []
    for rs in pocket:
        if rs in seen:
            continue
        seen.add(rs)
        hit = [(k, at) for k, at in prot.items() if k[0] == "A" and k[1] == rs and "CA" in at]
        if not hit:
            continue
        p = pr(hit[0][1]["CA"][0], zn0, u, w, v)
        px.append(p[0]); py.append(p[1])

    # translucent footprint of the pocket, so the eye sees a region not a point cloud
    pl_pre = pr(ctr, zn0, u, w, v)
    if px:
        allx = px + [pl_pre[0]]; ally = py + [pl_pre[1]]
        cx, cy = float(np.mean(allx)), float(np.mean(ally))
        rx = (max(allx) - min(allx)) * .62 + 2.2
        ry = (max(ally) - min(ally)) * .62 + 2.2
        ax.add_patch(Ellipse((cx, cy), rx * 2, ry * 2, facecolor="#0072B2",
                             alpha=.09, edgecolor="#0072B2", lw=.5, ls=":", zorder=2))
    ax.scatter(px, py, s=17, color="#0072B2", zorder=5,
               edgecolor="white", linewidth=.4)

    pz = pr(zn0, zn0, u, w, v)
    ax.add_patch(Circle((pz[0], pz[1]), .5, color="#7f8c8d", zorder=6))
    pl = pr(ctr, zn0, u, w, v)
    ax.scatter(pl[0], pl[1], s=30, marker="*", color="#d35400", zorder=7,
               edgecolor="white", linewidth=.4)

    ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("catalytic domain, 18 S1′ positions", fontsize=7, pad=2)
    ax.legend(handles=[
        Line2D([], [], marker="o", ls="", color="#0072B2", ms=3.2, label="S1′ contact"),
        Line2D([], [], marker="*", ls="", color="#d35400", ms=5, label="ligand"),
        Line2D([], [], marker="o", ls="", color="#7f8c8d", ms=4, label="Zn²⁺"),
    ], loc="lower left", frameon=False, fontsize=6, handletextpad=.2,
        borderpad=.1, labelspacing=.25)


# --------------------------------------------------------------- panel b
def panel_b(ax):
    cons = load_cons()
    order = ["MMP14", "MMP2", "MMP9", "MMP13"]
    n = len(cons)
    xs = np.arange(n)

    pct = []
    for r in cons:
        vv = [SCV[r[t]] for t in order]
        pct.append(100.0 * (max(vv) - min(vv)) / min(vv))
    pct = np.array(pct)

    colors = []
    for r, v in zip(cons, pct):
        if r["position"] == "19":
            colors.append("#e59866")
        elif r["verdict"] != "identical":
            colors.append("#f5b041")
        else:
            colors.append("0.80")
    ax.vlines(xs, 0, pct, color=colors, lw=1.0, zorder=2)
    ax.scatter(xs, pct, s=[14 if v == 0 else 32 for v in pct],
               color=colors, edgecolor="white", linewidth=.5, zorder=3)

    ax.axhline(50, color="#B07A12", lw=0.6, ls=(0, (2, 2)), zorder=1)
    ax.text(n - 0.3, 52, "50% criterion", fontsize=6, ha="right", va="bottom",
            color="#B07A12")

    # Zn2+-coordinating histidines at offsets 0, +4, +10 (all identical, zero volume difference)
    zn_idx = [i for i, r in enumerate(cons) if r["position"] in ("0", "4", "10")]
    ax.scatter(zn_idx, np.zeros(len(zn_idx)), marker="D", s=20,
               facecolors="none", edgecolors="#2c3e50", linewidth=.9, zorder=5)

    var = [(i, r, v) for (i, (r, v)) in enumerate(zip(cons, pct))
           if r["verdict"] != "identical"]
    dxs = {"-38": -0.35, "17": -0.42, "19": 0.15, "21": 0.22}
    for i, r, v in var:
        res = "/".join(dict.fromkeys(r[t] for t in order))
        if v == 0:
            res += " (0%)"
        if r["position"] == "19":
            res += " (118%)"
        yy = max(v, 0) + (5 if v >= 110 else 8)
        pos = ("%+d" % int(r["position"])) + (" †" if r["position"] == "19" else "")
        ax.text(i + dxs.get(r["position"], 0.0), yy, "%s\n%s" % (pos, res),
                fontsize=5.8, ha="center", va="bottom", linespacing=1.15,
                color="#8C2D04" if r["position"] == "19" else "0.25")

    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(0, 145)
    ax.set_xticks(xs)
    ax.set_xticklabels([("%s" % int(r["position"]) if int(r["position"]) == 0 else "%+d" % int(r["position"]))
                        + (" †" if r["position"] == "19" else "") for r in cons],
                       rotation=90, fontsize=5.5)
    ax.set_xlabel("S1′ contact position (offset)", fontsize=6.2, labelpad=2)
    ax.set_yticks([0, 50, 100])
    ax.set_ylabel("side-chain volume difference (%)", fontsize=6.2, labelpad=2)
    ax.set_title("S1′ contact positions: 14/18 identical; four same-class",
                 loc="left", fontsize=6.6, pad=3)
    ax.text(0.01, 0.91, "◇ Zn²⁺-coordinating His", transform=ax.transAxes,
            fontsize=5.8, color="0.3", va="top")
    ax.tick_params(axis="both", length=2, width=.5, labelsize=6.0)
    ax.spines[["top", "right"]].set_visible(False)



# --------------------------------------------------------------- panel c/d
def binding_panel(ax, pid, ligid, keyres, title, contact_cut=5.0):
    prot, het, zn = parse(os.path.join(STRUC, f"{pid}.pdb"))
    lig = next(a for k, a in het.items() if k[2] == ligid)
    L = np.array([c for c, e in lig.values()])
    ctr = L.mean(axis=0)
    shell = [c for k, at in prot.items() if k[0] == "A"
             for c, e in at.values() if np.linalg.norm(c - L, axis=1).min() < 15]
    pctr = np.array(shell).mean(axis=0)
    v, u, w = frame(ctr, pctr)
    o = ctr

    for item in keyres:
        rs, rn, lab = item[0], item[1], item[2]
        at = prot.get(("A", rs, rn))
        if not at:
            continue
        for n, (c, e) in at.items():
            for n2, (c2, e2) in lig.items():
                if np.linalg.norm(c - c2) <= contact_cut:
                    p1 = pr(c, o, u, w, v); p2 = pr(c2, o, u, w, v)
                    ax.plot([p1[0], p2[0]], [p1[1], p2[1]], ls=(0, (1.1, 1.5)),
                            color="#95a5a6", lw=.55, zorder=2)

    for item in keyres:
        rs, rn, lab = item[0], item[1], item[2]
        dx, dy = (item[3], item[4]) if len(item) > 4 else (0, -7)
        at = prot.get(("A", rs, rn))
        if not at:
            continue
        bb = {"N", "CA", "C", "O"}
        sc = {n: vv for n, vv in at.items() if n not in bb}
        if "CA" in at:
            sc["CA"] = at["CA"]
        for a, b in blist(sc, tol=.30):
            p1 = pr(sc[a][0], o, u, w, v); p2 = pr(sc[b][0], o, u, w, v)
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color="#0072B2", lw=2.1,
                    zorder=5, solid_capstyle="round")
        pts = np.array([c for c, e in sc.values()])
        pc = pr(pts.mean(axis=0), o, u, w, v)
        ax.annotate(lab, (pc[0], pc[1]), xytext=(dx, dy), textcoords="offset points",
                    fontsize=6, color="#004C6D",
                    ha="center" if dx == 0 else ("left" if dx > 0 else "right"),
                    va="top" if dy < 0 else "bottom", zorder=9,
                    bbox=dict(boxstyle="round,pad=.10", fc="white", ec="none", alpha=.85))

    for a, b in blist(lig):
        p1 = pr(lig[a][0], o, u, w, v); p2 = pr(lig[b][0], o, u, w, v)
        ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color="#b34700", lw=2.5,
                zorder=6, solid_capstyle="round")
    for n, (c, e) in lig.items():
        p = pr(c, o, u, w, v)
        ax.scatter(p[0], p[1], s=11, color=LIG_C.get(e, "#d35400"),
                   edgecolor="white", linewidth=.3, zorder=7)

    if zn:
        pz = pr(zn[0], o, u, w, v)
        ax.add_patch(Circle((pz[0], pz[1]), .34, color="#7f8c8d", zorder=8))
        ax.text(pz[0] - .5, pz[1] + .45, "Zn", fontsize=6, color="#5d6d7e", ha="right")

    ax.set_aspect("equal"); ax.axis("off")
    ## headroom so the top residue labels clear the panel title
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    ax.set_xlim(x0 - .05 * (x1 - x0), x1 + .05 * (x1 - x0))
    ax.set_ylim(y0 - .05 * (y1 - y0), y1 + .22 * (y1 - y0))
    ax.set_title(title, fontsize=7, pad=4)


F7E = {r["target"]: r for r in csv.DictReader(
    open(os.path.join(F7, "F7e_pocket_geometry.csv"), encoding="utf-8-sig"))}


# --------------------------------------------------------------- panel e
def panel_e(ax):
    """Voxel S1' pocket volume and bottleneck radius (F7e; 4 structures)."""
    order = [("MMP14", "#D55E00"), ("MMP2", "#0072B2"),
             ("MMP9", "#009E73"), ("MMP13", "#AA4499")]
    offs = {"MMP14": (10, -8, "left"), "MMP2": (-10, -14, "right"),
            "MMP9": (8, 8, "left"), "MMP13": (-10, -13, "right")}
    for t, col in order:
        r = F7E[t]
        x = float(r["pocket_volume_A3"])
        y = float(r["bottleneck_radius_A"])
        if t == "MMP14":
            ax.scatter(x, y, s=58, facecolor="white", edgecolor=col, lw=1.5, zorder=5)
        else:
            ax.scatter(x, y, s=58, color=col, edgecolor="white", linewidth=.7, zorder=5)
        dx, dy, ha = offs[t]
        ax.annotate("%s (%s)\n%.0f Å³ · %.1f Å" % (t, r["pdb"], x, y),
                    (x, y), xytext=(dx, dy), textcoords="offset points",
                    fontsize=5.9, ha=ha, color=col, fontweight="bold",
                    linespacing=1.15, zorder=6,
                    bbox=dict(boxstyle="round,pad=.14", fc="white",
                              ec="none", alpha=.82),
                    arrowprops=dict(arrowstyle="-", color=col, lw=.55,
                                    shrinkA=0, shrinkB=4, alpha=.8))

    ax.set_xlim(655, 890)
    ax.set_ylim(1.98, 2.93)
    ax.set_xlabel("S1′ pocket volume (Å³; 4 Å shell, 1.4 Å probe)", fontsize=6.4)
    ax.set_ylabel("bottleneck radius (Å)", fontsize=6.4)
    ax.tick_params(labelsize=6, width=.5, length=2)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_title("S1′ pocket geometry: volume vs bottleneck", fontsize=7, pad=4)
    ax.text(0.01, 0.02, "open: 5H0U (ligand-free); filled: holo",
            transform=ax.transAxes, fontsize=5.6, color="0.45", va="bottom")


# ------------------------------------------------------------------- main
TITLES = {"a": "MMP13 · 830C · RS1 (overview)",
          "c": "MMP13 · 830C · RS1 (S1′ site)",
          "d": "MMP9 · 4WZV · E40"}
NOTES = {"a": "blue: 18 S1′ Cα contacts; orange: ligand",
         "c": "Leu184 · Phe241 (S1′)",
         "d": "Leu187 · Tyr245 (S1′)"}


def image_panel(ax, key):
    ax.imshow(plt.imread(os.path.join(OUT, "fig4_pymol_%s.png" % key)))
    ax.set_axis_off()
    ax.text(0.01, 0.99, TITLES[key], transform=ax.transAxes, fontsize=6.2,
            color="0.15", va="top", ha="left",
            bbox=dict(boxstyle="round,pad=.15", fc="white", ec="none", alpha=.88))
    ax.text(0.01, 0.01, NOTES[key], transform=ax.transAxes, fontsize=5.6,
            color="0.35", va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=.15", fc="white", ec="none", alpha=.88))


def main():
    # single panels
    fig, ax = plt.subplots(figsize=(2.6, 2.4)); image_panel(ax, "a")
    fig.savefig(os.path.join(OUT, "fig4_panela.pdf")); fig.savefig(os.path.join(OUT, "fig4_panela.png"), dpi=400); plt.close(fig)

    fig, ax = plt.subplots(figsize=(2.4, 3.0)); panel_b(ax)
    fig.savefig(os.path.join(OUT, "fig4_panelb.pdf")); fig.savefig(os.path.join(OUT, "fig4_panelb.png"), dpi=400); plt.close(fig)

    fig, ax = plt.subplots(figsize=(2.6, 2.5))
    image_panel(ax, "c")
    fig.savefig(os.path.join(OUT, "fig4_panelc.pdf")); fig.savefig(os.path.join(OUT, "fig4_panelc.png"), dpi=400); plt.close(fig)

    fig, ax = plt.subplots(figsize=(2.6, 2.5))
    image_panel(ax, "d")
    fig.savefig(os.path.join(OUT, "fig4_paneld.pdf")); fig.savefig(os.path.join(OUT, "fig4_paneld.png"), dpi=400); plt.close(fig)

    fig, ax = plt.subplots(figsize=(2.6, 2.4)); panel_e(ax)
    fig.savefig(os.path.join(OUT, "fig4_panele.pdf")); fig.savefig(os.path.join(OUT, "fig4_panele.png"), dpi=400); plt.close(fig)

    # composite: 2 columns, a/b on top, c/d middle, e spanning bottom
    fig = plt.figure(figsize=(7.1, 7.0))
    gs = gridspec.GridSpec(3, 2, height_ratios=[1.0, 1.05, 1.0], hspace=.55, wspace=.22)
    ax_a = fig.add_subplot(gs[0, 0]); image_panel(ax_a, "a")
    ax_b = fig.add_subplot(gs[0, 1]); panel_b(ax_b)
    ax_c = fig.add_subplot(gs[1, 0])
    image_panel(ax_c, "c")
    ax_d = fig.add_subplot(gs[1, 1])
    image_panel(ax_d, "d")
    ax_e = fig.add_subplot(gs[2, :]); panel_e(ax_e)

    for lab, ax in zip("abcde", [ax_a, ax_b, ax_c, ax_d, ax_e]):
        ax.text(-.055, 1.15, lab, transform=ax.transAxes, fontsize=11,
                fontweight="bold", va="bottom", ha="right")

    fig.savefig(os.path.join(OUT, "fig4.pdf"))
    fig.savefig(os.path.join(OUT, "fig4.png"), dpi=400)
    plt.close(fig)
    print("wrote fig4.pdf / fig4.png and 5 single panels")


if __name__ == "__main__":
    main()
