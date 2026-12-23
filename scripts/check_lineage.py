"""Lineage marker check for GSE266330 samples (pure stdlib, no scipy).

Key details handled:
  * features.tsv.gz contains cell-hashing tags (CMO301..311) in addition to genes.
    Those rows are excluded from the CPM denominator, otherwise samples with more
    hashtags are systematically deflated and cannot be compared.
  * Lineage is scored on an ABSOLUTE epithelial gate, because the tumour fraction
    in these biopsies ranges from ~5% to ~25% and a top-N quantile gate can end up
    filled with plasma cells / fibroblasts.
  * Reports the number of gated cells; if it is too small the lineage call is
    declared INSUFFICIENT rather than guessed.

Usage: python scripts/check_lineage.py <samples_root> <TAG> [<TAG> ...]
"""
import gzip
import json
import math
import os
import sys

MIN_UMI = 500
MIN_EPI_CELLS = 30          # below this, lineage cannot be called
MAX_EPI_CELLS = 1500        # cap so one large sample cannot dominate the printout

PANELS = {
    "breast_luminal": ["ESR1", "PGR", "GATA3", "FOXA1", "TFF1", "TFF3", "PRLR",
                       "CPB1", "AR", "ERBB2", "AGR3"],
    "breast_specific": ["SCGB2A2", "SCGB1D2", "MUCL1", "TBC1D9", "GABRP", "ANKRD30A"],
    "breast_basal": ["KRT5", "KRT14", "KRT17", "TP63", "MIA", "LAMB3"],
    "lung_adeno": ["NKX2-1", "NAPSA", "SFTPB", "SFTPC", "SLC34A2", "MUC1",
                   "CEACAM6", "SCGB3A2", "SFTA2", "LAMP3"],
    "neuroendocrine": ["ASCL1", "INSM1", "NCAM1", "SYP", "CHGA", "CHGB", "DLL3",
                       "NEUROD1", "SCG3", "PCSK1N", "RESP18", "SLC18A2", "ST18"],
    "squamous": ["SOX2", "FGFR1", "KRT6A", "KRT6B", "PKP1", "DSC3"],
    "kidney": ["PAX8", "PAX2", "CA9", "NDUFA4L2", "KCNJ1", "SLC34A1", "UMOD"],
    "prostate": ["KLK3", "KLK2", "NKX3-1", "ACPP", "HOXB13"],
    "thyroid": ["TG", "TPO", "TSHR", "SLC5A5", "DIO1"],
    "colon": ["CDX2", "KRT20", "CEACAM5", "VIL1"],
    "epithelial_core": ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "CDH1"],
    "stroma_immune": ["PTPRC", "CD3D", "CD68", "COL1A1", "PECAM1", "LYZ",
                      "MZB1", "IGKC"],
}

EPI_GATE = ["EPCAM", "KRT8", "KRT18", "KRT19"]
NEG_GATE = ["PTPRC", "COL1A1", "PECAM1", "MZB1", "JCHAIN"]

WANTED = set()
for _g in PANELS.values():
    WANTED.update(_g)
WANTED.update(EPI_GATE)
WANTED.update(NEG_GATE)


def find_one(d, sufs):
    for s in sufs:
        for n in sorted(os.listdir(d)):
            if n == s or n.endswith("_" + s):
                return os.path.join(d, n)
    return None


def load_features(p):
    """Returns (symbols, is_real_gene) parallel lists."""
    syms, real = [], []
    with gzip.open(p, "rt") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            name = parts[1]
            kind = parts[2] if len(parts) > 2 else "Gene Expression"
            syms.append(name)
            real.append(kind == "Gene Expression" and not name.startswith("CMO"))
    return syms, real


def read_mtx(mtx_path, want_gid, real_gid):
    totals, store = {}, {g: {} for g in want_gid}
    with gzip.open(mtx_path, "rt") as fh:
        hdr = False
        for line in fh:
            if line[0] == "%":
                continue
            if not hdr:
                hdr = True
                continue
            a, b, c = line.split()
            gi, ci, v = int(a), int(b), float(c)
            if gi in real_gid:
                totals[ci] = totals.get(ci, 0.0) + v
            if gi in store:
                store[gi][ci] = v
    return totals, store


def analyse(sample_dir, tag):
    feats = find_one(sample_dir, ["features.tsv.gz", "genes.tsv.gz"])
    bars = find_one(sample_dir, ["barcodes.tsv.gz"])
    mtx = find_one(sample_dir, ["matrix.mtx.gz"])
    if not (feats and bars and mtx):
        print("MISSING file in %s" % sample_dir, file=sys.stderr)
        return None

    symbols, real = load_features(feats)
    gid_of, real_gid = {}, set()
    for i, (s, r) in enumerate(zip(symbols, real), start=1):
        if r:
            real_gid.add(i)
        if s in WANTED and s not in gid_of:
            gid_of[s] = i

    totals, store = read_mtx(mtx, set(gid_of.values()), real_gid)
    keep = {c: t for c, t in totals.items() if t >= MIN_UMI}
    if not keep:
        print("NO CELLS PASS UMI FILTER in %s" % tag, file=sys.stderr)
        return None

    def logcpm(g, c):
        v = store[g].get(c, 0.0)
        return math.log1p(v / keep[c] * 10000.0) if v > 0 else 0.0

    pos = [gid_of[g] for g in EPI_GATE if g in gid_of]
    neg = [gid_of[g] for g in NEG_GATE if g in gid_of]

    epi = []
    for c in keep:
        n_pos = sum(1 for g in pos if store[g].get(c, 0.0) > 0)
        if n_pos < 1:
            continue
        n_neg = sum(1 for g in neg if store[g].get(c, 0.0) > 0)
        if n_neg >= 2:
            continue
        epi.append(c)
    gated = epi[:MAX_EPI_CELLS]

    res = {
        "tag": tag,
        "n_cells": len(keep),
        "median_umi": sorted(keep.values())[len(keep) // 2],
        "n_epithelial": len(epi),
        "n_scored": len(gated),
        "verdict": "INSUFFICIENT" if len(epi) < MIN_EPI_CELLS else "CALLABLE",
    }
    if gated:
        means, pcts = {}, {}
        for panel, genes in PANELS.items():
            vals, pv = [], []
            for g in genes:
                if g not in gid_of:
                    continue
                gg = gid_of[g]
                ls = [logcpm(gg, c) for c in gated]
                vals.append(sum(ls) / len(ls))
                pv.append(100.0 * sum(1 for v in ls if v > 0) / len(ls))
            if vals:
                means[panel] = sum(vals) / len(vals)
                pcts[panel] = sum(pv) / len(pv)
        res["panel_mean"], res["panel_pct"] = means, pcts
    return res


def main():
    root = sys.argv[1]
    out = {}
    for tag in sys.argv[2:]:
        r = analyse(os.path.join(root, tag), tag)
        if r is None:
            continue
        out[tag] = r
        print("=== %-9s cells=%-5d median_UMI=%-7.0f epithelial=%-4d %s"
              % (tag, r["n_cells"], r["median_umi"], r["n_epithelial"], r["verdict"]))
        if "panel_mean" in r:
            for panel, m in sorted(r["panel_mean"].items(), key=lambda kv: -kv[1]):
                print("    %-17s %5.2f   pct>0=%5.1f%%" % (panel, m, r["panel_pct"][panel]))
        print("")
    with open(os.path.join(root, "lineage_check.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
