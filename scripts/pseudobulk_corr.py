"""Whole-transcriptome pseudobulk correlation between GSE266330 samples.

Motivation: in biopsies with <10% tumour content a 10-gene marker panel is too
noisy to assign a lineage. Pseudobulk over the epithelial gate uses every gene,
which is far more sensitive. Because all samples here are bone metastases, the
shared "bone marrow ambient" component is partly controlled for.

Excludes cell-hashing tags (CMO*) from the CPM denominator.

Usage: python scripts/pseudobulk_corr.py <root> <TAG> [<TAG> ...]
"""
import gzip
import math
import os
import sys

MIN_UMI = 500
EPI_GATE = ["EPCAM", "KRT8", "KRT18", "KRT19"]
NEG_GATE = ["PTPRC", "COL1A1", "PECAM1", "MZB1", "JCHAIN"]
MAX_CELLS = 800


def find_one(d, sufs):
    for s in sufs:
        for n in sorted(os.listdir(d)):
            if n == s or n.endswith("_" + s):
                return os.path.join(d, n)
    return None


def load_features(p):
    syms, real = [], []
    with gzip.open(p, "rt") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            syms.append(parts[1])
            kind = parts[2] if len(parts) > 2 else "Gene Expression"
            real.append(kind == "Gene Expression" and not parts[1].startswith("CMO"))
    return syms, real


def pseudobulk(d, tag):
    feats = find_one(d, ["features.tsv.gz", "genes.tsv.gz"])
    mtx = find_one(d, ["matrix.mtx.gz"])
    if not (feats and mtx):
        return None
    syms, real = load_features(feats)
    real_gid = {i for i, r in enumerate(real, start=1) if r}
    gid_of = {}
    for i, s in enumerate(syms, start=1):
        if s in EPI_GATE or s in NEG_GATE:
            gid_of.setdefault(s, i)

    # pass 1: totals (genes only) + gate gene values
    totals, gate = {}, {}
    with gzip.open(mtx, "rt") as fh:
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
            if gi in gid_of.values():
                gate.setdefault(gi, {})[ci] = v
    keep = {c: t for c, t in totals.items() if t >= MIN_UMI}
    pos = [gid_of[g] for g in EPI_GATE if g in gid_of]
    neg = [gid_of[g] for g in NEG_GATE if g in gid_of]
    epi = []
    for c in keep:
        if sum(1 for g in pos if gate.get(g, {}).get(c, 0.0) > 0) < 1:
            continue
        if sum(1 for g in neg if gate.get(g, {}).get(c, 0.0) > 0) >= 2:
            continue
        epi.append(c)
    epi = epi[:MAX_CELLS]
    if not epi:
        return None
    eset = set(epi)

    # pass 2: sum counts per gene over gated cells
    sums = {}
    grand = 0.0
    with gzip.open(mtx, "rt") as fh:
        hdr = False
        for line in fh:
            if line[0] == "%":
                continue
            if not hdr:
                hdr = True
                continue
            a, b, c = line.split()
            gi, ci, v = int(a), int(b), float(c)
            if gi not in real_gid or ci not in eset:
                continue
            sums[gi] = sums.get(gi, 0.0) + v
            grand += v
    prof = {}
    for gi, s in sums.items():
        prof[syms[gi - 1]] = math.log1p(s / grand * 1e6)
    print("  %-9s epithelial_cells=%-4d genes_detected=%d" % (tag, len(epi), len(prof)),
          file=sys.stderr)
    return prof


def pearson(a, b):
    genes = [g for g in a if g in b]
    if len(genes) < 100:
        return float("nan"), 0
    xs = [a[g] for g in genes]
    ys = [b[g] for g in genes]
    n = len(genes)
    mx, my = sum(xs) / n, sum(ys) / n
    sx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    sy = math.sqrt(sum((y - my) ** 2 for y in ys))
    if sx == 0 or sy == 0:
        return float("nan"), n
    cov = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return cov / (sx * sy), n


def main():
    root = sys.argv[1]
    tags = sys.argv[2:]
    profs = {}
    for t in tags:
        p = pseudobulk(os.path.join(root, t), t)
        if p:
            profs[t] = p
    names = [t for t in tags if t in profs]
    if len(names) < 2:
        print("not enough samples")
        return
    w = max(len(n) for n in names) + 2
    print(" " * w + "".join("%10s" % n for n in names))
    for a in names:
        row = "%-*s" % (w, a)
        for b in names:
            r, n = pearson(profs[a], profs[b])
            row += "%10.3f" % r
        print(row)


if __name__ == "__main__":
    main()
