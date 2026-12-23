"""Composition + key-gene diagnostic for GSE266330 samples.

Answers two questions per sample:
  1. What is the cell composition (epithelial / immune / fibroblast / endothelial)?
  2. Which lineage markers are actually detected, and at what level?

Pure stdlib. Usage: python scripts/diag_composition.py <root> <TAG> [...]
"""
import gzip
import math
import os
import sys

MIN_UMI = 300

COMPARTMENT = {
    "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "CDH1"],
    "immune": ["PTPRC", "CD3D", "CD3E", "CD2", "MS4A1", "CD79A", "MZB1", "JCHAIN",
               "CD68", "CD14", "LYZ", "AIF1", "C1QA", "NKG7", "GNLY"],
    "fibroblast": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "THY1"],
    "endothelial": ["PECAM1", "VWF", "CDH5", "PLVAP", "KDR"],
    "erythroid": ["HBB", "HBA1", "HBA2", "ALAS2"],
    "osteoclast": ["ACP5", "CTSK", "MMP9", "NFATC1", "CALCR", "ATP6V0D2"],
}

KEY = ["ESR1", "PGR", "GATA3", "FOXA1", "TFF1", "TFF3", "PRLR", "CPB1",
       "SCGB2A2", "SCGB1D2", "MUCL1", "GABRP", "ERBB2", "AR",
       "EPCAM", "KRT8", "KRT18", "KRT19", "KRT5", "KRT14", "TP63",
       "NKX2-1", "NAPSA", "SFTPB", "SFTPC", "SLC34A2", "SCGB3A2",
       "ASCL1", "INSM1", "NCAM1", "CHGA", "SYP", "DLL3", "RESP18",
       "PAX8", "PAX2", "CA9", "NDUFA4L2",
       "KLK3", "NKX3-1", "TG", "TPO", "CDX2", "KRT20", "CEACAM5",
       "SOX2", "KRT6A", "KRT17",
       "MKI67", "TOP2A", "COL1A1", "PTPRC"]

WANTED = set(KEY)
for _v in COMPARTMENT.values():
    WANTED.update(_v)


def find_one(d, sufs):
    for s in sufs:
        for n in sorted(os.listdir(d)):
            if n == s or n.endswith("_" + s):
                return os.path.join(d, n)
    return None


def load_features(p):
    out = []
    with gzip.open(p, "rt") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                out.append(parts[1])
    return out


def main():
    root = sys.argv[1]
    tags = sys.argv[2:]
    for tag in tags:
        d = os.path.join(root, tag)
        feats = find_one(d, ["features.tsv.gz", "genes.tsv.gz"])
        mtx = find_one(d, ["matrix.mtx.gz"])
        if not feats or not mtx:
            print("MISSING in %s" % d, file=sys.stderr)
            continue
        symbols = load_features(feats)
        gid = {}
        for i, s in enumerate(symbols, 1):
            if s in WANTED and s not in gid:
                gid[s] = i

        # pass 1: totals for every gene (need global gene ranking too)
        totals = {}
        gene_sum = {}
        gene_pos = {}
        with gzip.open(mtx, "rt") as fh:
            hdr = False
            for line in fh:
                if line[0] == "%":
                    continue
                if not hdr:
                    hdr = True
                    continue
                a, b, c = line.split()
                gi = int(a)
                ci = int(b)
                v = float(c)
                totals[ci] = totals.get(ci, 0.0) + v
                gene_sum[gi] = gene_sum.get(gi, 0.0) + v
                if v > 0:
                    gene_pos[gi] = gene_pos.get(gi, 0) + 1

        # pass 2: store key/compartment values normalised
        want = set(gid.values())
        store = {g: {} for g in want}
        with gzip.open(mtx, "rt") as fh:
            hdr = False
            for line in fh:
                if line[0] == "%":
                    continue
                if not hdr:
                    hdr = True
                    continue
                a, b, c = line.split()
                gi = int(a)
                if gi in want:
                    store[gi][int(b)] = float(c)

        keep = {c: t for c, t in totals.items() if t >= MIN_UMI}
        print("=== %s  cells=%d  median_UMI=%.0f"
              % (tag, len(keep), sorted(keep.values())[len(keep) // 2]))

        def cpm(g, c):
            v = store[g].get(c, 0.0)
            return v / keep[c] * 10000.0 if v > 0 else 0.0

        # compartment: fraction of cells with any marker > 0
        for comp, genes in COMPARTMENT.items():
            gset = [gid[g] for g in genes if g in gid]
            if not gset:
                continue
            hit = 0
            for c in keep:
                n = sum(1 for g in gset if store[g].get(c, 0.0) > 0)
                if n >= 2:
                    hit += 1
            print("    %-12s %5.1f%% of cells (>=2 markers)" % (comp, 100.0 * hit / len(keep)))

        # key genes
        rows = []
        for g in KEY:
            if g not in gid:
                continue
            gg = gid[g]
            ls = [math.log1p(cpm(gg, c)) for c in keep]
            rows.append((g, sum(ls) / len(ls), 100.0 * sum(1 for v in ls if v > 0) / len(ls)))
        rows.sort(key=lambda x: -x[1])
        print("    --- key lineage genes (mean log1p CPM, %% expressing) ---")
        for g, m, p in rows:
            if m < 0.05:
                continue
            print("      %-10s %5.2f  %5.1f%%" % (g, m, p))

        # global top genes
        ncell = max(totals.values()) and len(totals)
        top = sorted(gene_sum.items(), key=lambda kv: -kv[1])[:25]
        print("    --- top 25 genes by total UMI ---")
        print("      " + ", ".join("%s(%.0f%%)" % (symbols[g - 1], 100.0 * gene_pos.get(g, 0) / len(keep))
                                   for g, _ in top))
        print("")


if __name__ == "__main__":
    main()
