#!/usr/bin/env python3
"""P0-2a step 1: build a compact cache from the GSE176078 single-cell matrix.

The deposited matrix is 29,733 genes x 100,064 cells with 178 million non-zeros
(2.3 GB of text). scanpy is not installed here, and mmread of that size needs
several GB of RAM, so this reads the file in chunks with pandas and keeps only
what the analysis needs:

  * the library size of every cell, which is what normalisation requires, and
  * the counts of the ~90 genes that make up the seven programs.

Nothing else is retained. The cache is a few tens of MB, so step 2 can be re-run
and re-edited without paying the parse cost again.

Deduplicated symbols: a symbol that maps to several rows contributes the sum of
those rows, which is the same rule the discovery cohort used.
"""
import os
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "data/GSE176078/Wu_etal_2021_BRCA_scRNASeq")
MTX = os.path.join(D, "count_matrix_sparse.mtx")
GENES = os.path.join(D, "count_matrix_genes.tsv")
BARCODES = os.path.join(D, "count_matrix_barcodes.tsv")
OUT = os.path.join(ROOT, "results/f9")
os.makedirs(OUT, exist_ok=True)

PROGRAMS = {
    "invasion_ecm": ["MMP1", "MMP7", "MMP9", "MMP11", "MMP13", "MMP14", "MMP2", "PLAU",
                     "PLAUR", "SERPINE1", "CTSK", "CTSS", "CTSB", "ADAM12", "ADAMTS1",
                     "COL11A1", "COL5A1", "COL1A1", "COL1A2", "COL3A1", "FN1", "TNC",
                     "POSTN", "TGFBI", "LOX", "LOXL2", "SPARC", "VCAN", "ITGB3", "ITGA5"],
    "emt": ["VIM", "CDH2", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1", "TWIST2", "FN1",
            "AXL", "TGFB1", "PRRX1"],
    "osteomimicry": ["IBSP", "SPP1", "BGLAP", "ALPL", "RUNX2", "SP7", "MMP13", "PTH1R", "ANKH"],
    "proliferation": ["MKI67", "TOP2A", "PCNA", "CCNB1", "CCNA2", "BUB1", "AURKA",
                      "PLK1", "TYMS", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7"],
    "hypoxia": ["VEGFA", "SLC2A1", "LDHA", "PGK1", "HIF1A", "CA9", "ANGPTL4", "BNIP3", "PDK1"],
    "ifn_response": ["STAT1", "IRF1", "ISG15", "MX1", "OAS1", "IFIT1", "IFIT3"],
    "basal_stem": ["KRT17", "KRT6A", "KRT14", "KRT5", "CD44", "PROM1", "TP63"],
}

want = sorted({g for gs in PROGRAMS.values() for g in gs})
genes = pd.read_csv(GENES, header=None, sep="\t")[0].astype(str).values
barcodes = pd.read_csv(BARCODES, header=None, sep="\t")[0].astype(str).values
n_cells = len(barcodes)
print("matrix declared: %d genes x %d cells" % (len(genes), n_cells))

## row indices in the .mtx are 1-based
rows_of = {}
for sym in want:
    idx = np.where(genes == sym)[0]
    if idx.size:
        rows_of[sym] = idx + 1
missing = [g for g in want if g not in rows_of]
print("program genes present: %d/%d  missing: %s"
      % (len(rows_of), len(want), ",".join(missing) if missing else "none"))

keep = np.unique(np.concatenate(list(rows_of.values())))
keep_map = -np.ones(int(keep.max()) + 1, dtype=np.int32)
keep_map[keep] = np.arange(keep.size, dtype=np.int32)
col_of = {s: np.array([keep_map[r] for r in v], dtype=np.int32) for s, v in rows_of.items()}

## A single pass over the chunks. An earlier version wrapped this in
## `while True: for df in read_csv(...)`, which never terminates: once the file
## is exhausted the generator yields nothing, the loop body never runs, and the
## `stop` flag is never set, so it spins on empty chunks at full CPU forever.
## Iterating the chunk generator directly cannot fail that way, and the row count
## is asserted at the end instead.
with open(MTX) as f:
    f.readline()
    dims = f.readline().split()
    f.readline()
    n_g, n_c, n_nz = int(dims[0]), int(dims[1]), int(dims[2])
    assert n_g == len(genes) and n_c == n_cells, "matrix header disagrees with the index files"
    print("header ok: %d genes x %d cells, %d non-zeros" % (n_g, n_c, n_nz), flush=True)

    lib = np.zeros(n_c, dtype=np.int64)
    gi_all, ci_all, v_all = [], [], []
    CH = 8_000_000
    done = 0
    for df in pd.read_csv(f, sep=" ", header=None, names=["g", "c", "v"],
                          dtype={"g": np.int32, "c": np.int32, "v": np.int32},
                          chunksize=CH, engine="c"):
        if df.empty:
            continue
        lib += np.bincount(df["c"].values - 1,
                           weights=df["v"].values.astype(np.float64),
                           minlength=n_c).astype(np.int64)
        sel = df.loc[df["g"].isin(keep)]
        if len(sel):
            gi_all.append(keep_map[sel["g"].values])
            ci_all.append(sel["c"].values - 1)
            v_all.append(sel["v"].values.astype(np.float32))
        done += len(df)
        print("  %d / %d rows (%.0f%%)" % (done, n_nz, 100.0 * done / n_nz), flush=True)
    ## The deposited file is internally inconsistent: `wc -l` gives 177,994,138
    ## lines = 3 header lines + 177,994,135 data rows, while the header declares
    ## 177,994,136 non-zeros. The gene and cell dimensions agree with the index
    ## files, so only the nnz count is wrong. Recorded rather than asserted: the
    ## one-row difference cannot be a parse failure, since a missed chunk boundary
    ## would lose eight million rows, not one.
    if done != n_nz:
        print("NOTE: header declares %d non-zeros, file carries %d data rows "
              "(headline count is off by %d; dimensions agree with the index files)"
              % (n_nz, done, n_nz - done), flush=True)
    assert abs(done - n_nz) <= 1, "parsed %d rows against %d declared" % (done, n_nz)

gi = np.concatenate(gi_all)
ci = np.concatenate(ci_all)
vv = np.concatenate(v_all)
print("rows parsed: %d ; program-gene entries kept: %d" % (done, gi.size))

M = sparse.csr_matrix((vv, (ci, gi)), shape=(n_c, keep.size), dtype=np.float32)
print("cache matrix: %d cells x %d genes nnz=%d" % (M.shape[0], M.shape[1], M.nnz))

np.savez_compressed(os.path.join(OUT, "sec_sc_cache.npz"),
                    lib=lib, keep=keep,
                    symbols=np.array([s for s in want if s in rows_of], dtype=object),
                    data=M.data, indices=M.indices, indptr=M.indptr, shape=np.array(M.shape))
with open(os.path.join(OUT, "sec_sc_symbols.tsv"), "w") as f:
    ## the column order of the cache is the order of `keep`, which is sorted by
    ## gene row, not by symbol; record the mapping explicitly instead of assuming
    for k, r in enumerate(keep):
        syms = [s for s, v in rows_of.items() if r in v]
        f.write("%d\t%s\n" % (k, ";".join(syms)))
np.savez_compressed(os.path.join(OUT, "sec_sc_lib.npz"), lib=lib, barcodes=barcodes)
print("wrote results/f9/sec_sc_cache.npz and sec_sc_lib.npz")
