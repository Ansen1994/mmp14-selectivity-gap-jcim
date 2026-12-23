## F9-b: clone-level copy-number analysis (the second half of the self-check package)
##
## Question: is the invasion_ecm program / MMP14 restricted to particular
## CopyKAT subclones (=> "target-driven" story), or is it a cell-state property
## that co-varies with clone identity no more than any other program
## (=> "phenotype-anchored + chemical-gap" story)?
##
## Usage: python scripts/f9b_clone_cnv.py
## Input : results/cnv/<tag>/<tag>_copykat_final_results_bin_by_cell.txt
##         results/f9/cell_program_scores.csv      (from scripts/f9b_cell_export.R)
## Output: results/f9/clone_labels.csv
##         results/f9/F9b_clone_summary.csv
##         results/f9/F9b_clone_report.txt
##
## PRE-REGISTERED DECISION RULES (written before the first run):
##   C1  best-k silhouette < 0.15  -> "no resolvable subclone structure", k=1,
##       the sample contributes no clone-level test.
##   C2  any clone < max(20 cells, 5% of sample) -> that k is unusable, fall back.
##   C3  eta2_obs vs 1000 clone-label permutations: z > 2 AND p < 0.05
##       -> the invasion program differs between clones in that sample.
##   C4  invasion eta2 <= median eta2 of the six other programs
##       -> clone restriction is NOT specific to invasion, i.e. it is a general
##          "clone = transcriptional state" effect rather than target biology.
##   C5  >= 50% of resolvable samples satisfy C3 -> clone enrichment exists
##       (R4a direction); otherwise R4b / R4c.
##
## Why permutation and not a parametric ANOVA: clone sizes are wildly unequal
## (28 to 1,275 cells), and a parametric test would report significance that is
## an artefact of the size imbalance. The permutation null keeps the observed
## clone sizes, so the comparison is like-for-like.

import os, sys, time
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform, pdist
from scipy.stats import spearmanr
from sklearn.metrics import silhouette_score, adjusted_rand_score

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CNV = os.path.join(ROOT, "results", "cnv")
OUT = os.path.join(ROOT, "results", "f9")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20260210)

SIL_MIN, MIN_CELLS, MIN_FRAC, NPERM = 0.15, 20, 0.05, 1000
KMAX = 6

sc = pd.read_csv(os.path.join(OUT, "cell_program_scores.csv"))
PROGS = [c for c in sc.columns if c.startswith("sc_")]
INV = "sc_invasion_ecm"
OTHER = [p for p in PROGS if p != INV]


def load_bins(tag, keep_barcodes):
    """Read one CopyKAT bin-by-cell file, keep only the malignant cells."""
    f = os.path.join(CNV, tag, f"{tag}_copykat_final_results_bin_by_cell.txt")
    hdr = [h.strip() for h in open(f).readline().rstrip("\n").split("\t")]
    cells = [c.split(".")[0] for c in hdr[3:]]
    ## keep only the columns of cells that survived into the malignant object;
    ## usecol HAS to be all-names or all-positions, so select by header name
    cols = {hdr[i + 3]: cells[i] for i in range(len(cells)) if cells[i] in keep_barcodes}
    got = list(cols.values())
    df = pd.read_csv(f, sep="\t", usecols=list(cols.keys()) + ["abspos"],
                     dtype=np.float32)
    pos = df["abspos"].to_numpy()
    cellcols = [c for c in df.columns if c != "abspos"]
    X = df[cellcols].to_numpy(dtype=np.float32)             # bins x cells
    order = np.argsort(pos, kind="stable")
    return X[order, :], got, pos[order]


def clone_call(X):
    """Return (k, labels, silhouette, stability_ARI). X = bins x cells."""
    X = X.astype(np.float64)
    X = X - np.median(X, axis=0, keepdims=True)              # per-cell offset
    sd = X.std(axis=1)
    X = X[sd > 0, :]
    Z = (X - X.mean(axis=1, keepdims=True)) / X.std(axis=1, keepdims=True)
    n = Z.shape[1]
    if n < 2 * MIN_CELLS:
        return 1, np.zeros(n, int), np.nan, np.nan
    D = pdist(Z.T, metric="euclidean")
    L = linkage(D, method="ward")
    best = (1, np.zeros(n, int), np.nan)
    for k in range(2, KMAX + 1):
        lab = fcluster(L, k, criterion="maxclust")
        sizes = np.bincount(lab)[1:]
        if sizes.min() < max(MIN_CELLS, MIN_FRAC * n):
            continue
        s = silhouette_score(squareform(D), lab, metric="precomputed")
        if not np.isfinite(best[2]) or s > best[2]:
            best = (k, lab, s)
    k, lab, sil = best
    if k == 1 or sil < SIL_MIN:
        return 1, np.zeros(n, int), sil, np.nan
    ## stability: re-cluster 20 x 80% subsamples at the chosen k and compare each
    ## partition with the reference partition ON THE SUBSAMPLE (same cells, so ARI
    ## is well defined; clustering two disjoint halves would not be).
    aris = []
    for _ in range(20):
        idx = rng.choice(n, size=int(0.8 * n), replace=False)
        Dp = pdist(Z[:, idx].T, metric="euclidean")
        lp = fcluster(linkage(Dp, method="ward"), k, criterion="maxclust")
        aris.append(adjusted_rand_score(lab[idx], lp))
    return k, lab, sil, float(np.mean(aris))


def eta2(y, lab):
    ok = np.isfinite(y)
    y, lab = y[ok], lab[ok]
    if len(np.unique(lab)) < 2:
        return np.nan, 1.0
    gm = y.mean()
    ssb = sum((lab == g).sum() * (y[lab == g].mean() - gm) ** 2 for g in np.unique(lab))
    sst = ((y - gm) ** 2).sum()
    return ssb / sst, len(y)


def perm_test(y, lab, obs, nperm=NPERM):
    ok = np.isfinite(y)
    y, lab = y[ok], lab[ok]
    null = np.empty(nperm)
    for i in range(nperm):
        null[i] = eta2(y, rng.permutation(lab))[0]
    p = (np.sum(null >= obs) + 1) / (nperm + 1)
    z = (obs - null.mean()) / (null.std(ddof=1) + 1e-12)
    return p, z, null.mean(), np.quantile(null, 0.95)


rows, labels_out, details = [], [], []
t0 = time.time()
for tag in sorted(sc.tag.unique()):
    sub = sc[sc.tag == tag].reset_index(drop=True)
    keep = set(sub.barcode)
    X, got, pos = load_bins(tag, keep)
    ## align: keep the Seurat cell order, take the matching CNV column
    gmap = {b: i for i, b in enumerate(got)}
    present = [b for b in sub.barcode if b in gmap]
    miss = len(sub) - len(present)
    X = X[:, [gmap[b] for b in present]]
    sub = sub.set_index("barcode").loc[present].reset_index()
    k, lab, sil, ari = clone_call(X)
    n = len(sub)
    lab = np.unique(lab, return_inverse=True)[1] + 1      # relabel 1..k
    if len(np.unique(lab)) != k:
        k = len(np.unique(lab))
    mono = bool(np.all(np.diff(pos) >= 0))
    print(f"{tag:9s} cells={n:4d} matched={n:4d} miss={miss} k={k} sil={sil:.3f} "
          f"ARI={ari if ari==ari else float('nan'):.3f} bins={X.shape[0]} sorted={mono} "
          f"[{time.time()-t0:.0f}s]")

    lab_out = lab if k > 1 else np.ones(n, int)
    for i in range(n):
        labels_out.append(dict(cell=sub.cell[i], tag=tag, patient=sub.patient[i],
                               barcode=sub.barcode[i], clone=int(lab_out[i]),
                               k=int(k), silhouette=sil, stability_ari=ari))

    rec = dict(tag=tag, patient=sub.patient.iloc[0], n_cells=n, k=int(k),
               silhouette=round(float(sil), 4) if sil == sil else np.nan,
               stability_ari=round(float(ari), 4) if ari == ari else np.nan,
               bin_monotonic=mono, n_missing_cnv=miss,
               clone_sizes=";".join(str(int(s)) for s in
                                    np.bincount(lab_out)[1:]) if k > 1 else "1")
    if k > 1:
        e_inv, _ = eta2(sub[INV].to_numpy(), lab_out)
        p_inv, z_inv, m0, m95 = perm_test(sub[INV].to_numpy(), lab_out, e_inv)
        rec.update(eta2_invasion=round(e_inv, 4), p_inv=round(p_inv, 4),
                   z_inv=round(z_inv, 2), eta2_null_mean=round(m0, 4),
                   eta2_null_p95=round(float(m95), 4))
        e_mmp, _ = eta2(sub["MMP14"].to_numpy(), lab_out)
        p_mmp, z_mmp, _, _ = perm_test(sub["MMP14"].to_numpy(), lab_out, e_mmp)
        rec.update(eta2_MMP14=round(e_mmp, 4), p_MMP14=round(p_mmp, 4),
                   z_MMP14=round(z_mmp, 2))
        for pr in OTHER:
            e, _ = eta2(sub[pr].to_numpy(), lab_out)
            rec["eta2_" + pr.replace("sc_", "")] = round(e, 4)
        others = [rec["eta2_" + pr.replace("sc_", "")] for pr in OTHER]
        rec["eta2_other_median"] = round(float(np.nanmedian(others)), 4)
        rec["C3"] = bool(z_inv > 2 and p_inv < 0.05)
        rec["C4"] = bool(e_inv <= np.nanmedian(others))
        ## per-clone means, for the descriptive table
        gm = sub.groupby(lab_out)[[INV, "MMP14"]].mean()
        gm["n"] = np.bincount(lab_out)[1:]
        details.append((tag, gm))
        rho = spearmanr(sub[INV], sub["MMP14"]).statistic
        rec["spearman_inv_MMP14"] = round(float(rho), 3)
    else:
        rec.update(eta2_invasion=np.nan, p_inv=np.nan, z_inv=np.nan, C3=False, C4=False)
    rows.append(rec)

summ = pd.DataFrame(rows)
summ.to_csv(os.path.join(OUT, "F9b_clone_summary.csv"), index=False)
pd.DataFrame(labels_out).to_csv(os.path.join(OUT, "clone_labels.csv"), index=False)

## ---------------- report ----------------
L = []
A = L.append
A("=" * 78)
A("F9-b  克隆层拷贝数分析（CopyKAT bin 层，恶性细胞）")
A("=" * 78)
A(f"样本 {len(summ)}｜病人 {summ.patient.nunique()}｜细胞 {summ.n_cells.sum()}｜"
  f"置换 {NPERM} 次｜bin 单调性全部正确: {bool(summ.bin_monotonic.all())}")
A(f"可分辨克隆结构（k>1 且 silhouette>={SIL_MIN}）的样本: "
  f"{int((summ.k > 1).sum())}/{len(summ)}")
A("")
A("-- 每样本克隆调用 --")
show = ["tag", "n_cells", "k", "silhouette", "stability_ari", "clone_sizes"]
A(summ[show].to_string(index=False))
res = summ[summ.k > 1]
if len(res):
    A("")
    A("-- 克隆是否解释侵袭程序（η² 与置换零分布）--")
    cols = ["tag", "eta2_invasion", "eta2_null_mean", "eta2_null_p95", "z_inv",
            "p_inv", "eta2_other_median", "C3", "C4"]
    A(res[cols].to_string(index=False))
    A("")
    A("-- 各程序的 η²（克隆解释度），按样本 --")
    ecols = ["tag", "eta2_invasion"] + ["eta2_" + p.replace("sc_", "") for p in OTHER]
    A(res[[c for c in ecols if c in res.columns]].to_string(index=False))
    A("")
    A("-- MMP14 的克隆解释度 --")
    A(res[["tag", "eta2_MMP14", "z_MMP14", "p_MMP14", "spearman_inv_MMP14"]]
      .to_string(index=False))
    nC3, nC4 = int(res.C3.sum()), int(res.C4.sum())
    A("")
    A("-- 规则判定 --")
    A(f"  C3 成立的样本: {nC3}/{len(res)}  (需 >= {int(np.ceil(len(res)/2))} 才算克隆富集)")
    A(f"  C4 成立的样本（侵袭 η² 不高于其他程序中位数）: {nC4}/{len(res)}")
    A("")
    A("-- 各样本内克隆均值（侵袭分数 / MMP14 / 细胞数）--")
    for tag, gm in details:
        A(f"  [{tag}]")
        for cl, r in gm.iterrows():
            A(f"    克隆 {cl}: n={int(r['n']):4d}  侵袭={r[INV]:+.3f}  MMP14={r['MMP14']:.3f}")
else:
    A("")
    A("  所有样本均无可分辨亚克隆结构 → 克隆层不提供任何检验，R4a 自动出局。")
A("")
A("-- 读法要点 --")
A("  1. η² 是克隆标签解释的方差比例；零分布来自 1000 次克隆标签置换，")
A("     保住真实克隆大小，因此大克隆不会被误判为显著。")
A("  2. C4 是内部控制：若侵袭程序的 η² 与增殖/干扰素等其他程序持平，")
A("     说明「克隆差异」是普遍的转录状态差异，不是侵袭程序特有。")
A("  3. silhouette<0.15 的样本被判为无结构；这类样本的 k 不能当亚克隆写进论文。")
txt = "\n".join(L)
open(os.path.join(OUT, "F9b_clone_report.txt"), "w", encoding="utf-8").write(txt + "\n")
print("\n" + txt)
