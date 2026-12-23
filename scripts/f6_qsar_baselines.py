#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
F6 baselines + scaffold GroupKFold + assay-type sensitivity (reviewer D4).

Outputs
  results/f6/F6_baselines_gkf.csv        per-fold GroupKFold metrics
  results/f6/F6_baselines_summary.json   all scalars
  results/f6/F6_baselines_report.md

Usage: python scripts/f6_qsar_baselines.py
"""
import json
import os
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.cross_decomposition import PLSRegression
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import RidgeCV
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")
SEED = 42
OUT = os.path.join("results", "f6")


def features(mols):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    fps = [gen.GetFingerprint(m) for m in mols]
    Xfp = np.array([[b for b in fp] for fp in fps], dtype=np.float64)
    rows, names = [], None
    for m in mols:
        d = Descriptors.CalcMolDescriptors(m)
        if names is None:
            names = [k for k, v in d.items() if isinstance(v, (int, float))]
        rows.append([float(d[k]) for k in names])
    D = np.array(rows)
    keep = [i for i in range(D.shape[1])
            if np.all(np.isfinite(D[:, i])) and np.std(D[:, i]) > 0]
    return D[:, keep], Xfp, [names[i] for i in keep], fps


def scaffold_split(scaf, n, seed_frac=0.2):
    """Exactly the f6_qsar.py greedy largest-scaffold split."""
    from collections import defaultdict
    groups = defaultdict(list)
    for i, s in enumerate(scaf):
        groups[s].append(i)
    order = sorted(groups.values(), key=len, reverse=True)
    n_test_target = int(round(seed_frac * n))
    test_idx, train_idx = [], []
    for g in order:
        if len(test_idx) + len(g) <= n_test_target or not test_idx:
            test_idx.extend(g)
        else:
            train_idx.extend(g)
    return np.array(sorted(train_idx)), np.array(sorted(test_idx))


def m(y, p):
    return dict(R2=round(float(r2_score(y, p)), 3),
                RMSE=round(float(np.sqrt(mean_squared_error(y, p))), 3),
                MAE=round(float(mean_absolute_error(y, p)), 3), n=int(len(y)))


def main():
    cur = pd.read_csv(os.path.join(OUT, "mmp14_curated.csv"), encoding="utf-8-sig")
    mols, smis, y = [], [], []
    for _, r in cur.iterrows():
        mm = Chem.MolFromSmiles(r["smiles"])
        if mm is None:
            continue
        mols.append(mm)
        smis.append(r["smiles"])
        y.append(float(r["pIC50"]))
    y = np.array(y)
    n = len(y)
    assert n == 721

    D, Xfp, names, fps = features(mols)
    print("desc", D.shape[1], "n", n)
    assert D.shape[1] == 195

    scaf = []
    for mm, s in zip(mols, smis):
        try:
            ss = MurckoScaffold.MurckoScaffoldSmiles(mol=mm)
        except Exception:
            ss = ""
        scaf.append(ss or "NONE")
    tr, te = scaffold_split(scaf, n)
    print("split", len(tr), len(te))
    assert len(tr) == 577 and len(te) == 144

    # ---------- reproduce main model on the held-out split ----------
    sc = StandardScaler().fit(D[tr])
    Xtr = np.hstack([sc.transform(D[tr]), Xfp[tr]])
    Xte = np.hstack([sc.transform(D[te]), Xfp[te]])
    rf = RandomForestRegressor(n_estimators=500, min_samples_leaf=2,
                               random_state=SEED, n_jobs=-1)
    rf.fit(Xtr, y[tr])
    prf = rf.predict(Xte)
    # Linear models on scaled descriptors: clip z to ±10.  One macrocyclic
    # molecule has an Ipc descriptor ~10^21, which is ~6,300 SD from the
    # training mean and makes unclipped PLS/Ridge predictions explode
    # (fold 4 of the GroupKFold, R² −483).  Clipping only affects linear
    # models; RF is unaffected by monotone per-feature clipping.
    CLIP = 10.0
    ztr = np.clip(sc.transform(D[tr]), -CLIP, CLIP)
    zte = np.clip(sc.transform(D[te]), -CLIP, CLIP)
    pls = PLSRegression(n_components=8, scale=False)
    pls.fit(ztr, y[tr])
    ppls = pls.predict(zte).ravel()
    print("check RF", m(y[te], prf), "PLS", m(y[te], ppls))

    # ---------- baselines on the same held-out split ----------
    baseline = {}
    baseline["mean"] = m(y[te], np.full(len(te), y[tr].mean()))
    ridge = RidgeCV(alphas=np.logspace(-2, 4, 25))
    ridge.fit(ztr, y[tr])
    baseline["ridge_desc"] = m(y[te], ridge.predict(zte))
    # 1-NN by Morgan Tanimoto
    sim = np.array([[DataStructs.TanimotoSimilarity(fps[i], fps[j]) for j in tr]
                    for i in te])
    nn = sim.argmax(axis=1)
    baseline["1nn_tanimoto"] = m(y[te], y[tr][nn])

    # ---------- scaffold GroupKFold (5 folds, scaler inside each fold) ----------
    gkf = GroupKFold(n_splits=5)
    rows = []
    ggroups = np.array(scaf)
    for fi, (itr, ite) in enumerate(gkf.split(np.zeros(n), y, ggroups)):
        s = StandardScaler().fit(D[itr])
        Xtrg = np.hstack([s.transform(D[itr]), Xfp[itr]])
        Xteg = np.hstack([s.transform(D[ite]), Xfp[ite]])
        rg = RandomForestRegressor(n_estimators=500, min_samples_leaf=2,
                                   random_state=SEED, n_jobs=-1)
        rg.fit(Xtrg, y[itr])
        mrf = m(y[ite], rg.predict(Xteg))
        ztrg = np.clip(s.transform(D[itr]), -CLIP, CLIP)
        zteg = np.clip(s.transform(D[ite]), -CLIP, CLIP)
        pg = PLSRegression(n_components=8, scale=False)
        pg.fit(ztrg, y[itr])
        mpls = m(y[ite], pg.predict(zteg).ravel())
        rdg = RidgeCV(alphas=np.logspace(-2, 4, 25))
        rdg.fit(ztrg, y[itr])
        mrdg = m(y[ite], rdg.predict(zteg))
        mmean = m(y[ite], np.full(len(ite), y[itr].mean()))
        # 1-NN in this fold
        simf = np.array([[DataStructs.TanimotoSimilarity(fps[i], fps[j]) for j in itr]
                         for i in ite])
        m1nn = m(y[ite], y[itr][simf.argmax(axis=1)])
        for model, mm in [("RF", mrf), ("PLS", mpls), ("Ridge", mrdg),
                          ("mean", mmean), ("1NN", m1nn)]:
            rows.append(dict(fold=fi + 1, model=model, n_train=len(itr), n_test=len(ite),
                             **mm))
    gk = pd.DataFrame(rows)
    gk.to_csv(os.path.join(OUT, "F6_baselines_gkf.csv"), index=False)

    gsum = (gk.groupby("model")[["R2", "RMSE", "MAE"]]
            .agg(["mean", "std"]))
    # flatten
    gk_out = {}
    for model in ["RF", "PLS", "Ridge", "mean", "1NN"]:
        sub = gk[gk.model == model]
        gk_out[model] = {"R2_mean": round(sub.R2.mean(), 3), "R2_sd": round(sub.R2.std(ddof=1), 3),
                         "RMSE_mean": round(sub.RMSE.mean(), 3), "RMSE_sd": round(sub.RMSE.std(ddof=1), 3),
                         "MAE_mean": round(sub.MAE.mean(), 3)}

    # ---------- assay-type sensitivity ----------
    acts = pd.read_csv(os.path.join(OUT, "chembl_CHEMBL3869_activities.csv"))
    ex = acts[(acts.standard_relation == "=") & (acts.standard_units == "nM")
              & (acts.standard_value > 0)].copy()
    ex["pIC50"] = 9.0 - np.log10(ex.standard_value.astype(float))
    bio = ex[ex.assay_type == "B"]
    bio_p = bio.groupby("molecule_chembl_id")["pIC50"].median()
    cur_idx = cur.set_index("chembl_id").index
    common = [c for c in bio_p.index if c in cur_idx]
    print("biochem molecules:", len(common))

    # subset: biochemical-only molecules, split with the same rule
    sub_rows = cur[cur.chembl_id.isin(common)].reset_index(drop=True)
    sub_mols = [Chem.MolFromSmiles(s) for s in sub_rows.smiles]
    sub_y = np.array([float(bio_p[c]) for c in sub_rows.chembl_id])
    sub_Dall = []
    # reuse features() on the subset (recomputes descriptors for subset only)
    subD, subF, _, _ = features(sub_mols)
    sub_scaf = []
    for mm in sub_mols:
        try:
            ss = MurckoScaffold.MurckoScaffoldSmiles(mol=mm)
        except Exception:
            ss = ""
        sub_scaf.append(ss or "NONE")
    s_tr, s_te = scaffold_split(sub_scaf, len(sub_y))
    ss_ = StandardScaler().fit(subD[s_tr])
    srf = RandomForestRegressor(n_estimators=500, min_samples_leaf=2,
                                random_state=SEED, n_jobs=-1)
    srf.fit(np.hstack([ss_.transform(subD[s_tr]), subF[s_tr]]), sub_y[s_tr])
    s_rf = m(sub_y[s_te], srf.predict(np.hstack([ss_.transform(subD[s_te]), subF[s_te]])))
    spls = PLSRegression(n_components=8, scale=False)
    spls.fit(np.clip(ss_.transform(subD[s_tr]), -CLIP, CLIP), sub_y[s_tr])
    s_pls = m(sub_y[s_te], spls.predict(np.clip(ss_.transform(subD[s_te]), -CLIP, CLIP)).ravel())

    # assay-type covariate on the full set: fraction of biochemical measurements
    frac = (cur.n_biochem / cur.n_meas).astype(float).values.reshape(-1, 1)
    D2 = np.hstack([D, frac])
    sc2 = StandardScaler().fit(D2[tr])
    rfc = RandomForestRegressor(n_estimators=500, min_samples_leaf=2,
                                random_state=SEED, n_jobs=-1)
    rfc.fit(np.hstack([sc2.transform(D2[tr]), Xfp[tr]]), y[tr])
    rf_cov = m(y[te], rfc.predict(np.hstack([sc2.transform(D2[te]), Xfp[te]])))
    plsc = PLSRegression(n_components=8, scale=False)
    plsc.fit(np.clip(sc2.transform(D2[tr]), -CLIP, CLIP), y[tr])
    pls_cov = m(y[te], plsc.predict(np.clip(sc2.transform(D2[te]), -CLIP, CLIP)).ravel())

    summary = {
        "heldout_144": {"RF": m(y[te], prf), "PLS": m(y[te], ppls), **baseline},
        "groupkfold_5": gk_out,
        "assaytype": {
            "biochem_n_molecules": len(common),
            "biochem_rf": s_rf, "biochem_pls": s_pls,
            "full_plus_frac_biochem_rf": rf_cov,
            "full_plus_frac_biochem_pls": pls_cov,
            "full_rf": m(y[te], prf), "full_pls": m(y[te], ppls),
        },
    }
    with open(os.path.join(OUT, "F6_baselines_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    # ---------- markdown report ----------
    L = []
    L.append("# F6 — baselines, scaffold GroupKFold and assay-type sensitivity")
    L.append("")
    L.append("## Held-out scaffold split (577 train / 144 test), R²/RMSE/MAE")
    L.append("")
    L.append("| model | R² | RMSE | MAE | n |")
    L.append("|---|---|---|---|---|")
    for k, v in [("RF (desc+FP, 500 trees)", summary["heldout_144"]["RF"]),
                 ("PLS (8 comp, descriptors)", summary["heldout_144"]["PLS"]),
                 ("mean predictor", baseline["mean"]),
                 ("Ridge (descriptors)", baseline["ridge_desc"]),
                 ("1-NN (Morgan Tanimoto)", baseline["1nn_tanimoto"])]:
        L.append("| %s | %.3f | %.3f | %.3f | %d |" % (k, v["R2"], v["RMSE"], v["MAE"], v["n"]))
    L.append("")
    L.append("## Scaffold GroupKFold (5 folds), mean ± SD across folds")
    L.append("")
    L.append("| model | R² mean ± SD | RMSE mean ± SD | MAE mean |")
    L.append("|---|---|---|---|")
    for k in ["RF", "PLS", "Ridge", "mean", "1NN"]:
        v = gk_out[k]
        L.append("| %s | %.3f ± %.3f | %.3f ± %.3f | %.3f |" % (
            k, v["R2_mean"], v["R2_sd"], v["RMSE_mean"], v["RMSE_sd"], v["MAE_mean"]))
    L.append("")
    L.append("PLS and Ridge use standardised descriptors clipped at ±10 SD (one macrocyclic")
    L.append("molecule has Ipc ≈ 10^21, 6,300 SD from the training mean; unclipped, the")
    L.append("GroupKFold fold containing it gives PLS R² −483 and Ridge R² −87). RF does not")
    L.append("need clipping.")
    L.append("")
    L.append("## Assay-type sensitivity")
    L.append("")
    L.append("- biochemical-only subset: **%d molecules** (exact nM, assay_type B); same greedy scaffold split;" % len(common))
    L.append("  RF R² %.3f (RMSE %.3f), PLS R² %.3f (RMSE %.3f) on n=%d held-out." % (
        s_rf["R2"], s_rf["RMSE"], s_pls["R2"], s_pls["RMSE"], s_rf["n"]))
    L.append("- full 721 molecules + fraction-biochemical covariate: RF R² %.3f (RMSE %.3f), PLS R² %.3f (RMSE %.3f)." % (
        rf_cov["R2"], rf_cov["RMSE"], pls_cov["R2"], pls_cov["RMSE"]))
    L.append("- reference (full, no covariate): RF R² %.3f, PLS R² %.3f." % (
        summary["heldout_144"]["RF"]["R2"], summary["heldout_144"]["PLS"]["R2"]))
    L.append("")
    open(os.path.join(OUT, "F6_baselines_report.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    print("\n".join(L[-12:]))


if __name__ == "__main__":
    main()
