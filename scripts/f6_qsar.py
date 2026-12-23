"""F6 step 2: QSAR on the curated MMP14 IC50 set.

Deliberate choices, all of which a reviewer will check:
  * SPLIT BY MURCKO SCAFFOLD, not randomly. Random splits leak near-duplicate
    chemistry into the test set and inflate R2; a scaffold split answers the
    question we actually care about (can the model rank a NEW chemotype?).
    A random split is also reported, purely to quantify that inflation.
  * Two model families: PLS (linear, interpretable, needs scaled descriptors)
    and Random Forest (non-linear, on descriptors + Morgan fingerprints).
  * Applicability domain: a compound is "in domain" only if its nearest training
    neighbour has Tanimoto > 0.35 AND its descriptor leverage is below the
    train-set 95th percentile. Predictions outside are flagged, not deleted.
  * Metrics on the test set are reported next to cross-validation on train, so
    over-fitting is visible.

Usage: python scripts/f6_qsar.py
Output: results/f6/qsar_report.txt, qsar_test_predictions.csv,
        scaffold_split.csv, mmp14_qsar_rf.joblib
"""
import json
import os
import statistics
from collections import defaultdict

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.cross_decomposition import PLSRegression
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import KFold, cross_val_predict
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")
OUTDIR = os.path.join("results", "f6")
SRC = os.path.join(OUTDIR, "mmp14_curated.csv")
SEED = 42
rng = np.random.default_rng(SEED)

import csv

rows = list(csv.DictReader(open(SRC, newline="", encoding="utf-8-sig")))
mol_list, y, smis, meas = [], [], [], []
for r in rows:
    m = Chem.MolFromSmiles(r["smiles"])
    if m is None:
        continue
    mol_list.append(m)
    smis.append(r["smiles"])
    y.append(float(r["pIC50"]))
    meas.append(int(r["n_meas"]))
y = np.array(y)
print("molecules:", len(y))

## ---------- features ----------
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
fps = [gen.GetFingerprint(m) for m in mol_list]
X_fp = np.array(fps, dtype=np.float64) if isinstance(fps[0], np.ndarray) else \
    np.array([[b for b in fp] for fp in fps], dtype=np.float64)

desc_rows, names = [], None
for m in mol_list:
    d = Descriptors.CalcMolDescriptors(m)
    if names is None:
        names = [k for k, v in d.items() if isinstance(v, (int, float))]
    desc_rows.append([float(d[k]) for k in names])
D = np.array(desc_rows)
keep = [i for i in range(D.shape[1])
        if np.all(np.isfinite(D[:, i])) and np.std(D[:, i]) > 0]
D = D[:, keep]
names = [names[i] for i in keep]
print("descriptors kept:", len(names), "| fingerprints: 1024 bits")

## ---------- scaffold split ----------
scaf = []
for m in mol_list:
    try:
        s = MurckoScaffold.MurckoScaffoldSmiles(mol=m)
    except Exception:
        s = ""
    scaf.append(s if s else smis[mol_list.index(m)] if False else s or "NONE")
groups = defaultdict(list)
for i, s in enumerate(scaf):
    groups[s].append(i)
order = sorted(groups.values(), key=len, reverse=True)
n_test_target = int(round(0.2 * len(y)))
test_idx, train_idx = [], []
for g in order:
    if len(test_idx) + len(g) <= n_test_target or not test_idx:
        test_idx.extend(g)
    else:
        train_idx.extend(g)
if not train_idx:                      # degenerate case: one giant scaffold
    train_idx = list(test_idx[len(test_idx) // 2:])
    test_idx = list(test_idx[: len(test_idx) // 2])
tr = np.array(sorted(train_idx)); te = np.array(sorted(test_idx))
print("scaffold split: train %d / test %d | distinct scaffolds %d"
      % (len(tr), len(te), len(groups)))

## ---------- models ----------
def metrics(yt, yp):
    return dict(R2=round(r2_score(yt, yp), 3),
                RMSE=round(float(np.sqrt(mean_squared_error(yt, yp))), 3),
                MAE=round(mean_absolute_error(yt, yp), 3), n=len(yt))

sc = StandardScaler().fit(D[tr])
Xtr_d, Xte_d = sc.transform(D[tr]), sc.transform(D[te])
Xtr_f, Xte_f = np.hstack([Xtr_d, X_fp[tr]]), np.hstack([Xte_d, X_fp[te]])

out = {}
pls = PLSRegression(n_components=8, scale=False)
pls.fit(Xtr_d, y[tr])
pred_pls = pls.predict(Xte_d).ravel()
out["PLS (descriptors)"] = metrics(y[te], pred_pls)

rf = RandomForestRegressor(n_estimators=500, min_samples_leaf=2,
                           n_jobs=-1, random_state=SEED)
rf.fit(Xtr_f, y[tr])
pred_rf = rf.predict(Xte_f)
out["RandomForest (desc+FP)"] = metrics(y[te], pred_rf)

## 5-fold CV on the training set, for comparison with the held-out numbers
kf = KFold(n_splits=5, shuffle=True, random_state=SEED)
cv_rf = cross_val_predict(RandomForestRegressor(n_estimators=300, n_jobs=-1,
                                                random_state=SEED),
                          Xtr_f, y[tr], cv=kf)
out["RF 5-fold CV (train)"] = metrics(y[tr], cv_rf)
cv_pls = cross_val_predict(PLSRegression(n_components=8, scale=False),
                           Xtr_d, y[tr], cv=kf).ravel()
out["PLS 5-fold CV (train)"] = metrics(y[tr], cv_pls)

## random split, to quantify how much a random split would have flattered us
perm = rng.permutation(len(y)); cut = int(0.8 * len(y))
r_tr, r_te = perm[:cut], perm[cut:]
sc2 = StandardScaler().fit(D[r_tr])
rf_r = RandomForestRegressor(n_estimators=500, min_samples_leaf=2,
                             n_jobs=-1, random_state=SEED)
rf_r.fit(np.hstack([sc2.transform(D[r_tr]), X_fp[r_tr]]), y[r_tr])
out["RandomForest, RANDOM split"] = metrics(
    y[r_te], rf_r.predict(np.hstack([sc2.transform(D[r_te]), X_fp[r_te]])))

## ---------- applicability domain ----------
train_fps = [fps[i] for i in tr]
sim = np.array([[DataStructs.TanimotoSimilarity(fps[i], t) for t in train_fps]
                for i in te])
max_sim = sim.max(axis=1)

## leverage: Mahalanobis-ish distance in the scaled descriptor space
cov = np.cov(Xtr_d, rowvar=False)
inv = np.linalg.pinv(cov)
d_tr = np.einsum("ij,jk,ik->i", Xtr_d, inv, Xtr_d)
d_te = np.einsum("ij,jk,ik->i", Xte_d, inv, Xte_d)
h_cut = np.percentile(d_tr, 95)
in_ad = (max_sim > 0.35) & (d_te <= h_cut)

res_tab = [
    {"split": "scaffold", "model": k, **v} for k, v in out.items()
]

## ---------- write ----------
os.makedirs(OUTDIR, exist_ok=True)
with open(os.path.join(OUTDIR, "qsar_test_predictions.csv"), "w", newline="",
          encoding="utf-8-sig") as fh:
    w = csv.writer(fh)
    w.writerow(["smiles", "pIC50_obs", "pIC50_PLS", "pIC50_RF",
                "max_tanimoto_train", "in_domain", "n_meas"])
    for k, i in enumerate(te):
        w.writerow([smis[i], round(float(y[i]), 3), round(float(pred_pls[k]), 3),
                    round(float(pred_rf[k]), 3), round(float(max_sim[k]), 3),
                    bool(in_ad[k]), meas[i]])

with open(os.path.join(OUTDIR, "scaffold_split.csv"), "w", newline="",
          encoding="utf-8-sig") as fh:
    w = csv.writer(fh)
    w.writerow(["smiles", "scaffold", "pIC50", "set"])
    for i in range(len(y)):
        w.writerow([smis[i], scaf[i], y[i], "test" if i in set(te.tolist()) else "train"])

import joblib
joblib.dump({"rf": rf, "scaler": sc, "desc_names": names,
             "in_domain_rule": "tanimoto>0.35 and leverage<=p95"},
            os.path.join(OUTDIR, "mmp14_qsar_rf.joblib"))

lines = ["MMP14 QSAR report", "=" * 60,
         "molecules: %d | descriptors: %d | Morgan bits: 1024"
         % (len(y), len(names)),
         "scaffold split: train %d / test %d" % (len(tr), len(te)),
         "", "%-28s %6s %6s %6s %5s" % ("model", "R2", "RMSE", "MAE", "n")]
for r in res_tab:
    lines.append("%-28s %6.3f %6.3f %6.3f %5d"
                 % (r["model"], r["R2"], r["RMSE"], r["MAE"], r["n"]))
lines += ["",
          "test set in applicability domain: %d / %d (%.0f%%)"
          % (int(in_ad.sum()), len(te), 100.0 * in_ad.mean()),
          "median nearest-neighbour Tanimoto (test->train): %.3f"
          % float(np.median(max_sim)),
          "",
          "Reading: the gap between CV-on-train and held-out scaffold test is the",
          "honest estimate of generalisation to a new chemotype; the random-split",
          "row shows how much that split would have flattered the model."]
txt = "\n".join(lines)
print(txt)
open(os.path.join(OUTDIR, "qsar_report.txt"), "w", encoding="utf-8").write(txt + "\n")
print("\nwritten to", OUTDIR)
