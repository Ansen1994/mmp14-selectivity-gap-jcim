"""F6 add-on: held-out calibration and y-randomisation for the MMP14 QSAR model.

Both analyses reuse exactly the feature matrix and the Murcko scaffold split of
scripts/f6_qsar.py (descriptors kept if finite and non-constant across the 721
curated molecules; Morgan radius 2, 1024 bits; scaffold split 577/144; scaler
fitted on the training set only; RandomForest 500 trees, min_samples_leaf 2,
seed 42). The base fit is recomputed and asserted against the reported R2 0.286
before either add-on is run.

1. Calibration of the 144 held-out predictions (predictor x = predicted pIC50,
   response y = measured pIC50): ordinary least-squares slope, intercept and
   calibration-in-the-large (mean predicted minus mean observed), each with a
   95% percentile bootstrap over molecules (2,000 resamples, seed 42). PLS is
   calibrated the same way. A slope below 1 and a negative calibration-in-the-
   large would indicate that the model compresses predictions toward the mean;
   a slope above 1 with a positive mean bias would indicate over-dispersion.

2. Y-randomisation: the response vector is shuffled and the model retrained on
   the same features and split. Two variants are recorded.
   (a) "full shuffle": y is permuted across all 721 molecules, then the model
       is trained on the permuted training labels and scored (R2, RMSE) on the
       permuted held-out labels. This is the conventional y-randomisation.
   (b) "train shuffle": only the training labels are permuted and the model is
       scored on the real held-out labels. This asks whether the fitted map
       carries any information about the measured potency of unseen molecules.
   100 permutations each for RandomForest, 200 for PLS (cheap). Empirical
   p = (1 + #{R2_perm >= R2_obs}) / (1 + N).

Usage: python scripts/f6_qsar_calibration.py
Output: results/f6/F6_calibration_yrandom.md, F6_calibration_yrandom.json,
        F6_yrandom_distribution.csv
"""
import csv
import json
import os
import time

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.cross_decomposition import PLSRegression
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_squared_error, r2_score
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")
OUTDIR = os.path.join("results", "f6")
SRC = os.path.join(OUTDIR, "mmp14_curated.csv")
SEED = 42
N_PERM_RF = 100
N_PERM_PLS = 200
N_BOOT = 2000

rows = list(csv.DictReader(open(SRC, newline="", encoding="utf-8-sig")))
mols, smis, y = [], [], []
for r in rows:
    m = Chem.MolFromSmiles(r["smiles"])
    if m is None:
        continue
    mols.append(m)
    smis.append(r["smiles"])
    y.append(float(r["pIC50"]))
y = np.array(y)
assert len(y) == 721, len(y)

gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
fps = [gen.GetFingerprint(m) for m in mols]
X_fp = np.array([[b for b in f] for f in fps], dtype=np.float64)

desc_rows, names = [], None
for m in mols:
    d = Descriptors.CalcMolDescriptors(m)
    if names is None:
        names = [k for k, v in d.items() if isinstance(v, (int, float))]
    desc_rows.append([float(d[k]) for k in names])
D = np.array(desc_rows)
keep = [i for i in range(D.shape[1])
        if np.all(np.isfinite(D[:, i])) and np.std(D[:, i]) > 0]
D = D[:, keep]
names = [names[i] for i in keep]
assert len(names) == 195, len(names)

scaf = []
for m in mols:
    try:
        s = MurckoScaffold.MurckoScaffoldSmiles(mol=m)
    except Exception:
        s = ""
    scaf.append(s or "NONE")
groups = {}
for i, s in enumerate(scaf):
    groups.setdefault(s, []).append(i)
order = sorted(groups.values(), key=len, reverse=True)
n_test_target = int(round(0.2 * len(y)))
test_idx, train_idx = [], []
for g in order:
    if len(test_idx) + len(g) <= n_test_target or not test_idx:
        test_idx.extend(g)
    else:
        train_idx.extend(g)
tr = np.array(sorted(train_idx)); te = np.array(sorted(test_idx))
assert len(tr) == 577 and len(te) == 144, (len(tr), len(te))

sc = StandardScaler().fit(D[tr])
Xtr = np.hstack([sc.transform(D[tr]), X_fp[tr]])
Xte = np.hstack([sc.transform(D[te]), X_fp[te]])

t0 = time.time()
rf = RandomForestRegressor(n_estimators=500, min_samples_leaf=2,
                           n_jobs=-1, random_state=SEED)
rf.fit(Xtr, y[tr])
pred_rf = rf.predict(Xte)
r2_obs = r2_score(y[te], pred_rf)
print("base RF held-out R2 %.4f (%.1f s)" % (r2_obs, time.time() - t0))
assert abs(r2_obs - 0.286) < 0.002, r2_obs

pls = PLSRegression(n_components=8, scale=False)
pls.fit(sc.transform(D[tr]), y[tr])
pred_pls = pls.predict(sc.transform(D[te])).ravel()   # PLS uses the descriptor block only
r2_pls = r2_score(y[te], pred_pls)
assert abs(r2_pls - 0.290) < 0.002, r2_pls


def ols(yy, xx):
    """slope, intercept of yy ~ xx."""
    xm, ym = np.mean(xx), np.mean(yy)
    b = np.sum((xx - xm) * (yy - ym)) / np.sum((xx - xm) ** 2)
    return float(b), float(ym - b * xm)


def calib(obs, pred, seed=SEED, n_boot=N_BOOT):
    rng = np.random.default_rng(seed)
    slope, intercept = ols(obs, pred)
    citl = float(np.mean(pred) - np.mean(obs))
    bs, bi, bc = [], [], []
    n = len(obs)
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        if np.std(pred[idx]) == 0:
            continue
        s, i = ols(obs[idx], pred[idx])
        bs.append(s); bi.append(i); bc.append(np.mean(pred[idx]) - np.mean(obs[idx]))
    q = lambda v: (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5)))
    # residual summary and slope before/after domain restriction
    return dict(slope=slope, slope_ci=q(bs), intercept=intercept, intercept_ci=q(bi),
                citl=citl, citl_ci=q(bc),
                r2=float(r2_score(obs, pred)),
                rmse=float(np.sqrt(mean_squared_error(obs, pred))),
                mean_obs=float(np.mean(obs)), mean_pred=float(np.mean(pred)),
                sd_obs=float(np.std(obs)), sd_pred=float(np.std(pred)))


cal_rf = calib(y[te], pred_rf, seed=SEED)
cal_pls = calib(y[te], pred_pls, seed=SEED + 1)
print("calibration RF: slope %.3f (%s), intercept %.3f, CITL %+.3f"
      % (cal_rf["slope"], cal_rf["slope_ci"], cal_rf["intercept"], cal_rf["citl"]))

## ---------- y-randomisation ----------
rng = np.random.default_rng(SEED)
perm_log = []
t0 = time.time()
for k in range(N_PERM_RF):
    yp = rng.permutation(y)
    rf_p = RandomForestRegressor(n_estimators=500, min_samples_leaf=2,
                                 n_jobs=-1, random_state=SEED + k + 1)
    rf_p.fit(Xtr, yp[tr])
    pr_full = rf_p.predict(Xte)
    r2_full = r2_score(yp[te], pr_full)
    # train-shuffle variant: same fitted model, scored on the real test labels
    r2_train = r2_score(y[te], pr_full)
    perm_log.append(dict(model="RF", perm=k, r2_full=r2_full, r2_train_shuffle=r2_train))
    if (k + 1) % 10 == 0:
        print("  RF permutation %d/%d  (%.0f s elapsed, mean r2 %.3f)"
              % (k + 1, N_PERM_RF, time.time() - t0,
                 np.mean([p["r2_full"] for p in perm_log])), flush=True)

for k in range(N_PERM_PLS):
    yp = rng.permutation(y)
    pls_p = PLSRegression(n_components=8, scale=False)
    pls_p.fit(sc.transform(D[tr]), yp[tr])
    pr = pls_p.predict(sc.transform(D[te])).ravel()
    perm_log.append(dict(model="PLS", perm=k, r2_full=float(r2_score(yp[te], pr)),
                         r2_train_shuffle=float(r2_score(y[te], pr))))

with open(os.path.join(OUTDIR, "F6_yrandom_distribution.csv"), "w", newline="",
          encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=["model", "perm", "r2_full", "r2_train_shuffle"])
    w.writeheader()
    for p in perm_log:
        w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in p.items()})


def yrand_summary(model, observed):
    v_full = np.array([p["r2_full"] for p in perm_log if p["model"] == model])
    v_tr = np.array([p["r2_train_shuffle"] for p in perm_log if p["model"] == model])
    p_full = (1 + int((v_full >= observed).sum())) / (1 + len(v_full))
    p_tr = (1 + int((v_tr >= observed).sum())) / (1 + len(v_tr))
    return dict(n=int(len(v_full)),
                r2_full_mean=float(v_full.mean()), r2_full_sd=float(v_full.std()),
                r2_full_p95=float(np.percentile(v_full, 95)),
                r2_full_max=float(v_full.max()), p_full=float(p_full),
                r2_train_mean=float(v_tr.mean()), r2_train_sd=float(v_tr.std()),
                r2_train_max=float(v_tr.max()), p_train=float(p_tr))


yr_rf = yrand_summary("RF", r2_obs)
yr_pls = yrand_summary("PLS", r2_pls)
print("y-randomisation RF:", json.dumps(yr_rf, indent=1))
print("y-randomisation PLS:", json.dumps(yr_pls, indent=1))

out = dict(seed=SEED, n_perm_rf=N_PERM_RF, n_perm_pls=N_PERM_PLS,
           n_boot=N_BOOT, base_rf_r2=float(r2_obs), base_pls_r2=float(r2_pls),
           calibration_rf=cal_rf, calibration_pls=cal_pls,
           yrandom_rf=yr_rf, yrandom_pls=yr_pls)
json.dump(out, open(os.path.join(OUTDIR, "F6_calibration_yrandom.json"), "w",
                    encoding="utf-8"), indent=2)

fmt = lambda t: "%.2f to %.2f" % t
lines = [
    "# F6 add-on: held-out calibration and y-randomisation",
    "",
    "Script: `scripts/f6_qsar_calibration.py`. Feature matrix and scaffold split are",
    "rebuilt exactly as in `scripts/f6_qsar.py` and asserted (721 molecules, 195",
    "descriptors, 1,024 Morgan bits, 577 training / 144 held-out; base RF R2 %.3f,"
    % r2_obs,
    "PLS R2 %.3f). Seed %d; %d bootstrap resamples; %d RF and %d PLS permutations."
    % (r2_pls, SEED, N_BOOT, N_PERM_RF, N_PERM_PLS),
    "",
    "## 1. Calibration of held-out predictions (n = 144)",
    "",
    "| model | slope (95% CI) | intercept (95% CI) | mean pred - mean obs (95% CI) | mean obs / pred | SD obs / pred | RMSE |",
    "|---|---|---|---|---|---|---|",
]
for nm, c in (("RandomForest", cal_rf), ("PLS", cal_pls)):
    lines.append("| %s | %.2f (%s) | %+.2f (%s) | %+.2f (%s) | %.2f / %.2f | %.2f / %.2f | %.3f |"
                 % (nm, c["slope"], fmt(c["slope_ci"]), c["intercept"], fmt(c["intercept_ci"]),
                    c["citl"], fmt(c["citl_ci"]), c["mean_obs"], c["mean_pred"],
                    c["sd_obs"], c["sd_pred"], c["rmse"]))
lines += [
    "",
    "Slope is the OLS coefficient of measured on predicted pIC50. A slope near 1 with",
    "a small calibration-in-the-large would indicate that the predictions are",
    "calibrated for ranking; a slope below 1 indicates regression to the mean",
    "(predictions compressed relative to measurement).",
    "",
    "## 2. Y-randomisation",
    "",
    "| model | N | R2 (full shuffle): mean +- SD | 95th pct | max | empirical p | R2 (train shuffle): mean +- SD | max | empirical p |",
    "|---|---|---|---|---|---|---|---|---|",
]
for nm, obs, s in (("RandomForest", r2_obs, yr_rf), ("PLS", r2_pls, yr_pls)):
    lines.append("| %s (observed %.3f) | %d | %.3f +- %.3f | %.3f | %.3f | %.3f | %.3f +- %.3f | %.3f | %.3f |"
                 % (nm, obs, s["n"], s["r2_full_mean"], s["r2_full_sd"], s["r2_full_p95"],
                    s["r2_full_max"], s["p_full"], s["r2_train_mean"], s["r2_train_sd"],
                    s["r2_train_max"], s["p_train"]))
lines += [
    "",
    "Full shuffle: the response is permuted across all 721 molecules, the model is",
    "retrained on the permuted training labels and scored on the permuted held-out",
    "labels. Train shuffle: only the training labels are permuted and the model is",
    "scored against the real held-out labels. The empirical p is",
    "(1 + number of permuted R2 >= observed) / (1 + N).",
    "",
    "Distribution saved to `F6_yrandom_distribution.csv`; all numbers to",
    "`F6_calibration_yrandom.json`.",
]
open(os.path.join(OUTDIR, "F6_calibration_yrandom.md"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("written to", OUTDIR)
