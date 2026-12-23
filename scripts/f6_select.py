"""F6 step 3: build the F7 docking shortlist from the curated MMP14 set.

This script had to be rethought, and the reason matters:

  Every one of the 721 curated molecules already carries a MEASURED MMP14 IC50
  (it came straight out of ChEMBL activities). So ranking them by QSAR
  prediction would be circular -- the model cannot tell us anything about
  potency that the assay record does not already state, and "93% in
  applicability domain" is vacuous because 577 of the 721 are their own nearest
  neighbours (Tanimoto = 1.000).

  What the QSAR model is actually for:
    (a) an honesty boundary: a prediction outside the AD is not evidence;
    (b) the selectivity guard, where MMP2/9/13 data is sparse;
    (c) future virtual screening of a library with NO MMP14 annotations.
  It is not a ranking device for this table.

  So the shortlist is driven by MEASURED potency + cell-permeability +
  scaffold diversity, with the QSAR prediction carried alongside as a
  consistency column, never as a gate.

Why cell-permeability is a hard filter here, not a footnote: our only readouts
are WB / IF / transfection. An enzyme-active hydroxamate at MW 560, TPSA 180
will not reach the intracellular (or in our case, cell-surface / invadopodia)
compartment at a usable concentration. Flagging it keeps us from ordering
compounds we physically cannot test.

Usage: python scripts/f6_select.py
Output: results/f6/qsar_all_predictions.csv, results/f6/f7_docking_shortlist.csv,
        results/f6/f6_select_report.txt
"""
import csv
import os
from collections import defaultdict

import joblib
import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")
OUTDIR = os.path.join("results", "f6")

## ---------- load ----------
cur = list(csv.DictReader(open(os.path.join(OUTDIR, "mmp14_curated.csv"),
                              newline="", encoding="utf-8-sig")))
split = {r["smiles"]: r["set"] for r in
         csv.DictReader(open(os.path.join(OUTDIR, "scaffold_split.csv"),
                             newline="", encoding="utf-8-sig"))}
bundle = joblib.load(os.path.join(OUTDIR, "mmp14_qsar_rf.joblib"))
rf, sc, names = bundle["rf"], bundle["scaler"], bundle["desc_names"]

gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
mols, smis, ids, yobs, nmeas, fps = [], [], [], [], [], []
for r in cur:
    m = Chem.MolFromSmiles(r["smiles"])
    if m is None:
        continue
    mols.append(m)
    smis.append(r["smiles"])
    ids.append(r["chembl_id"])
    yobs.append(float(r["pIC50"]))
    nmeas.append(int(r["n_meas"]))
    fps.append(gen.GetFingerprint(m))
n = len(mols)
yobs = np.array(yobs)
is_train = np.array([split.get(s) == "train" for s in smis])
print("molecules scored: %d (train %d / test %d)"
      % (n, is_train.sum(), (~is_train).sum()))

## ---------- descriptors: compute ONCE per molecule ----------
desc_all = np.array([[float(d[k]) for k in names]
                     for d in (Descriptors.CalcMolDescriptors(m) for m in mols)])
Dsc = sc.transform(desc_all)
X_fp = np.array([[b for b in f] for f in fps], dtype=np.float64)
pred = rf.predict(np.hstack([Dsc, X_fp]))
print("predicted pIC50: min %.2f  med %.2f  max %.2f  sd %.2f (observed sd %.2f)"
      % (pred.min(), np.median(pred), pred.max(), pred.std(), yobs.std()))

## ---------- applicability domain, two honest populations ----------
train_fps = [fps[i] for i in range(n) if is_train[i]]
max_sim = np.array([max(DataStructs.BulkTanimotoSimilarity(f, train_fps))
                    for f in fps])
cov = np.cov(Dsc[is_train], rowvar=False)
inv = np.linalg.pinv(cov)
d_all = np.einsum("ij,jk,ik->i", Dsc, inv, Dsc)
h_cut = np.percentile(d_all[is_train], 95)
in_ad = (max_sim > 0.35) & (d_all <= h_cut)
## only the held-out molecules give a meaningful AD rate; training molecules are
## trivially their own neighbour
print("AD rate, held-out test molecules: %d / %d (%.0f%%)"
      % (in_ad[~is_train].sum(), (~is_train).sum(), 100.0 * in_ad[~is_train].mean()))
print("AD rate, training molecules:      %d / %d (%.0f%%)"
      % (in_ad[is_train].sum(), is_train.sum(), 100.0 * in_ad[is_train].mean()))

## does the prediction track measured potency on molecules it never saw?
r_te = np.corrcoef(pred[~is_train], yobs[~is_train])[0, 1]
r_tr = np.corrcoef(pred[is_train], yobs[is_train])[0, 1]
spear = np.corrcoef(np.argsort(np.argsort(pred[~is_train])),
                    np.argsort(np.argsort(yobs[~is_train])))[0, 1]
print("Pearson r pred-vs-obs: train %.3f | held-out %.3f | held-out Spearman %.3f"
      % (r_tr, r_te, spear))

## ---------- physchem ----------
HXM = Chem.MolFromSmarts("C(=O)NO")
phys = []
for m in mols:
    mw, clogp, tpsa = Descriptors.MolWt(m), Descriptors.MolLogP(m), Descriptors.TPSA(m)
    hbd, rot = Descriptors.NumHDonors(m), Descriptors.NumRotatableBonds(m)
    risks = []
    if mw > 500:
        risks.append("MW>500")
    if clogp > 5:
        risks.append("cLogP>5")
    if tpsa > 140:
        risks.append("TPSA>140")
    if hbd > 5:
        risks.append("HBD>5")
    if rot > 10:
        risks.append("RotB>10")
    phys.append(dict(mw=mw, clogp=clogp, tpsa=tpsa, hbd=hbd,
                     hba=Descriptors.NumHAcceptors(m), rot=rot,
                     hxm=int(m.HasSubstructMatch(HXM)), risk=";".join(risks)))

scaf = []
for m in mols:
    try:
        scaf.append(MurckoScaffold.MurckoScaffoldSmiles(mol=m) or "NONE")
    except Exception:
        scaf.append("NONE")

## ---------- full scored table ----------
os.makedirs(OUTDIR, exist_ok=True)
with open(os.path.join(OUTDIR, "qsar_all_predictions.csv"), "w", newline="",
          encoding="utf-8-sig") as fh:
    w = csv.writer(fh)
    w.writerow(["chembl_id", "smiles", "scaffold", "pIC50_obs", "pIC50_pred",
                "n_meas", "split", "max_tanimoto_train", "in_domain", "mw",
                "clogp", "tpsa", "hbd", "hba", "rotb", "hydroxamate",
                "physchem_risk"])
    for i in range(n):
        w.writerow([ids[i], smis[i], scaf[i], round(float(yobs[i]), 3),
                    round(float(pred[i]), 3), nmeas[i],
                    "train" if is_train[i] else "test",
                    round(float(max_sim[i]), 3), bool(in_ad[i]),
                    round(phys[i]["mw"], 1), round(phys[i]["clogp"], 2),
                    round(phys[i]["tpsa"], 1), phys[i]["hbd"], phys[i]["hba"],
                    phys[i]["rot"], phys[i]["hxm"], phys[i]["risk"]])

## ---------- shortlist, driven by measured potency ----------
POTENT = 8.0          # 10 nM -- AAA
MODERATE_LO, MODERATE_HI = 6.4, 7.0   # 40-400 nM: scaffold diversity / series walk
WEAK = 5.3            # < 5 uM: docking negative control
## Hard cap on the whole shortlist. 48 of the 721 curated molecules exceed MW 700
## (up to 1405) because the MMP14 literature contains bivalent double-ZBG
## inhibitors. They are real chemistry but wrong for us twice over: they cannot
## cross a membrane for a WB/IF readout, and a docking pose for a molecule with
## >12 rotatable bonds against a rigid receptor is not evidence.
MAX_MW, MAX_ROTB = 600.0, 12

def usable(i):
    return phys[i]["mw"] <= MAX_MW and phys[i]["rot"] <= MAX_ROTB

def pick(pool, cap, per_scaf_cap):
    pool = sorted(pool, key=lambda i: (-min(nmeas[i], 2), -yobs[i]))
    seen, out = defaultdict(int), []
    for i in pool:
        if seen[scaf[i]] >= per_scaf_cap:
            continue
        seen[scaf[i]] += 1
        out.append(i)
        if len(out) >= cap:
            break
    return out

idx_potent = [i for i in range(n) if yobs[i] >= POTENT]
tier_a = pick([i for i in idx_potent if not phys[i]["risk"] and usable(i)], 24, 2)
tier_b = pick([i for i in idx_potent if phys[i]["risk"] and usable(i)], 8, 1)
tier_c = pick([i for i in range(n) if MODERATE_LO <= yobs[i] <= MODERATE_HI
               and usable(i)], 6, 1)
tier_d = pick([i for i in range(n) if yobs[i] <= WEAK and usable(i)], 4, 1)
print("tiers: A %d (potent+permeable) B %d (potent, property-flagged) "
      "C %d (moderate) D %d (weak control)" % (len(tier_a), len(tier_b),
                                               len(tier_c), len(tier_d)))

rows_out = []
for role, lst in (("A_potent_cell_permeable", tier_a),
                  ("B_potent_permeability_risk", tier_b),
                  ("C_moderate_series_walk", tier_c),
                  ("D_weak_control", tier_d)):
    for i in lst:
        rows_out.append(dict(
            role=role, chembl_id=ids[i], smiles=smis[i], scaffold=scaf[i],
            pIC50_obs=round(float(yobs[i]), 3),
            pIC50_pred=round(float(pred[i]), 3), n_meas=nmeas[i],
            split="train" if is_train[i] else "test",
            in_domain=int(bool(in_ad[i])), mw=round(phys[i]["mw"], 1),
            clogp=round(phys[i]["clogp"], 2), tpsa=round(phys[i]["tpsa"], 1),
            hbd=phys[i]["hbd"], rotb=phys[i]["rot"],
            hydroxamate=phys[i]["hxm"], risk=phys[i]["risk"]))

with open(os.path.join(OUTDIR, "f7_docking_shortlist.csv"), "w", newline="",
          encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()))
    w.writeheader()
    w.writerows(rows_out)

## ---------- report ----------
def summarize(tag, lst):
    if not lst:
        return "%-30s none" % tag
    return ("%-30s n=%-3d pIC50 %.2f-%.2f (med %.2f) | MW %.0f-%.0f | "
            "TPSA %.0f-%.0f | scaffolds %d | in-domain %d/%d"
            % (tag, len(lst), min(yobs[i] for i in lst), max(yobs[i] for i in lst),
               float(np.median([yobs[i] for i in lst])),
               min(phys[i]["mw"] for i in lst), max(phys[i]["mw"] for i in lst),
               min(phys[i]["tpsa"] for i in lst), max(phys[i]["tpsa"] for i in lst),
               len({scaf[i] for i in lst}),
               sum(bool(in_ad[i]) for i in lst), len(lst)))

allsl = tier_a + tier_b + tier_c + tier_d
lines = [
    "F6 step 3 -- scoring and F7 docking shortlist",
    "=" * 72,
    "molecules: %d (train %d / held-out scaffold split %d)"
    % (n, is_train.sum(), (~is_train).sum()),
    "predicted pIC50 sd %.2f vs observed sd %.2f -- the tree ensemble regresses"
    % (pred.std(), yobs.std()),
    "  to the training mean, so its ranking is compressed by construction",
    "Pearson r (pred vs measured): train %.3f | held-out %.3f"
    % (r_tr, r_te),
    "Spearman r (pred vs measured, held-out): %.3f" % spear,
    "applicability domain, held-out molecules: %d/%d (%.0f%%)"
    % (in_ad[~is_train].sum(), (~is_train).sum(), 100.0 * in_ad[~is_train].mean()),
    "",
    summarize("tier A potent+permeable", tier_a),
    summarize("tier B potent, flagged", tier_b),
    summarize("tier C moderate", tier_c),
    summarize("tier D weak control", tier_d),
    "SHORTLIST TOTAL: %d molecules, %d distinct Murcko scaffolds"
    % (len(allsl), len({scaf[i] for i in allsl})),
    "",
    "Funnel: 1179 ChEMBL records -> 798 exact-nM -> 721 unique molecules",
    "        -> %d with measured IC50 <= 10 nM -> %d shortlisted for docking"
    % (len(idx_potent), len(allsl)),
    "",
    "Honest notes:",
    "  1. All 721 candidates are already annotated with a measured MMP14 IC50,",
    "     so QSAR prediction is a consistency column here, NOT the ranking key.",
    "     Ranking by it would be circular and 'in-domain %' is vacuous for the",
    "     training molecules (they are their own nearest neighbour, T=1.000).",
    "     The model's real uses are the AD boundary, the selectivity guard and",
    "     screening a library that has no MMP14 data.",
    "  2. Tier B is kept rather than dropped: its flags concern cell penetration",
    "     (our WB/IF readout needs it), not binding.",
    "  3. Tier D is a docking negative control: if the protocol ranks a >5 uM",
    "     compound as a good binder, the protocol is wrong.",
    "  4. These are known chemistry. A hit here validates the target hypothesis;",
    "     it is not a novel compound claim, and must not be presented as one.",
    "  5. Hard cap MW <= %.0f and RotB <= %d applied to every tier. %d of the 721"
    % (MAX_MW, MAX_ROTB, sum(1 for i in range(n) if phys[i]["mw"] > 700)),
    "     curated molecules exceed MW 700 because the MMP14 literature contains",
    "     bivalent double-hydroxamate inhibitors; they are real compounds but",
    "     untestable in our cell assay and unreliable to dock.",
]
txt = "\n".join(lines)
print("\n" + txt)
open(os.path.join(OUTDIR, "f6_select_report.txt"), "w", encoding="utf-8").write(txt + "\n")
print("\nwritten:", OUTDIR)
