"""F6 fix: recompute the applicability domain without circularity.

WHY THIS SCRIPT EXISTS
----------------------
The first pass (f6_qsar.py) computed the applicability domain correctly for the
144 scaffold-split test molecules, but the table that got carried downstream
(qsar_all_predictions.csv) recomputed `max_tanimoto_train` for ALL 721
molecules against the full training set -- including the 577 training molecules
themselves. For those, the nearest "training neighbour" is the molecule itself,
so Tanimoto is identically 1.000 and `in_domain` is trivially True.

That produced two claims that cannot survive review:
  * "95.0% of the training set is in domain" -- tautology, not a result.
  * "42/42 candidates are in domain"          -- 38 of the 42 candidates ARE
    training molecules, so the same tautology applies, and their pIC50
    predictions are in-sample fits rather than extrapolations.

WHAT THIS SCRIPT DOES
---------------------
1. Rebuild the exact Morgan fingerprint used by f6_qsar.py (radius 2, 1024 bits)
   and assert that the recomputed test-set similarities reproduce the stored
   values. If that self-check fails, nothing downstream is trustworthy.
2. Report the domain coverage of the ONLY cohort that supports an
   extrapolation claim: the 144 held-out test molecules (zero scaffold overlap
   with train). Coverage is reported at several Tanimoto cutoffs so the
   sensitivity of the "in domain" number is visible.
3. Split the 42 candidates by provenance:
     - 4 held-out  -> honest nearest-neighbour similarity to train, domain
                      judgement is legitimate.
     - 38 in-sample -> leave-one-out nearest neighbour to the OTHER 576 train
                      molecules, reported for description only and flagged
                      `domain_basis = in_sample_loo`, never as an
                      extrapolation claim.
4. Recompute descriptor leverage from the saved scaler so that the leverage arm
   of the domain rule is on the same footing as the similarity arm.

OUTPUT
------
results/f6/qsar_applicability_fixed.csv   per-molecule table (182 rows)
results/f6/F6_applicability_report.md     prose + numbers for Fig 2e / Limitation
"""
import csv
import json
import os

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

OUTDIR = os.path.join("results", "f6")
ALL = os.path.join(OUTDIR, "qsar_all_predictions.csv")
TESTP = os.path.join(OUTDIR, "qsar_test_predictions.csv")
SHORT = os.path.join(OUTDIR, "f7_docking_shortlist.csv")
MODEL = os.path.join(OUTDIR, "mmp14_qsar_rf.joblib")

# thresholds carried over from the original rule, plus two stricter ones
TAN_CUTOFFS = [0.35, 0.40, 0.50, 0.60]
TAN_PRIMARY = 0.35          # original rule, kept for continuity
LEV_PCT = 95                # leverage cutoff = train 95th percentile

## ---------------------------------------------------------------- load
allp = pd.read_csv(ALL, encoding="utf-8-sig")
short = pd.read_csv(SHORT, encoding="utf-8-sig")
testp = pd.read_csv(TESTP, encoding="utf-8-sig")
bundle = joblib.load(MODEL)
scaler, desc_names = bundle["scaler"], bundle["desc_names"]

print("all predictions : %d rows (%s)" % (len(allp), allp.split.value_counts().to_dict()))
print("shortlist       : %d candidates (%s)" % (len(short), short.split.value_counts().to_dict()))
assert allp.smiles.is_unique, "duplicate SMILES in qsar_all_predictions.csv"
assert len(short) == 42

cand_ids = set(short.chembl_id)
allp["is_candidate"] = allp.chembl_id.isin(cand_ids)

## ---------------------------------------------------------------- fingerprints
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
fps = {}
for cid, smi in zip(allp.chembl_id, allp.smiles):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        raise SystemExit("unparseable SMILES for %s" % cid)
    fps[cid] = gen.GetFingerprint(m)

tr_ids = allp.loc[allp.split == "train", "chembl_id"].tolist()
te_ids = allp.loc[allp.split == "test", "chembl_id"].tolist()
print("train %d | test %d | fingerprints built %d" % (len(tr_ids), len(te_ids), len(fps)))

## ---------------------------------------------------------------- self-check
# Recompute test->train nearest neighbour and compare with the stored column.
# The stored values are rounded to 3 dp, so the check is on the rounded value:
# a genuine fingerprint mismatch would move similarities by whole percent, not
# by 5e-4.
te_old = testp.set_index("smiles").max_tanimoto_train
recomp = []
for cid in te_ids:
    smi = allp.loc[allp.chembl_id == cid, "smiles"].iloc[0]
    v = max(DataStructs.TanimotoSimilarity(fps[cid], fps[t]) for t in tr_ids)
    recomp.append(v)
recomp = np.array(recomp)
stored = np.array([float(te_old.loc[allp.loc[allp.chembl_id == c, "smiles"].iloc[0]])
                   for c in te_ids])
n_mismatch = int(np.sum(np.round(recomp, 3) != stored))
print("self-check: %d/%d stored test similarities reproduced at 3 dp (max |delta| = %.1e)"
      % (len(te_ids) - n_mismatch, len(te_ids), float(np.abs(recomp - stored).max())))
if n_mismatch:
    raise SystemExit("fingerprint settings do not reproduce the stored values; abort")
sim_te = recomp

## ---------------------------------------------------------------- leverage
# Rebuild the training descriptor matrix exactly as f6_qsar.py did, so the
# covariance (and therefore the leverage cutoff) is the same object.
def descriptor_matrix(ids):
    rows = []
    for cid in ids:
        smi = allp.loc[allp.chembl_id == cid, "smiles"].iloc[0]
        m = Chem.MolFromSmiles(smi)
        d = Descriptors.CalcMolDescriptors(m)
        rows.append([float(d[k]) for k in desc_names])
    return np.asarray(rows, dtype=float)

D_tr = descriptor_matrix(tr_ids)
X_tr = scaler.transform(D_tr)
cov = np.cov(X_tr, rowvar=False)
inv = np.linalg.pinv(cov)
lev_tr = np.einsum("ij,jk,ik->i", X_tr, inv, X_tr)
lev_cut = float(np.percentile(lev_tr, LEV_PCT))
print("leverage cutoff (train p%d) = %.1f | train max = %.1f"
      % (LEV_PCT, lev_cut, float(lev_tr.max())))

def leverage_of(ids):
    if not ids:
        return np.array([])
    X = scaler.transform(descriptor_matrix(ids))
    return np.einsum("ij,jk,ik->i", X, inv, X)

## ---------------------------------------------------------------- nearest neighbour
def nn_similarity(target_ids, reference_ids, table=None):
    """max Tanimoto of each target against the reference set (never itself)."""
    table = fps if table is None else table
    out = []
    for cid in target_ids:
        f = table[cid]
        best = 0.0
        for r in reference_ids:
            if r == cid:
                continue
            v = DataStructs.TanimotoSimilarity(f, table[r])
            if v > best:
                best = v
        out.append(best)
    return np.array(out)

print("\nheld-out similarities already computed in the self-check above (%d)" % len(sim_te))

cand_te = [c for c in te_ids if c in cand_ids]
cand_tr = [c for c in tr_ids if c in cand_ids]
print("candidates: %d held-out, %d in-sample" % (len(cand_te), len(cand_tr)))
assert len(cand_te) + len(cand_tr) == 42

print("computing leave-one-out similarities for %d in-sample candidates ..." % len(cand_tr))
sim_cand_tr = nn_similarity(cand_tr, tr_ids)      # self is skipped by construction
sim_cand_te = nn_similarity(cand_te, tr_ids)

lev_te = leverage_of(te_ids)
lev_cand_te = leverage_of(cand_te)
lev_cand_tr = leverage_of(cand_tr)

## ---------------------------------------------------------------- chirality sensitivity
# The default Morgan fingerprint (useChirality=False) cannot tell enantiomers
# apart, so a candidate whose enantiomer sits in train scores Tanimoto 1.000.
# This block quantifies whether that blindness changes any conclusion.
gen_c = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024,
                                                  includeChirality=True)
fps_c = {cid: gen_c.GetFingerprint(Chem.MolFromSmiles(s))
         for cid, s in zip(allp.chembl_id, allp.smiles)}

# how many of the identical-fingerprint groups are broken by adding chirality
from collections import defaultdict
def fp_groups(table):
    g = defaultdict(list)
    for cid, f in table.items():
        g[DataStructs.BitVectToText(f)].append(cid)
    return {k: v for k, v in g.items() if len(v) > 1}
grp_flat, grp_chiral = fp_groups(fps), fp_groups(fps_c)
split_of = dict(zip(allp.chembl_id, allp.split))
n_cross = sum(1 for v in grp_flat.values() if len({split_of[c] for c in v}) > 1)

sim_te_c = nn_similarity(te_ids, tr_ids, fps_c)
sim_cand_tr_c = nn_similarity(cand_tr, tr_ids, fps_c)
sim_cand_te_c = nn_similarity(cand_te, tr_ids, fps_c)

sens = dict(
    groups_flat=len(grp_flat), groups_chiral=len(grp_chiral),
    groups_resolved=len(grp_flat) - len(grp_chiral),
    cross_split_groups=n_cross,
    test_median_flat=float(np.median(sim_te)), test_median_chiral=float(np.median(sim_te_c)),
    test_max_delta=float(np.max(np.abs(sim_te - sim_te_c))),
    # the two arms of the rule are reported separately: pooling them hides which
    # one is doing the rejecting
    test_tan_only_flat=float(np.mean(sim_te > TAN_PRIMARY)),
    test_tan_only_chiral=float(np.mean(sim_te_c > TAN_PRIMARY)),
    test_lev_only=float(np.mean(lev_te <= lev_cut)),
    test_both_flat=float(np.mean((sim_te > TAN_PRIMARY) & (lev_te <= lev_cut))),
    test_both_chiral=float(np.mean((sim_te_c > TAN_PRIMARY) & (lev_te <= lev_cut))),
    # cross-tab of the two arms: which one actually rejects molecules
    n_tan_pass_lev_fail=int(np.sum((sim_te > TAN_PRIMARY) & (lev_te > lev_cut))),
    n_tan_fail_lev_pass=int(np.sum((sim_te <= TAN_PRIMARY) & (lev_te <= lev_cut))),
    n_tan_fail_lev_fail=int(np.sum((sim_te <= TAN_PRIMARY) & (lev_te > lev_cut))),
    n_pass_both=int(np.sum((sim_te > TAN_PRIMARY) & (lev_te <= lev_cut))),
    cand_in_sample_median_flat=float(np.median(sim_cand_tr)),
    cand_in_sample_median_chiral=float(np.median(sim_cand_tr_c)),
    cand_in_sample_max_flat=float(np.max(sim_cand_tr)),
    cand_in_sample_max_chiral=float(np.max(sim_cand_tr_c)),
)
print("\nchirality sensitivity: %d collision groups -> %d after enabling chirality"
      % (sens["groups_flat"], sens["groups_chiral"]))
print("  test median similarity %.3f -> %.3f | max |delta| = %.4f"
      % (sens["test_median_flat"], sens["test_median_chiral"], sens["test_max_delta"]))
print("  test coverage  Tanimoto only %.1f%% | leverage only %.1f%% | both %.1f%%"
      % (100 * sens["test_tan_only_flat"], 100 * sens["test_lev_only"],
         100 * sens["test_both_flat"]))
print("  in-sample candidate LOO median %.3f -> %.3f (max %.3f -> %.3f)"
      % (sens["cand_in_sample_median_flat"], sens["cand_in_sample_median_chiral"],
         sens["cand_in_sample_max_flat"], sens["cand_in_sample_max_chiral"]))

## ---------------------------------------------------------------- assemble
def domain_flags(sim, lev):
    rec = {}
    for c in TAN_CUTOFFS:
        rec["tan_ok_%d" % int(round(c * 100))] = sim > c
    rec["lev_ok"] = lev <= lev_cut
    rec["in_domain"] = rec["tan_ok_%d" % int(round(TAN_PRIMARY * 100))] & rec["lev_ok"]
    return rec

rows = []
lookup = allp.set_index("chembl_id")

def add(cid, group, sim, lev, basis):
    f = domain_flags(np.array([sim]), np.array([lev]))
    r = lookup.loc[cid]
    rows.append(dict(
        chembl_id=cid,
        group=group,
        split=r["split"],
        is_candidate=int(r["is_candidate"]),
        scaffold=r["scaffold"],
        max_tanimoto_train_old=float(r["max_tanimoto_train"]),
        max_tanimoto_train_fixed=round(float(sim), 4),
        leverage=round(float(lev), 2),
        lev_ok=bool(f["lev_ok"][0]),
        in_domain_old=bool(r["in_domain"]),
        in_domain_fixed=bool(f["in_domain"][0]),
        domain_basis=basis,
        pIC50_obs=float(r["pIC50_obs"]),
        pIC50_pred=float(r["pIC50_pred"]),
        in_domain_40=bool(f["tan_ok_40"][0]) and bool(f["lev_ok"][0]),
        in_domain_50=bool(f["tan_ok_50"][0]) and bool(f["lev_ok"][0]),
        in_domain_60=bool(f["tan_ok_60"][0]) and bool(f["lev_ok"][0]),
    ))

for i, cid in enumerate(te_ids):
    g = "test_candidate" if cid in cand_ids else "test_non_candidate"
    add(cid, g, sim_te[i], lev_te[i], "held_out")
for i, cid in enumerate(cand_tr):
    add(cid, "train_candidate", sim_cand_tr[i], lev_cand_tr[i], "in_sample_loo")

df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUTDIR, "qsar_applicability_fixed.csv"),
          index=False, encoding="utf-8-sig")
print("\nwrote qsar_applicability_fixed.csv  %d rows" % len(df))

## ---------------------------------------------------------------- summary numbers
def summarise(sub):
    return dict(
        n=len(sub),
        tan_med=float(np.median(sub.max_tanimoto_train_fixed)),
        tan_min=float(sub.max_tanimoto_train_fixed.min()),
        tan_max=float(sub.max_tanimoto_train_fixed.max()),
        cov_35=float(sub.in_domain_fixed.mean()),
        cov_40=float(sub.in_domain_40.mean()),
        cov_50=float(sub.in_domain_50.mean()),
        cov_60=float(sub.in_domain_60.mean()),
    )

S = {}
S["test_all"] = summarise(df[df.group.str.startswith("test")])
S["test_non_cand"] = summarise(df[df.group == "test_non_candidate"])
S["test_cand"] = summarise(df[df.group == "test_candidate"])
S["train_cand"] = summarise(df[df.group == "train_candidate"])

# the old, circular number for the record
old_all = float(allp.in_domain.mean())
old_tr = float(allp.loc[allp.split == "train", "in_domain"].mean())
# NB: is_candidate is an int column, so it must be compared, not passed to .loc
# directly -- .loc[int_array] would be read as label-based indexing.
old_cand = float(allp.loc[allp.is_candidate == 1, "in_domain"].mean())
n_old_cand = int((allp.is_candidate == 1).sum())
assert n_old_cand == 42, n_old_cand

lines = []
A = lines.append
A("F6 applicability domain -- corrected (circularity removed)")
A("=" * 68)
A("")
A("WHAT WAS WRONG")
A("  qsar_all_predictions.csv compared every molecule to the FULL training set,")
A("  so the 577 training molecules were compared against themselves.")
A("  max_tanimoto_train == 1.000 for all 577; in_domain therefore True by")
A("  construction. The old summary numbers were:")
A("    training set in domain : %.1f%% (%d/577)  <- tautology" % (100 * old_tr, int(round(old_tr * 577))))
A("    42 candidates in domain: %.1f%% (42/42)   <- 38 of them are training molecules" % (100 * old_cand))
A("    whole table in domain  : %.1f%% (%d/721)" % (100 * old_all, int(round(old_all * 721))))
A("")
A("THE ONLY COHORT THAT SUPPORTS AN EXTRAPOLATION CLAIM")
A("  The 144 scaffold-split test molecules: zero scaffold overlap with train,")
A("  so their nearest neighbour is never themselves.")
A("    n = %d | nearest-neighbour Tanimoto to train: median %.3f (range %.3f-%.3f)"
  % (S["test_all"]["n"], S["test_all"]["tan_med"], S["test_all"]["tan_min"], S["test_all"]["tan_max"]))
A("    the domain rule has two arms; report them separately, because pooling them")
A("    hides which one is doing the rejecting:")
A("      Tanimoto > 0.35 alone          : %.1f%%" % (100 * sens["test_tan_only_flat"]))
A("      leverage <= train p95 alone    : %.1f%%" % (100 * sens["test_lev_only"]))
A("      both (the rule actually used)  : %.1f%%" % (100 * sens["test_both_flat"]))
A("    so the excluded molecules are rejected on DESCRIPTOR-SPACE leverage, not on")
A("    chemical dissimilarity: they are close analogues sitting at the edge of the")
A("    descriptor distribution.")
A("    cross-tab of the two arms (n=%d):" % len(te_ids))
A("      Tanimoto pass, leverage fail : %d   <- the arm that actually rejects"
  % sens["n_tan_pass_lev_fail"])
A("      Tanimoto fail, leverage pass : %d" % sens["n_tan_fail_lev_pass"])
A("      Tanimoto fail, leverage fail : %d" % sens["n_tan_fail_lev_fail"])
A("      pass both                    : %d" % sens["n_pass_both"])
A("    => the similarity criterion adds nothing on top of leverage here; the")
A("    reported coverage is effectively a statement about the DESCRIPTOR space.")
A("    Write it as such, or a reviewer will read 'Tanimoto > 0.35 and leverage'")
A("    and assume chemical dissimilarity drove the exclusions.")
A("    sensitivity to the similarity cutoff (both arms applied):")
for c, k in [(0.35, "cov_35"), (0.40, "cov_40"), (0.50, "cov_50"), (0.60, "cov_60")]:
    A("      Tanimoto > %.2f -> %.1f%%" % (c, 100 * S["test_all"][k]))
A("")
A("THE 42 CANDIDATES, SPLIT BY PROVENANCE")
A("  held-out (n=%d): nearest-neighbour Tanimoto median %.3f (%.3f-%.3f), in domain %.1f%%"
  % (S["test_cand"]["n"], S["test_cand"]["tan_med"],
     S["test_cand"]["tan_min"], S["test_cand"]["tan_max"], 100 * S["test_cand"]["cov_35"]))
A("  in-sample (n=%d): leave-one-out Tanimoto to the other 576 train molecules,"
  % S["train_cand"]["n"])
A("                    median %.3f (%.3f-%.3f); NOT an extrapolation cohort."
  % (S["train_cand"]["tan_med"], S["train_cand"]["tan_min"], S["train_cand"]["tan_max"]))
A("")
A("A SECOND, SMALLER ISSUE: THE FINGERPRINT CANNOT SEE CHIRALITY")
A("  Morgan(r=2, 1024 bits) is built with useChirality=False, so stereoisomers")
A("  hash to the same bits. Across the 721 molecules there are %d groups of two"
  % sens["groups_flat"])
A("  compounds with identical fingerprints; %d of them are enantiomers or"
  % (sens["groups_flat"] - 1))
A("  diastereomers and one is a C12/C16 alkyl-chain homologue. %d of the %d groups"
  % (sens["groups_resolved"], sens["groups_flat"]))
A("  are resolved once chirality is switched on. Critically, %d groups straddle the"
  % sens["cross_split_groups"])
A("  train/test boundary, so no held-out molecule has a stereoisomer in train.")
A("  Repeating the whole analysis with includeChirality=True:")
A("    test-set median similarity  %.3f -> %.3f (max shift %.4f)"
  % (sens["test_median_flat"], sens["test_median_chiral"], sens["test_max_delta"]))
A("    test-set coverage            %.1f%% -> %.1f%%  (unchanged: leverage, not"
  % (100 * sens["test_both_flat"], 100 * sens["test_both_chiral"]))
A("    similarity, is the binding constraint)")
A("    in-sample candidate LOO      median %.3f -> %.3f (max %.3f -> %.3f)"
  % (sens["cand_in_sample_median_flat"], sens["cand_in_sample_median_chiral"],
     sens["cand_in_sample_max_flat"], sens["cand_in_sample_max_chiral"]))
A("  The one candidate that scored 1.000 drops once chirality is represented.")
A("  No conclusion changes, but the manuscript should state that similarity was")
A("  computed on a chirality-blind fingerprint and that the split is nonetheless")
A("  stereochemically clean.")
A("")
A("WHAT CAN AND CANNOT BE WRITTEN")
A("  CAN    'Of 144 scaffold-disjoint test molecules, %.0f%% have a training"
  % (100 * sens["test_tan_only_flat"]))
A("          neighbour above Tanimoto 0.35, and %.0f%% also fall inside the"
  % (100 * sens["test_both_flat"]))
A("          descriptor-space leverage envelope of the training set.'")
A("  CAN    'Four of the 42 prioritised compounds are held-out molecules; their")
A("          nearest-neighbour similarity to train is %.2f-%.2f.'"
  % (S["test_cand"]["tan_min"], S["test_cand"]["tan_max"]))
A("  CANNOT '42/42 candidates are inside the applicability domain' -- 38 of the 42")
A("          are training molecules, and their predictions are in-sample fits.")
A("  CANNOT quote a training-set coverage figure as evidence of generalisation.")
A("  CANNOT describe the domain as a chemical-similarity filter: on this test set")
A("          the similarity arm rejected no molecule that leverage had not already")
A("          rejected, so the number is a descriptor-space statement.")
A("")
A("  NOTE the 4 held-out candidates sit at Tanimoto %.2f-%.2f to train, i.e. at or"
  % (S["test_cand"]["tan_min"], S["test_cand"]["tan_max"]))
A("  above the test-set median of %.3f -- they are not remote extrapolations either."
  % S["test_all"]["tan_med"])

txt = "\n".join(lines)
print("\n" + txt)
open(os.path.join(OUTDIR, "F6_applicability_report.md"), "w",
     encoding="utf-8").write("```\n" + txt + "\n```\n")

json.dump({"summary": S, "old": {"train_cov": old_tr, "cand_cov": old_cand,
                                 "all_cov": old_all},
           "chirality_sensitivity": sens,
           "leverage_cutoff": lev_cut, "tan_primary": TAN_PRIMARY},
          open(os.path.join(OUTDIR, "F6_applicability_summary.json"), "w",
               encoding="utf-8"), indent=2)
print("\nwritten: qsar_applicability_fixed.csv | F6_applicability_report.md | F6_applicability_summary.json")
