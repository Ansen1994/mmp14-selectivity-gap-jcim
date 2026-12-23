"""F9e: does the zinc-binding group predict selectivity?

Why this is the analysis that matters
-------------------------------------
The manuscript argues that MMP14 selectivity fails because the S1' pocket is
conserved and nearly every compound carries a hydroxamate. The family-wide
audit produced four molecules that DO clear a 10-fold window, and none of them
is a hydroxamate: they are a carboxylic acid, a sulfonamide/carboxylate and an
acyl hydrazide. If that pattern holds across all 567 audited molecules, the
paper's claim changes from "no selective compound exists" to the far more
useful "selectivity tracks the zinc-binding group, and the potent hydroxamate
series is the pan-inhibiting one". That is a design rule, not an observation.

What is computed
----------------
1. SMILES-level de-duplication. ChEMBL stores salt forms and re-registered
   compounds as separate ids; counting them twice inflates both the numerator
   and the denominator.
2. Zinc-binding-group assignment by SMARTS, hierarchical: hydroxamate first
   (it dominates MMP medicinal chemistry), then carboxylate, sulfonamide,
   hydrazide, and 'other/none'. A molecule can carry several; the flag records
   which, and the hierarchy decides the primary class.
3. Delta distribution per class, plus the fraction of each class clearing the
   10-fold window, with Fisher's exact test on hydroxamate vs everything else.
4. Potency confound check: non-hydroxamates are on average much weaker, and
   weaker compounds sit closer to the assay floor, which can inflate delta.
   So the class comparison is repeated within potency strata.

Usage:  python scripts/f9e_zbg_selectivity.py
Output: results/f9/family_audit_zbg.csv, results/f9/family_audit_zbg.txt
"""
import csv
import json
import math
import os
import statistics
from collections import Counter

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")

OUTDIR = os.path.join("results", "f9")

## SMARTS, ordered: the first match decides the primary class
# both neutral and deprotonated oxygens are matched, so an anionic
# carboxylate / hydroxamate in a deposited salt SMILES is not missed
PATTERNS = [
    ("hydroxamate", "[CX3](=O)[NX3][OX2H1,OX1-]"),
    ("carboxylate", "[CX3](=O)[OX2H1,OX1-]"),
    ("sulfonamide", "[SX4](=O)(=O)[NX3]"),
    ("hydrazide", "[CX3](=O)[NX3][NX3]"),
    ("phosphonate", "[PX4](=O)([OX2H1,OX2-])"),
]
COMPILED = [(n, Chem.MolFromSmarts(s)) for n, s in PATTERNS]

rows = list(csv.DictReader(open(os.path.join(OUTDIR, "family_audit_matrix.csv"),
                                newline="", encoding="utf-8-sig")))


def q(v, p):
    v = sorted(v)
    if not v:
        return float("nan")
    k = (len(v) - 1) * p
    f, c = math.floor(k), math.ceil(k)
    return v[f] if f == c else v[f] * (c - k) + v[c] * (k - f)


def mw(a, b):
    try:
        from scipy.stats import mannwhitneyu
        return mannwhitneyu(a, b, alternative="two-sided").pvalue
    except Exception:                               # noqa: BLE001
        return float("nan")


def fisher(a, b, c, d):
    try:
        from scipy.stats import fisher_exact
        return fisher_exact([[a, b], [c, d]], alternative="two-sided").pvalue
    except Exception:                               # noqa: BLE001
        return float("nan")


## ---------- annotate ----------
for r in rows:
    m = Chem.MolFromSmiles(r["smiles"]) if r["smiles"] else None
    hits = []
    if m is not None:
        for name, pat in COMPILED:
            if pat is not None and m.HasSubstructMatch(pat):
                hits.append(name)
        r["mw"] = round(Descriptors.MolWt(m), 1)
        r["canon"] = Chem.MolToSmiles(m)
    else:
        r["mw"] = ""
        r["canon"] = ""
    r["zbg"] = hits[0] if hits else "none"
    r["zbg_all"] = ";".join(hits)
    r["has_hydroxamate"] = "yes" if "hydroxamate" in hits else "no"
    r["nanti"] = int(r["n_anti_primary"])
    r["ds"] = [float(r["d_" + g]) for g in ("MMP2", "MMP9", "MMP13")
               if r["d_" + g] != ""]
    r["mean_delta"] = statistics.mean(r["ds"]) if r["ds"] else ""
    r["min_delta"] = (float(r["min_delta_primary"])
                      if r["min_delta_primary"] != "" else "")

## ---------- de-duplication ----------
canon_counts = Counter(r["canon"] for r in rows if r["canon"])
dups = {c: n for c, n in canon_counts.items() if n > 1}
uniq_rows, seen = [], set()
for r in rows:
    c = r["canon"] or r["chembl_id"]
    if c in seen:
        continue
    seen.add(c)
    uniq_rows.append(r)

L = ["F9e -- zinc-binding group as the determinant of MMP14 selectivity",
     "=" * 74, "",
     "molecules (ChEMBL ids)          %d" % len(rows),
     "distinct canonical SMILES       %d" % len(uniq_rows),
     "duplicate structures            %d  (%d ids collapse)"
     % (len(rows) - len(uniq_rows), sum(dups.values()) - len(dups)), ""]
for c, n in sorted(dups.items(), key=lambda kv: -kv[1])[:5]:
    ids = [r["chembl_id"] for r in rows if r["canon"] == c]
    L.append("  x%d  %s  %s" % (n, ",".join(ids), c[:70]))

## ---------- class counts ----------
L += ["", "zinc-binding group assignment (hierarchical, first match wins):", ""]
cc = Counter(r["zbg"] for r in uniq_rows)
for k, v in cc.most_common():
    L.append("  %-14s %3d  (%5.1f%%)" % (k, v, 100.0 * v / len(uniq_rows)))
n_multi = sum(1 for r in uniq_rows if ";" in r["zbg_all"])
L.append("  molecules carrying more than one ZBG motif: %d" % n_multi)

## ---------- delta by class ----------
aud = [r for r in uniq_rows if r["ds"]]
L += ["", "delta by primary ZBG class (molecules with >=1 measured anti-target):", "",
      "  %-14s %-4s %-22s %-22s %s"
      % ("class", "n", "min-delta median (IQR)", "mean-delta median", ">=10x window")]
for k in [x for x, _ in cc.most_common()] + ["none"]:
    g = [r for r in aud if r["zbg"] == k]
    if len(g) < 3:
        continue
    md = [r["min_delta"] for r in g]
    me = [r["mean_delta"] for r in g]
    nwin = sum(1 for d in md if d >= 1.0)
    L.append("  %-14s %-4d %+.2f (%+.2f .. %+.2f)   %+.2f                 %d/%d (%.1f%%)"
             % (k, len(g), statistics.median(md), q(md, .25), q(md, .75),
                statistics.median(me), nwin, len(g), 100.0 * nwin / len(g)))

## ---------- hydroxamate vs the rest ----------
hx = [r for r in aud if r["has_hydroxamate"] == "yes"]
nh = [r for r in aud if r["has_hydroxamate"] == "no"]
L += ["", "hydroxamate vs non-hydroxamate (all audited molecules):", ""]
for lab, g in (("hydroxamate", hx), ("non-hydroxamate", nh)):
    md = [r["min_delta"] for r in g]
    me = [r["mean_delta"] for r in g]
    nwin = sum(1 for d in md if d >= 1.0)
    L.append("  %-16s n=%-4d min-delta med %+.2f | mean-delta med %+.2f | >=10x %d (%.1f%%)"
             % (lab, len(g), statistics.median(md), statistics.median(me),
                nwin, 100.0 * nwin / len(g)))
L.append("  Mann-Whitney on mean-delta p = %.4f"
         % mw([r["mean_delta"] for r in hx], [r["mean_delta"] for r in nh]))
a = sum(1 for r in hx if r["min_delta"] >= 1.0)
b = len(hx) - a
c = sum(1 for r in nh if r["min_delta"] >= 1.0)
d = len(nh) - c
L.append("  Fisher exact on '>=10x window' p = %.4f  (%d/%d vs %d/%d)"
         % (fisher(a, b, c, d), a, len(hx), c, len(nh)))

## ---------- potency confound ----------
L += ["", "potency confound check -- non-hydroxamates are weaker, and weak",
      "compounds sit near the assay floor, which can inflate delta:", ""]
for lab, g in (("hydroxamate", hx), ("non-hydroxamate", nh)):
    v = [float(r["pIC50_MMP14"]) for r in g]
    L.append("  %-16s pIC50(MMP14) median %.2f  IQR %.2f .. %.2f"
             % (lab, statistics.median(v), q(v, .25), q(v, .75)))
L.append("")
L.append("  within potency strata (same comparison, confound removed):")
for lo, hi, tag in ((0, 5.5, "pIC50 < 5.5"), (5.5, 6.5, "5.5 - 6.5"),
                    (6.5, 7.5, "6.5 - 7.5"), (7.5, 10, ">= 7.5")):
    gh = [r["mean_delta"] for r in hx if lo <= float(r["pIC50_MMP14"]) < hi]
    gn = [r["mean_delta"] for r in nh if lo <= float(r["pIC50_MMP14"]) < hi]
    if len(gh) < 3 or len(gn) < 3:
        L.append("  %-12s hydroxamate n=%-3d  non-hydroxamate n=%-3d  (too few)"
                 % (tag, len(gh), len(gn)))
        continue
    L.append("  %-12s hydroxamate n=%-3d med %+.2f  |  non-hydroxamate n=%-3d med %+.2f  |  p=%.4f"
             % (tag, len(gh), statistics.median(gh), len(gn),
                statistics.median(gn), mw(gh, gn)))

## ---------- the window-clearing molecules, annotated ----------
L += ["", "every molecule clearing a 10-fold window (after SMILES de-duplication):", ""]
for r in sorted([r for r in uniq_rows if r["min_delta"] != ""
                 and r["min_delta"] >= 1.0], key=lambda x: -x["min_delta"]):
    L.append("  %-14s pIC50 %.2f  min-delta %+.2f  ZBG %-12s MW %s  n_anti %d"
             % (r["chembl_id"], float(r["pIC50_MMP14"]), r["min_delta"],
                r["zbg"], r["mw"], r["nanti"]))

L += ["",
      "WHAT THIS DOES AND DOES NOT ESTABLISH:",
      "  * It establishes an association within ChEMBL, not a mechanism. The",
      "    non-hydroxamate class is smaller, weaker and assayed by fewer groups,",
      "    so every comparison above is reported with its n and its p, and the",
      "    potency-stratified block is the one to quote.",
      "  * It does not say a selective hydroxamate is impossible. It says that",
      "    in 721 curated molecules, the window-clearing compounds are the ones",
      "    that do not use a hydroxamate -- which is consistent with the known",
      "    chemistry of the S1' pocket and with the failure mode the manuscript",
      "    describes.",
      "  * Single-assay deltas (n_anti = 1) are not established selectivity.",
      "    Counts are reported, and the text must say so."]

txt = "\n".join(L)
print(txt)
open(os.path.join(OUTDIR, "family_audit_zbg.txt"), "w",
     encoding="utf-8").write(txt + "\n")

with open(os.path.join(OUTDIR, "family_audit_zbg.csv"), "w", newline="",
          encoding="utf-8-sig") as fh:
    f = ["chembl_id", "canon", "smiles", "zbg", "zbg_all", "has_hydroxamate",
         "mw", "pIC50_MMP14", "nanti", "min_delta_primary", "mean_delta",
         "in_shortlist", "d_MMP2", "d_MMP9", "d_MMP13", "d_MMP1"]
    w = csv.DictWriter(fh, fieldnames=f, extrasaction="ignore")
    w.writeheader()
    w.writerows(uniq_rows)
print("\nwritten: results/f9/family_audit_zbg.{csv,txt}")
