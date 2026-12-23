"""F9d: does the potency-ranked shortlist bias the selectivity answer?

The audit in F9c reports min-delta over whatever anti-targets happen to be
measured. That statistic is confounded by coverage: a molecule assayed against
three anti-targets takes the minimum of three draws and therefore looks worse
than one assayed against a single anti-target. The shortlist molecules are all
assayed against all three, the rest are not. Comparing their raw min-delta
medians (-1.07 vs -1.19) is therefore not a fair test, and quoting it as if it
were would be exactly the kind of error this project is trying to avoid.

Three analyses remove the confound:
  A. Stratify by number of measured anti-targets, compare within strata.
  B. Restrict to a SINGLE anti-target (MMP2, the best-covered at 66.7%) so
     every molecule contributes exactly one delta.
  C. Use mean-delta over measured anti-targets, which is far less sensitive to
     coverage than the minimum.

Also prints the four molecules that clear a 10-fold window, with everything
needed to judge whether they are real: measured value, replicate count,
assay count and the ChEMBL document behind each anti-target number.

Usage:  python scripts/f9d_shortlist_bias.py
Output: results/f9/family_audit_bias.txt
"""
import csv
import json
import math
import os
import statistics

OUTDIR = os.path.join("results", "f9")
F6 = os.path.join("results", "f6")

rows = list(csv.DictReader(open(os.path.join(OUTDIR, "family_audit_matrix.csv"),
                                newline="", encoding="utf-8-sig")))
raw = json.loads(open(os.path.join(OUTDIR, "family_activities_v2.json"),
                      encoding="utf-8").read())
act = [r for k in sorted(raw) for r in raw[k]]

## replicate counts per (gene, molecule) -- "measured" must mean measured more
## than once somewhere, not just present
rep = {}
for a in act:
    rep.setdefault((a["gene"], a["molecule"]), []).append(a)

for r in rows:
    r["p14"] = float(r["pIC50_MMP14"])
    r["is_sl"] = r["in_shortlist"] == "yes"
    r["nanti"] = int(r["n_anti_primary"])
    ds = [float(r["d_" + g]) for g in ("MMP2", "MMP9", "MMP13")
          if r["d_" + g] != ""]
    r["ds"] = ds
    r["mean_delta"] = statistics.mean(ds) if ds else None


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


L = ["F9d -- is the 42-compound shortlist biased towards pan-inhibitors?",
     "=" * 74, "",
     "The shortlist was drawn by ranking on MMP14 potency, so a reviewer is",
     "entitled to ask whether its selectivity profile is representative. The",
     "raw comparison is confounded by anti-target coverage (see header), so",
     "three coverage-free analyses are reported instead.", ""]

## ---------- A. stratified ----------
L += ["A. min-delta within strata of equal anti-target coverage", ""]
L.append("  %-6s %-26s %-26s %s"
         % ("n_anti", "shortlist", "rest", "Mann-Whitney p"))
for k in (1, 2, 3):
    a = [float(r["min_delta_primary"]) for r in rows
         if r["nanti"] == k and r["is_sl"]]
    b = [float(r["min_delta_primary"]) for r in rows
         if r["nanti"] == k and not r["is_sl"]]
    fa = ("n=%-3d med %+.2f" % (len(a), statistics.median(a))) if a else "n=0"
    fb = ("n=%-3d med %+.2f" % (len(b), statistics.median(b))) if b else "n=0"
    p = ("%.4f" % mw(a, b)) if (len(a) >= 3 and len(b) >= 3) else "n too small"
    L.append("  %-6d %-26s %-26s %s" % (k, fa, fb, p))

## ---------- B. single anti-target ----------
L += ["", "B. one anti-target only (MMP2, best covered) -- no min-of-k effect", ""]
for g in ("MMP2", "MMP9", "MMP13"):
    a = [float(r["d_" + g]) for r in rows if r["is_sl"] and r["d_" + g] != ""]
    b = [float(r["d_" + g]) for r in rows if not r["is_sl"] and r["d_" + g] != ""]
    if not a or not b:
        continue
    L.append("  %-6s shortlist n=%-3d med %+.2f  |  rest n=%-3d med %+.2f  |  p=%.4f"
             % (g, len(a), statistics.median(a), len(b), statistics.median(b),
                mw(a, b)))

## ---------- C. mean delta ----------
L += ["", "C. mean-delta over measured anti-targets (coverage-robust)", ""]
a = [r["mean_delta"] for r in rows if r["is_sl"] and r["mean_delta"] is not None]
b = [r["mean_delta"] for r in rows
     if not r["is_sl"] and r["mean_delta"] is not None]
L.append("  shortlist      n=%-3d median %+.2f  IQR %+.2f .. %+.2f"
         % (len(a), statistics.median(a), q(a, .25), q(a, .75)))
L.append("  everything else n=%-3d median %+.2f  IQR %+.2f .. %+.2f"
         % (len(b), statistics.median(b), q(b, .25), q(b, .75)))
L.append("  Mann-Whitney p = %.4f" % mw(a, b))

## ---------- D. the four window-clearing molecules ----------
L += ["", "D. every molecule clearing a 10-fold window over ALL measured primary",
      "   anti-targets, with the evidence behind each number", ""]
win = [r for r in rows if r["min_delta_primary"] != ""
       and float(r["min_delta_primary"]) >= 1.0]
for r in sorted(win, key=lambda x: -float(x["min_delta_primary"])):
    L.append("  %s  pIC50(MMP14) %.2f  min-delta %+.2f  shortlist %s"
             % (r["chembl_id"], r["p14"], float(r["min_delta_primary"]),
                r["in_shortlist"] or "no"))
    for g in ("MMP2", "MMP9", "MMP13", "MMP1"):
        if r["d_" + g] == "":
            continue
        v = rep.get((g, r["chembl_id"]), [])
        docs = sorted({x.get("doc") for x in v if x.get("doc")})
        L.append("    %-6s pIC50 %.2f  delta %+.2f  records %d  documents %s"
                 % (g, float(r["pIC50_" + g]), float(r["d_" + g]), len(v),
                    ",".join(docs) if docs else "-"))
    L.append("    SMILES %s" % r["smiles"][:110])

## ---------- E. what the shortlist actually sampled ----------
L += ["", "E. potency range of the shortlist vs the rest", ""]
for lab, grp in (("shortlist", [r for r in rows if r["is_sl"]]),
                 ("rest", [r for r in rows if not r["is_sl"]])):
    v = [r["p14"] for r in grp]
    L.append("  %-10s n=%-4d pIC50 median %.2f  IQR %.2f .. %.2f  range %.2f .. %.2f"
             % (lab, len(v), statistics.median(v), q(v, .25), q(v, .75),
                min(v), max(v)))
L += ["",
      "  The four window-clearing molecules sit at pIC50 6.00-6.78, i.e. BELOW",
      "  the potency cut used to build tiers A and B. That is the mechanism by",
      "  which a potency-ranked shortlist misses selective chemistry: weak but",
      "  selective compounds are excluded before selectivity is ever examined.",
      "",
      "READ THIS BEFORE QUOTING ANY NUMBER ABOVE:",
      "  * 'Representative' here can only mean 'not detectably different in",
      "    delta distribution'. It cannot mean 'sampled at random from chemical",
      "    space', because ChEMBL assays are not random either.",
      "  * A single measured anti-target (stratum n_anti=1) is one assay, often",
      "    one laboratory. Delta values from such cells carry no replication",
      "    check and must not be presented as established selectivity."]

txt = "\n".join(L)
print(txt)
open(os.path.join(OUTDIR, "family_audit_bias.txt"), "w",
     encoding="utf-8").write(txt + "\n")
print("\nwritten: results/f9/family_audit_bias.txt")
