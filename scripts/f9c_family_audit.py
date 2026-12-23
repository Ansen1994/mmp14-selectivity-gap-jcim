"""F9c: family-wide selectivity audit of the ENTIRE MMP14 ChEMBL set.

Why this exists
---------------
The submitted manuscript's selectivity claim rests on a 42-compound shortlist
that was drawn by ranking on MMP14 potency. A reviewer will (correctly) point
out that a potency-ranked shortlist enriches pan-inhibitors, so the observed
absence of a selective compound is partly an artefact of how the list was made.
The only way to answer that without new experiments is to drop the selection
step entirely and ask the question of the whole curated set:

    among ALL 721 ChEMBL molecules that carry a measured MMP14 IC50,
    how many also carry measured anti-target IC50s, and how many of those
    clear a 10-fold MMP14 window?

That is an audit of the field, not a screen of a chosen subset. The answer can
go either way and the manuscript must report whichever it gets.

Design choices that matter
--------------------------
* Anti-targets are addressed by ChEMBL target id resolved earlier by UniProt
  accession (see results/f6/selectivity_cache.json). Never by gene name.
* MMP1 is added here even though the 42-compound analysis omitted it. MMP1 is
  the canonical collagenase anti-target for a collagen-degradation story, and
  leaving it out was a stated weakness. It is reported as a secondary column
  so the primary MMP2/9/13 numbers stay comparable to the manuscript.
* Identical curation rule as the main analysis: IC50 only, standard_units nM,
  standard_relation "=" (censored records dropped), pIC50 = 9 - log10(nM),
  replicates collapsed to the median per (molecule, target).
* Batch size 80: molecule_chembl_id__in with 721 ids overflows the URL, and a
  silent 414 would look like "no data" rather than an error.
* The cache is keyed by (target, batch index) and rewritten after every batch.
  A per-target cache cannot tell "queried, no records" from "never queried",
  so an interrupted run would silently drop whole batches and under-count
  coverage -- which is the one number this audit exists to report.
* EBI occasionally drops the TLS connection mid-run (UNEXPECTED_EOF). Six
  retries with linear backoff plus a short pause between batches is enough;
  the per-batch cache makes a hard failure cheap to resume.

Usage:  python scripts/f9c_family_audit.py
Output: results/f9/family_activities.json     (raw cache)
        results/f9/family_audit_matrix.csv     (one row per molecule)
        results/f9/family_audit_report.txt     (numbers quoted in the paper)
"""
import csv
import json
import math
import os
import statistics
import time
import urllib.parse
import urllib.request

OUTDIR = os.path.join("results", "f9")
F6 = os.path.join("results", "f6")
API = "https://www.ebi.ac.uk/chembl/api/data"
CACHE = os.path.join(OUTDIR, "family_activities.json")

## primary anti-targets (same three as the manuscript) + MMP1 as secondary
PRIMARY = ["MMP2", "MMP9", "MMP13"]
SECONDARY = ["MMP1"]
TID = {"MMP2": "CHEMBL333", "MMP9": "CHEMBL321",
       "MMP13": "CHEMBL280", "MMP1": "CHEMBL332"}
BATCH = 80


def get_json(path, tries=6, timeout=120):
    url = API + path
    last = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as fh:
                return json.loads(fh.read().decode("utf-8"))
        except Exception as e:                      # noqa: BLE001
            last = e
            time.sleep(3 + 3 * k)
    raise RuntimeError("failed after %d tries: %s (%s)" % (tries, url, last))


## ---------- inputs ----------
cur = list(csv.DictReader(open(os.path.join(F6, "mmp14_curated.csv"),
                               newline="", encoding="utf-8-sig")))
mids = [r["chembl_id"] for r in cur]
p14 = {r["chembl_id"]: float(r["pIC50"]) for r in cur}
n14 = {r["chembl_id"]: int(r["n_meas"]) for r in cur}
smiles = {r["chembl_id"]: r["smiles"] for r in cur}
print("curated MMP14 molecules: %d" % len(mids))
assert len(set(mids)) == len(mids)

## shortlist membership, so the audit can be compared with the manuscript
short = set()
sl_path = os.path.join(F6, "f7_docking_shortlist.csv")
if os.path.exists(sl_path):
    short = {r["chembl_id"] for r in
             csv.DictReader(open(sl_path, newline="", encoding="utf-8-sig"))}
print("shortlist molecules: %d" % len(short))

## ---------- fetch ----------
## keyed "GENE|batch", because a flat list cannot distinguish a batch that was
## queried and returned nothing from a batch that was never queried
CACHE = os.path.join(OUTDIR, "family_activities_v2.json")
store = {}
if os.path.exists(CACHE):
    store = json.loads(open(CACHE, encoding="utf-8").read())
    print("cache: %d batches already fetched" % len(store))

nbatches = (len(mids) + BATCH - 1) // BATCH
for gene in PRIMARY + SECONDARY:
    tid = TID[gene]
    for bi, i in enumerate(range(0, len(mids), BATCH)):
        key = "%s|%d" % (gene, bi)
        if key in store:
            continue
        chunk = mids[i:i + BATCH]
        offset, got, keep = 0, 0, []
        while True:
            q = urllib.parse.urlencode({
                "target_chembl_id": tid, "standard_type": "IC50",
                "molecule_chembl_id__in": ",".join(chunk),
                "limit": 1000, "offset": offset})
            js = get_json("/activity.json?" + q)
            recs = js.get("activities") or []
            for a in recs:
                if (a.get("standard_units") or "").strip() != "nM":
                    continue
                if (a.get("standard_relation") or "").strip() != "=":
                    continue
                try:
                    v = float(a["standard_value"])
                except (TypeError, ValueError):
                    continue
                if v <= 0:
                    continue
                keep.append(dict(gene=gene, molecule=a["molecule_chembl_id"],
                                 pIC50=9.0 - math.log10(v),
                                 doc=a.get("document_chembl_id")))
            got += len(recs)
            if not js.get("page_meta", {}).get("next") or not recs:
                break
            offset += 1000
        store[key] = keep
        open(CACHE, "w", encoding="utf-8").write(json.dumps(store))
        print("  %-6s %-12s batch %2d/%2d  records=%d kept=%d"
              % (gene, tid, bi + 1, nbatches, got, len(keep)))
        time.sleep(0.3)
print("written cache:", CACHE)

act = [r for k in sorted(store) for r in store[k]]
print("total activity records: %d" % len(act))

## ---------- collapse replicates ----------
cell = {}
for a in act:
    cell.setdefault((a["gene"], a["molecule"]), []).append(a["pIC50"])
med = {k: float(statistics.median(v)) for k, v in cell.items()}
nrep = {k: len(v) for k, v in cell.items()}
print("distinct (anti-target, molecule) cells with a usable IC50: %d" % len(med))

## ---------- per-molecule audit ----------
rows = []
for m in mids:
    p = p14[m]
    row = dict(chembl_id=m, pIC50_MMP14=round(p, 3), mmp14_n=n14[m],
               in_shortlist="yes" if m in short else "")
    dprim, dall = [], []
    for g in PRIMARY + SECONDARY:
        v = med.get((g, m))
        row["pIC50_" + g] = round(v, 3) if v is not None else ""
        row["n_" + g] = nrep.get((g, m), 0)
        row["d_" + g] = round(p - v, 3) if v is not None else ""
        if v is not None:
            dall.append(p - v)
            if g in PRIMARY:
                dprim.append(p - v)
    row["n_anti_primary"] = len(dprim)
    row["min_delta_primary"] = round(min(dprim), 3) if dprim else ""
    row["min_delta_all4"] = round(min(dall), 3) if dall else ""
    ## graduated window, identical thresholds to the manuscript
    def band(d):
        if d == "":
            return "no anti-target data"
        if d >= 1.0:
            return "MMP14 >10x"
        if d >= 0.5:
            return "MMP14 3-10x"
        if d >= -0.3:
            return "non-selective (<3x)"
        if d >= -1.0:
            return "anti-target 3-10x"
        return "anti-target >10x"
    row["selectivity_primary"] = band(row["min_delta_primary"])
    row["selectivity_all4"] = band(row["min_delta_all4"])
    row["smiles"] = smiles[m]
    rows.append(row)

fields = (["chembl_id", "pIC50_MMP14", "mmp14_n", "in_shortlist"]
          + ["pIC50_" + g for g in PRIMARY + SECONDARY]
          + ["n_" + g for g in PRIMARY + SECONDARY]
          + ["d_" + g for g in PRIMARY + SECONDARY]
          + ["n_anti_primary", "min_delta_primary", "min_delta_all4",
             "selectivity_primary", "selectivity_all4", "smiles"])
with open(os.path.join(OUTDIR, "family_audit_matrix.csv"), "w", newline="",
          encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

## ---------- statistics ----------
def q(v, p):
    v = sorted(v)
    if not v:
        return float("nan")
    k = (len(v) - 1) * p
    f, c = math.floor(k), math.ceil(k)
    return v[f] if f == c else v[f] * (c - k) + v[c] * (k - f)


def dist(vals, tag):
    out = ["%-30s n=%-4d median %+.2f  IQR %+.2f .. %+.2f  range %+.2f .. %+.2f"
           % (tag, len(vals), statistics.median(vals), q(vals, .25), q(vals, .75),
              min(vals), max(vals))]
    bins = [("delta >= 1.0  (MMP14 >10x)", lambda d: d >= 1.0),
            ("0.5 <= delta < 1.0 (3-10x)", lambda d: 0.5 <= d < 1.0),
            ("-0.3 <= delta < 0.5 (~equal)", lambda d: -0.3 <= d < 0.5),
            ("-1.0 <= delta < -0.3", lambda d: -1.0 <= d < -0.3),
            ("delta < -1.0 (anti >10x)", lambda d: d < -1.0)]
    for lab, fn in bins:
        k = sum(1 for d in vals if fn(d))
        out.append("    %-32s %4d  (%5.1f%%)" % (lab, k, 100.0 * k / len(vals)))
    return out


dprim = [r["min_delta_primary"] for r in rows if r["min_delta_primary"] != ""]
dall = [r["min_delta_all4"] for r in rows if r["min_delta_all4"] != ""]
n_any = len(dall)
n_none = len(rows) - n_any

lines = ["F9c -- family-wide selectivity audit (whole curated MMP14 set)",
         "=" * 74, "",
         "Question: among every ChEMBL molecule with a measured MMP14 IC50,",
         "how many carry measured anti-target IC50s, and how many clear a",
         "10-fold MMP14 window? No potency-based pre-selection is applied here.",
         "",
         "anti-targets by ChEMBL id (resolved earlier via UniProt accession):"]
for g in PRIMARY + SECONDARY:
    lines.append("  %-6s %-12s %s" % (g, TID[g],
                                      "primary (manuscript)" if g in PRIMARY
                                      else "secondary (added in this audit)"))
lines += ["",
          "curated MMP14 molecules            %d" % len(rows),
          "  with >=1 primary anti-target IC50 %d  (%.1f%%)"
          % (len(dprim), 100.0 * len(dprim) / len(rows)),
          "  with >=1 anti-target IC50 (incl. MMP1) %d  (%.1f%%)"
          % (n_any, 100.0 * n_any / len(rows)),
          "  no anti-target measurement at all %d" % n_none,
          "",
          "delta = pIC50(MMP14) - pIC50(anti-target); positive = MMP14-preferring.",
          "10x window = delta 1.0; 3x window = delta 0.5.", ""]
lines += dist(dprim, "min delta over MMP2/9/13")
lines.append("")
lines += dist(dall, "min delta over MMP2/9/13/1")

sel = [r for r in rows if r["min_delta_primary"] != ""
       and r["min_delta_primary"] >= 1.0]
near = [r for r in rows if r["min_delta_primary"] != ""
        and 0.5 <= r["min_delta_primary"] < 1.0]
lines += ["",
          "molecules clearing a >10x window over EVERY measured primary anti-target: %d"
          % len(sel),
          "molecules with a 3-10x window: %d" % len(near)]
for r in sorted(sel + near, key=lambda x: -x["min_delta_primary"]):
    lines.append("  %-14s pIC50 %.2f | d(2/9/13) %s / %s / %s | min %+.2f | shortlist %s"
                 % (r["chembl_id"], r["pIC50_MMP14"],
                    r["d_MMP2"] or "-", r["d_MMP9"] or "-", r["d_MMP13"] or "-",
                    r["min_delta_primary"], r["in_shortlist"] or "no"))

## shortlist vs rest, the comparison the reviewer will actually make
sl_d = [r["min_delta_primary"] for r in rows
        if r["in_shortlist"] and r["min_delta_primary"] != ""]
re_d = [r["min_delta_primary"] for r in rows
        if not r["in_shortlist"] and r["min_delta_primary"] != ""]
lines += ["",
          "shortlist vs the rest (does the potency-ranked list bias the answer?):",
          "  shortlist      n=%-3d median min-delta %+.2f"
          % (len(sl_d), statistics.median(sl_d)),
          "  everything else n=%-3d median min-delta %+.2f"
          % (len(re_d), statistics.median(re_d))]
try:
    from scipy.stats import mannwhitneyu
    u = mannwhitneyu(sl_d, re_d, alternative="two-sided")
    lines.append("  Mann-Whitney U p = %.4f" % u.pvalue)
except Exception as e:                              # noqa: BLE001
    lines.append("  (scipy unavailable: %s)" % e)

## coverage per target, because "no data" is not "selective"
lines += ["", "coverage per anti-target (measured / 721):"]
for g in PRIMARY + SECONDARY:
    k = sum(1 for r in rows if r["pIC50_" + g] != "")
    lines.append("  %-6s %3d  (%.1f%%)" % (g, k, 100.0 * k / len(rows)))

lines += ["",
          "CAVEATS THAT MUST TRAVEL WITH THESE NUMBERS:",
          "  1. A blank cell means NOT MEASURED, never 'selective'. %d of %d"
          % (n_none, len(rows)),
          "     molecules have no anti-target data and are excluded from every",
          "     delta statistic above.",
          "  2. Selection into ChEMBL is not random: medicinal-chemistry papers",
          "     usually assay a compound against an MMP panel only when it is",
          "     already an MMP-series compound, so this set is enriched for",
          "     pan-MMP chemotypes. That bias works AGAINST finding selective",
          "     compounds and cannot be removed by any analysis of the same data.",
          "  3. IC50s come from different labs, substrates and pro-enzyme",
          "     activation states; cross-paper deltas below 0.5 log are noise.",
          "  4. ChEMBL is a snapshot. Version and access date belong in Methods."]

txt = "\n".join(lines)
print("\n" + txt)
open(os.path.join(OUTDIR, "family_audit_report.txt"), "w",
     encoding="utf-8").write(txt + "\n")
print("\nwritten:", OUTDIR)
