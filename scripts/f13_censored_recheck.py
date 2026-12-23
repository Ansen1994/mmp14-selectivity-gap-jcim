"""F13: re-check the selectivity audit WITHOUT discarding censored records.

Why this exists
---------------
f6_curate.py / f6_selectivity.py / f9c_family_audit.py all keep only
standard_relation == "=" (IC50 measured exactly). ChEMBL records with ">"
(IC50 greater than threshold: compound weaker than X) or "<" (stronger than
X) were dropped before any table was built. As a result the selectivity
matrix cannot tell "never measured against this anti-target" from "measured
only as a censored bound", and the published "0 of 42" and "4 of 567" are
statements about non-censored records only.

What this script does
---------------------
1. Pulls every IC50 record (any relation) for the 721 curated MMP14 molecules
   against MMP2 / MMP9 / MMP13 / MMP1, same ChEMBL target ids and same nM
   unit filter as the published analysis.
2. Reports censored-record coverage: how many cells have "=" only, censored
   only (">", "<", both), or "=" plus a censored record.
3. Re-runs the 42-compound shortlist and the 721-compound family audit under
   two readings of a censored record (value X, relation r):
     * "optimistic-for-selectivity" (most claim-friendly): treat the record
       as IC50 = X, i.e. pIC50 = 9 - log10(X).  A ">" record then contributes
       the weakest anti-target value that is still consistent with the bound
       ... actually it contributes the *strongest* value allowed by the bound
       (upper bound on anti-target pIC50), which is the conservative end for
       claiming selectivity; for "<" it uses the threshold, the weakest
       anti-target value compatible with the bound (most claim-friendly).
       Call this the "threshold" reading.
     * "strict": a compound is said to clear the 10x window only if every
       anti-target it has any record against satisfies delta >= 1.0 using
       "=" medians and, for ">" records, the conservative upper bound
       9 - log10(max X); any "<" record blocks the claim (the anti-target
       could be arbitrarily potent below the threshold).
   No number here relies on an unbounded extrapolation: both readings are
   stated in the report and both are reported for the two headline sets.

Usage: python scripts/f13_censored_recheck.py
Output: results/f6/censored_activities_cache.json   raw cache (per gene|batch)
        results/f6/selectivity_censored_matrix.csv   42 shortlist, both readings
        results/f9/family_audit_censored.csv         721 family, both readings
        results/f6/selectivity_censored_report.txt   numbers quoted in the paper
"""
import csv
import json
import math
import os
import statistics
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict

F6 = os.path.join("results", "f6")
F9 = os.path.join("results", "f9")
API = "https://www.ebi.ac.uk/chembl/api/data"
CACHE = os.path.join(F6, "censored_activities_cache.json")
BATCH = 80
TID = {"MMP2": "CHEMBL333", "MMP9": "CHEMBL321",
       "MMP13": "CHEMBL280", "MMP1": "CHEMBL332"}
PRIMARY = ["MMP2", "MMP9", "MMP13"]


def get_json(path, tries=6, timeout=120):
    url = API + path
    last = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as fh:
                return json.loads(fh.read().decode("utf-8"))
        except Exception as e:                    # noqa: BLE001
            last = e
            time.sleep(3 + 3 * k)
    raise RuntimeError("failed after %d tries: %s (%s)" % (tries, url, last))


def norm_relation(r):
    r = (r or "").strip()
    if r == ">=":
        return ">"
    if r == "<=":
        return "<"
    return r


# ---------- inputs ----------
cur = list(csv.DictReader(open(os.path.join(F6, "mmp14_curated.csv"),
                               newline="", encoding="utf-8-sig")))
mids = [r["chembl_id"] for r in cur]
p14 = {r["chembl_id"]: float(r["pIC50"]) for r in cur}
assert len(set(mids)) == len(mids), "duplicate molecule ids"

sl = list(csv.DictReader(open(os.path.join(F6, "f7_docking_shortlist.csv"),
                              newline="", encoding="utf-8-sig")))
sl_ids = [r["chembl_id"] for r in sl]
assert len(sl_ids) == 42, len(sl_ids)
assert set(sl_ids) <= set(mids)
old_sel = {r["chembl_id"]: r for r in
           csv.DictReader(open(os.path.join(F6, "selectivity_matrix.csv"),
                               newline="", encoding="utf-8-sig"))}

# ---------- fetch: every IC50 record, any relation, nM ----------
store = {}
if os.path.exists(CACHE):
    store = json.loads(open(CACHE, encoding="utf-8").read())
    print("cache batches:", len(store))

nbatches = (len(mids) + BATCH - 1) // BATCH
for gene in PRIMARY + ["MMP1"]:
    tid = TID[gene]
    for bi, i in enumerate(range(0, len(mids), BATCH)):
        key = "%s|%d" % (gene, bi)
        if key in store:
            continue
        chunk = mids[i:i + BATCH]
        offset, got, keep, other_units, other_types = 0, 0, [], 0, 0
        while True:
            q = urllib.parse.urlencode({
                "target_chembl_id": tid, "standard_type": "IC50",
                "molecule_chembl_id__in": ",".join(chunk),
                "limit": 1000, "offset": offset})
            js = get_json("/activity.json?" + q)
            recs = js.get("activities") or []
            for a in recs:
                if (a.get("standard_units") or "").strip() != "nM":
                    other_units += 1
                    continue
                rel = norm_relation(a.get("standard_relation"))
                try:
                    v = float(a["standard_value"])
                except (TypeError, ValueError):
                    continue
                if v <= 0 or rel not in ("=", ">", "<"):
                    other_types += 1
                    continue
                keep.append([a["molecule_chembl_id"], rel, v])
            got += len(recs)
            if not js.get("page_meta", {}).get("next") or not recs:
                break
            offset += 1000
        store[key] = {"records": keep, "raw": got,
                      "other_units": other_units, "other_rel": other_types}
        open(CACHE, "w", encoding="utf-8").write(json.dumps(store))
        print("  %-6s %-11s batch %2d/%2d raw=%d kept=%d non_nM=%d bad_rel=%d"
              % (gene, tid, bi + 1, nbatches, got, len(keep),
                 other_units, other_types))
        time.sleep(0.3)

# ---------- collapse into cells ----------
cell = defaultdict(lambda: {"eq": [], "gt": [], "lt": []})
for key in sorted(store):
    gene = key.split("|")[0]
    for m, rel, v in store[key]["records"]:
        cell[(gene, m)][{"=": "eq", ">": "gt", "<": "lt"}[rel]].append(v)

rel_tally = Counter()
for (g, m), c in cell.items():
    for k in ("eq", "gt", "lt"):
        if c[k]:
            rel_tally[(g, k)] += len(c[k])


def cell_value(c, reading):
    """Return pIC50 for a cell under a reading, or None if no record."""
    eq, gt, lt = c["eq"], c["gt"], c["lt"]
    if not (eq or gt or lt):
        return None
    if reading == "eq_only":
        return statistics.median([9.0 - math.log10(v) for v in eq]) if eq else None
    if reading == "threshold":
        ## every record at its threshold (">X" -> X as if equal). For "=" the
        ## record has an exact value already. For a mixed cell use the median
        ## of all threshold/eq pIC50 values.
        pv = [9.0 - math.log10(v) for v in eq + gt + lt]
        return statistics.median(pv)
    if reading == "strict_bound":
        ## upper bound on anti-target potency that is consistent with the data:
        ##   "="  -> median pIC50 of exact records
        ##   ">"  -> pIC50 < 9-log10(max X); use the largest allowed pIC50
        ##   "<"  -> pIC50 > 9-log10(min X); no finite upper bound -> block
        ## If "=" exists it is the measured value and governs the cell.
        vals = []
        if eq:
            vals.append(statistics.median([9.0 - math.log10(v) for v in eq]))
        if gt:
            vals.append(9.0 - math.log10(max(gt)))
        if lt:
            return None          # cannot certify
        return max(vals) if vals else None
    raise ValueError(reading)


def band(d):
    if d is None or d == "":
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


def evaluate(m, reading, genes):
    """min delta over the genes with any record.
    Returns (min_delta, n_cells, blocked): blocked is True when reading ==
    'strict_bound' and any gene carries a '<' record, i.e. the anti-target
    could be arbitrarily potent below the threshold and the window cannot be
    certified however the other cells read.
    """
    deltas, blocked = [], False
    for g in genes:
        c = cell[(g, m)]
        if not (c["eq"] or c["gt"] or c["lt"]):
            continue
        if reading == "strict_bound" and c["lt"]:
            blocked = True
            continue
        v = cell_value(c, reading)
        if v is None:
            continue
        deltas.append(p14[m] - v)
    if not deltas:
        return None, 0, blocked
    return min(deltas), len(deltas), blocked


def censor_desc(m, genes):
    parts = []
    for g in genes:
        c = cell[(g, m)]
        bits = []
        if c["eq"]:
            bits.append("=x%d(med %g)" % (len(c["eq"]), statistics.median(c["eq"])))
        if c["gt"]:
            bits.append(">x%d(max %g)" % (len(c["gt"]), max(c["gt"])))
        if c["lt"]:
            bits.append("<x%d(min %g)" % (len(c["lt"]), min(c["lt"])))
        if bits:
            parts.append("%s[%s]" % (g, " ".join(bits)))
    return " ".join(parts)


# ---------- 42 shortlist ----------
out = []
for m in sl_ids:
    row_old = old_sel[m]
    old_d = row_old["min_delta"]
    d_thr, n_thr, _ = evaluate(m, "threshold", PRIMARY)
    d_str, n_str, blk = evaluate(m, "strict_bound", PRIMARY)
    d_all_thr, n_all, _ = evaluate(m, "threshold", PRIMARY + ["MMP1"])
    cencells = []
    for g in PRIMARY + ["MMP1"]:
        c = cell[(g, m)]
        if c["gt"] or c["lt"]:
            cencells.append(g)
    out.append(dict(
        role=row_old["role"], chembl_id=m, pIC50_MMP14=round(p14[m], 3),
        old_selectivity=row_old["selectivity"],
        old_min_delta=old_d,
        old_n_measured_anti=row_old["n_measured_anti"],
        censored_cells=";".join(cencells),
        n_censored_cells=len(cencells),
        new_min_delta_threshold=(round(d_thr, 2) if d_thr is not None else ""),
        new_n_measured_anti=n_thr,
        new_selectivity_threshold=band(d_thr if n_thr else None),
        new_min_delta_strict=(round(d_str, 2) if d_str is not None else ""),
        new_selectivity_strict=("not clearable (< censored)" if blk else band(d_str if n_str else None)),
        strict_lt_block=("yes" if blk else ""),
        new_min_delta_all4_threshold=(round(d_all_thr, 2) if d_all_thr is not None else ""),
        detail=censor_desc(m, PRIMARY + ["MMP1"]),
    ))

flds = list(out[0].keys())
with open(os.path.join(F6, "selectivity_censored_matrix.csv"), "w", newline="",
          encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=flds)
    w.writeheader()
    w.writerows(out)

# ---------- 721 family ----------
fam = []
for m in mids:
    d_old, n_old, _ = evaluate(m, "eq_only", PRIMARY)
    d_thr, n_thr, _ = evaluate(m, "threshold", PRIMARY)
    d_str, n_str, blk = evaluate(m, "strict_bound", PRIMARY)
    cencell = []
    for g in PRIMARY + ["MMP1"]:
        c = cell[(g, m)]
        if c["gt"] or c["lt"]:
            cencell.append(g)
    fam.append(dict(
        chembl_id=m, pIC50_MMP14=round(p14[m], 3),
        in_shortlist=("yes" if m in sl_ids else ""),
        old_min_delta=(round(d_old, 3) if d_old is not None else ""),
        old_band=band(d_old if n_old else None),
        new_min_delta_threshold=(round(d_thr, 3) if d_thr is not None else ""),
        new_band_threshold=band(d_thr if n_thr else None),
        new_min_delta_strict=(round(d_str, 3) if d_str is not None else ""),
        new_band_strict=("not clearable (< censored)" if blk else band(d_str if n_str else None)),
        n_primary_old=n_old, n_primary_threshold=n_thr,
        censored_cells=";".join(cencell),
    ))

with open(os.path.join(F9, "family_audit_censored.csv"), "w", newline="",
          encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=list(fam[0].keys()))
    w.writeheader()
    w.writerows(fam)

# ---------- numbers ----------
short_rows = out
fam_old_clear = [r for r in fam if r["old_band"] == "MMP14 >10x"]
fam_thr_clear = [r for r in fam if r["new_band_threshold"] == "MMP14 >10x"]
fam_str_clear = [r for r in fam if r["new_band_strict"] == "MMP14 >10x"]

n_cell_eq = n_cell_gt = n_cell_lt = n_cell_mix = 0
for (g, m), c in cell.items():
    if g not in PRIMARY:
        continue
    if not (c["eq"] or c["gt"] or c["lt"]):
        continue
    has_eq = bool(c["eq"])
    has_c = bool(c["gt"] or c["lt"])
    if has_eq and has_c:
        n_cell_mix += 1
    elif has_eq:
        n_cell_eq += 1
    else:
        if c["gt"]:
            n_cell_gt += 1
        if c["lt"]:
            n_cell_lt += 1

n_sl_cens = sum(1 for r in short_rows if r["n_censored_cells"] > 0)
n_fam_cens = sum(1 for r in fam if r["censored_cells"])
lines = [
    "F13 -- censored-record re-check of the MMP14 selectivity audit",
    "=" * 72,
    "",
    "Six-cell audit (molecule x primary anti-target MMP2/MMP9/MMP13), 721",
    "curated MMP14 molecules, ChEMBL activity IC50 in nM, any standard_relation:",
    "  cells with '=' only             %d" % n_cell_eq,
    "  cells with censored only  (> )  %d" % n_cell_gt,
    "  cells with censored only  (< )  %d" % n_cell_lt,
    "  cells with '=' and a censored   %d" % n_cell_mix,
    "",
    "Record counts per target (all relations, nM):",
]
for g in PRIMARY + ["MMP1"]:
    lines.append("  %-6s  =:%4d  >:%4d  <:%4d" %
                 (g, rel_tally[(g, "eq")], rel_tally[(g, "gt")], rel_tally[(g, "lt")]))
n_any_old = sum(1 for r in fam if r["n_primary_old"] > 0)
n_any_new = sum(1 for r in fam if r["new_min_delta_threshold"] != "")
cens_only = sum(1 for r in fam if r["n_primary_old"] == 0 and r["new_min_delta_threshold"] != "")
lines += [
    "",
    "COVERAGE (molecule with >=1 primary anti-target record)",
    "  exact IC50 only:        %d of 721 (%.1f%%) ; none: %d"
    % (n_any_old, 100.0 * n_any_old / len(fam), len(fam) - n_any_old),
    "  censored retained:      %d of 721 (%.1f%%) ; none: %d ; censored-only: %d"
    % (n_any_new, 100.0 * n_any_new / len(fam), len(fam) - n_any_new, cens_only),
    "  the manuscript's '142 of 721 with no anti-target record (incl. MMP1)'",
    "  becomes %d with censored records retained."
    % sum(1 for m in mids if not any(
        cell[(g, m)]["eq"] or cell[(g, m)]["gt"] or cell[(g, m)]["lt"]
        for g in PRIMARY + ["MMP1"])),
    "",
    "Molecules carrying at least one censored primary record: %d of 721" % n_fam_cens,
    "Shortlist molecules with at least one censored record:   %d of 42" % n_sl_cens,
    "",
    "READINGS",
    "  threshold  : every >X or <X record counted at its threshold X",
    "               (pIC50 = 9 - log10(X)); '=' at its median. For '>' this is",
    "               the most potent anti-target value allowed by the bound",
    "               (conservative for a selectivity claim); for '<' it is the",
    "               weakest value allowed (claim-friendly).",
    "  strict     : '=' median; '>' contributes its upper bound on anti-target",
    "               potency 9 - log10(max X); any '<' record blocks a clear.",
    "               Claim-defensible: a compound only clears if the bound",
    "               alone puts every anti-target >= 10x below MMP14.",
    "",
    "SHORTLIST (n=42)",
    "  old (non-censored only):  MMP14 >10x = %d ; 3-10x = %d ; non-selective = %d ; "
    "anti 3-10x = %d ; anti >10x = %d ; no data = %d"
    % tuple(sum(1 for r in short_rows if r["old_selectivity"] == k) for k in
            ["MMP14 >10x", "MMP14 3-10x", "non-selective (<3x)",
             "anti-target 3-10x", "anti-target >10x", "no anti-target data"]),
    "  threshold reading:        MMP14 >10x = %d ; 3-10x = %d ; non-selective = %d ; "
    "anti 3-10x = %d ; anti >10x = %d ; no data = %d"
    % tuple(sum(1 for r in short_rows if r["new_selectivity_threshold"] == k) for k in
            ["MMP14 >10x", "MMP14 3-10x", "non-selective (<3x)",
             "anti-target 3-10x", "anti-target >10x", "no anti-target data"]),
    "  strict reading:           MMP14 >10x = %d ; 3-10x = %d ; non-selective = %d ; "
    "anti 3-10x = %d ; anti >10x = %d ; no data = %d ; < censored = %d"
    % tuple(sum(1 for r in short_rows if r["new_selectivity_strict"] == k) for k in
            ["MMP14 >10x", "MMP14 3-10x", "non-selective (<3x)",
             "anti-target 3-10x", "anti-target >10x", "no anti-target data",
             "not clearable (< censored)"]),
    "",
    "Shortlist molecules that change band when censored records are counted:",
]
for r in short_rows:
    if (r["old_selectivity"] != r["new_selectivity_threshold"] or
            r["old_selectivity"] != r["new_selectivity_strict"]):
        lines.append("  %-13s %-24s old=%-20s thr=%-20s strict=%-20s | %s"
                     % (r["chembl_id"], r["role"], r["old_selectivity"],
                        r["new_selectivity_threshold"], r["new_selectivity_strict"],
                        r["detail"]))
lines += ["",
          "Shortlist any-clear check: threshold MMP14>10x = %d ; strict = %d"
          % (sum(1 for r in short_rows if r["new_selectivity_threshold"] == "MMP14 >10x"),
             sum(1 for r in short_rows if r["new_selectivity_strict"] == "MMP14 >10x")),
          "",
          "FAMILY (n=721, primary anti-targets)",
          "  old (non-censored only): MMP14 >10x = %d" % len(fam_old_clear),
          "  threshold reading:       MMP14 >10x = %d" % len(fam_thr_clear),
          "  strict reading:          MMP14 >10x = %d" % len(fam_str_clear),
          ]
for tag, lst in [("old", fam_old_clear), ("threshold", fam_thr_clear),
                 ("strict", fam_str_clear)]:
    lines.append("  %s clearers:" % tag)
    for r in lst:
        lines.append("    %-14s pIC50 %.2f | old min %s | thr min %s | strict min %s | cens: %s"
                     % (r["chembl_id"], r["pIC50_MMP14"], r["old_min_delta"],
                        r["new_min_delta_threshold"], r["new_min_delta_strict"],
                        r["censored_cells"] or "-"))
# who newly enters / leaves
ent = set(r["chembl_id"] for r in fam_thr_clear) - set(r["chembl_id"] for r in fam_old_clear)
lef = set(r["chembl_id"] for r in fam_old_clear) - set(r["chembl_id"] for r in fam_thr_clear)
lines += ["",
          "family threshold reading: newly in = %d %s ; leaving = %d %s"
          % (len(ent), sorted(ent), len(lef), sorted(lef))]

txt = "\n".join(lines)
print("\n" + txt)
open(os.path.join(F6, "selectivity_censored_report.txt"), "w",
     encoding="utf-8").write(txt + "\n")
print("\nwritten:", os.path.join(F6, "selectivity_censored_report.txt"))
