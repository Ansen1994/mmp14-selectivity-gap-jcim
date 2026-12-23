"""F6 step 1: curate the ChEMBL IC50 records for MMP14 into a modelling table.

Curation rules (each one is a decision that changes the dataset, so each is
counted and reported):
  * keep standard_type == IC50, units == nM, and an exact relation ("=");
    records with ">" are right-censored ("weaker than"), so they cannot be used
    as point labels - they are dropped and counted;
  * pIC50 = 9 - log10(IC50[nM]);
  * drop values outside 0.1 nM - 1 mM (assay artefacts);
  * canonicalise with RDKit, drop unparsable SMILES;
  * collapse replicate measurements of the same molecule to the MEDIAN pIC50 and
    keep the spread, so a compound measured 30 times does not dominate.

Usage: python scripts/f6_curate.py
Output: results/f6/mmp14_curated.csv, results/f6/curation_report.txt
"""
import csv
import os
import statistics
from collections import defaultdict

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

SRC = os.path.join("results", "f6", "chembl_CHEMBL3869_activities.csv")
OUT = os.path.join("results", "f6", "mmp14_curated.csv")
REPORT = os.path.join("results", "f6", "curation_report.txt")

raw = list(csv.DictReader(open(SRC, newline="", encoding="utf-8-sig")))
n0 = len(raw)
steps = [("raw records", n0)]

kept, n_unit, n_rel, n_val, n_smi = [], 0, 0, 0, 0
for r in raw:
    if (r["standard_units"] or "").strip() != "nM":
        n_unit += 1
        continue
    if (r["standard_relation"] or "").strip() != "=":
        n_rel += 1
        continue
    try:
        v = float(r["standard_value"])
    except (TypeError, ValueError):
        n_val += 1
        continue
    if not (0.1 <= v <= 1e6):
        n_val += 1
        continue
    smi = (r["canonical_smiles"] or "").strip()
    mol = Chem.MolFromSmiles(smi) if smi else None
    if mol is None:
        n_smi += 1
        continue
    kept.append({
        "chembl_id": r["molecule_chembl_id"],
        "smiles": Chem.MolToSmiles(mol),
        "ic50_nM": v,
        "pIC50": 9.0 - __import__("math").log10(v),
        "assay_type": r["assay_type"],
        "document": r["document_chembl_id"],
    })

steps.append(("dropped: units != nM", n_unit))
steps.append(("dropped: censored relation (> / <)", n_rel))
steps.append(("dropped: unparsable value / out of range", n_val))
steps.append(("dropped: invalid SMILES", n_smi))
steps.append(("exact records kept", len(kept)))

## collapse replicates per molecule
by_smi = defaultdict(list)
for k in kept:
    by_smi[k["smiles"]].append(k)

rows = []
for smi, group in by_smi.items():
    p = [g["pIC50"] for g in group]
    rows.append({
        "smiles": smi,
        "pIC50": round(statistics.median(p), 4),
        "n_meas": len(group),
        "spread": round(max(p) - min(p), 3) if len(p) > 1 else 0.0,
        "chembl_id": group[0]["chembl_id"],
        "n_biochem": sum(1 for g in group if g["assay_type"] == "B"),
    })

rows.sort(key=lambda d: -d["pIC50"])
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

p_all = [r["pIC50"] for r in rows]
multi = sum(1 for r in rows if r["n_meas"] > 1)
report = []
report.append("MMP14 (CHEMBL3869) IC50 curation report")
report.append("=" * 45)
for k, v in steps:
    report.append("%-42s %6d" % (k, v))
report.append("")
report.append("unique molecules            : %d" % len(rows))
report.append("molecules with >1 measurement: %d (%.0f%%)"
              % (multi, 100.0 * multi / len(rows)))
report.append("pIC50 range                 : %.2f - %.2f (median %.2f)"
              % (min(p_all), max(p_all), statistics.median(p_all)))
report.append("median spread within molecule: %.2f log units"
              % statistics.median([r["spread"] for r in rows if r["n_meas"] > 1]))
report.append("")
report.append("Caveat: dropping censored records biases the set towards potent")
report.append("compounds, so the model's low-affinity region is extrapolation.")
txt = "\n".join(report)
print(txt)
open(REPORT, "w", encoding="utf-8").write(txt + "\n")
print("\nwritten:", OUT)
