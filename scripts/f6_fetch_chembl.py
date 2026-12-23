"""F6 step 1: download the ChEMBL bioactivity records for the nominated target.

Only the raw material is fetched here; curation (units, assay confidence,
duplicate collapse, salt stripping) is a separate, auditable step.

Usage: python scripts/f6_fetch_chembl.py [target_chembl_id]
Output: results/f6/chembl_<id>_activities.csv
"""
import csv
import json
import os
import sys
import time
import urllib.request

TID = sys.argv[1] if len(sys.argv) > 1 else "CHEMBL3869"
OUT = os.path.join("results", "f6", "chembl_%s_activities.csv" % TID)
UA = {"User-Agent": "Mozilla/5.0 (target-discovery-research)"}
FIELDS = ["molecule_chembl_id", "canonical_smiles", "standard_type",
          "standard_relation", "standard_value", "standard_units", "pchembl_value",
          "assay_chembl_id", "assay_type", "confidence_score", "document_chembl_id"]

rows, offset, total = [], 0, None
while True:
    url = ("https://www.ebi.ac.uk/chembl/api/data/activity.json?"
           "target_chembl_id=%s&standard_type=IC50&limit=200&offset=%d" % (TID, offset))
    d = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA),
                                        timeout=90) as r:
                d = json.loads(r.read().decode("utf-8"))
            break
        except Exception as e:
            print("retry %d: %s" % (attempt + 1, e), flush=True)
            time.sleep(3)
    if d is None:
        print("giving up at offset", offset)
        break
    total = (d.get("page_meta") or {}).get("total_count", 0)
    acts = d.get("activities") or []
    for a in acts:
        rows.append({k: a.get(k, "") for k in FIELDS})
    offset += len(acts)
    print("fetched %d / %s" % (offset, total), flush=True)
    if not acts or offset >= int(total):
        break
    time.sleep(1)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=FIELDS)
    w.writeheader()
    w.writerows(rows)
print("written:", OUT, len(rows), "records")
