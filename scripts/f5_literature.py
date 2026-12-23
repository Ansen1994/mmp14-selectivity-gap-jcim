"""F5 step 3: how crowded is each candidate already?

A target can be perfectly druggable and still be a bad thesis subject because the
exact experiment has been published. PubMed hit counts make that quantitative
instead of a matter of impression.

Three questions per gene:
  breast        - how much work links it to breast cancer at all
  bone_mets     - how much work links it to breast-cancer bone metastasis
  cortical/STE  - how much work links it to cortical breakthrough / soft tissue
                  extension, i.e. exactly our phenotype

Symbols alone undercount heavily (most papers write "cathepsin B", not "CTSB"),
so each gene is searched with its symbol OR its common protein name.

Europe PMC was tried first and is unreachable from this machine; PubMed
E-utilities answers in ~4 s, hence the switch.

Usage: python scripts/f5_literature.py
Output: results/f5/literature_crowding.csv (written incrementally)
"""
import csv
import json
import os
import time
import urllib.parse
import urllib.request

OUT = os.path.join("results", "f5", "literature_crowding.csv")
UA = {"User-Agent": "Mozilla/5.0 (target-discovery-research)"}
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"

ALIAS = {
    "CTSB": 'cathepsin B', "CTSS": 'cathepsin S', "MMP9": 'MMP-9 OR gelatinase B',
    "PLAUR": 'uPAR OR urokinase receptor', "TNC": 'tenascin',
    "ADAM12": 'ADAM12', "COL1A1": 'collagen I', "FN1": 'fibronectin',
    "ANXA1": 'annexin A1', "SERPINA1": 'alpha-1 antitrypsin',
    "DPYD": 'dihydropyrimidine dehydrogenase', "KRT17": 'keratin 17',
    "KRT14": 'keratin 14', "SPP1": 'osteopontin', "IBSP": 'bone sialoprotein',
    "LOXL2": 'LOXL2', "TGFBI": 'TGFBI OR BIGH3', "POSTN": 'periostin',
    "VCAN": 'versican', "CD44": 'CD44', "SLC2A1": 'GLUT1', "HIF1A": 'HIF-1alpha',
    "LDHA": 'LDHA', "ITGA5": 'integrin alpha 5', "LRP1": 'LRP1 OR LRP-1',
    "COL1A2": 'collagen I', "PLAU": 'uPA OR urokinase',
}
GENES = ["CTSB", "CTSS", "MMP9", "PLAUR", "TNC", "ADAM12", "FN1", "ANXA1",
         "SPP1", "POSTN", "LOXL2", "SERPINA1", "DPYD", "KRT17", "SLC2A1"]

SUFFIX = {
    "breast": 'AND "breast cancer"',
    "bone_mets": 'AND "breast cancer" AND (bone metastasis OR bone metastases '
                 'OR skeletal metastasis)',
    "cortical": 'AND ("cortical bone" OR "cortical breakthrough" OR '
                '"soft tissue extension")',
}


def esearch(term):
    url = "%s?db=pubmed&retmode=json&term=%s" % (BASE, urllib.parse.quote(term))
    for i in range(2):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=15) as r:
                d = json.loads(r.read().decode("utf-8"))
            return int(d["esearchresult"]["count"])
        except Exception:
            if i == 1:
                return ""
            time.sleep(1)


rows = []
for g in GENES:
    name = "( %s OR \"%s\" )" % (g, ALIAS.get(g, g)) if ALIAS.get(g) else g
    row = {"gene": g}
    for k, suf in SUFFIX.items():
        row[k] = esearch("%s %s" % (name, suf))
        time.sleep(0.4)
    rows.append(row)
    print("%-9s breast=%-6s bone_mets=%-5s cortical=%s"
          % (g, row["breast"], row["bone_mets"], row["cortical"]), flush=True)

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

print("\nwritten:", OUT)
