"""Build the 13-sample malignant-cell table for GSE266330 (F2 deliverable).

Provenance:
  * per-sample QC / epithelial / reference numbers are parsed from the CopyKAT
    run logs (results/cnv/logs/*.log), which are the only record of what was
    actually passed to the caller;
  * aneuploid counts come from results/cnv/<tag>_prediction.csv.

Three honesty points baked into this table:
  1. When a sample had more epithelial cells than EPI_CAP, only a random
     subsample entered CopyKAT. The count is then a subsample count and the
     back-scaled estimate is flagged with an asterisk.
  2. The reference (immune/stromal) clusters are checked too: if most of them
     are called aneuploid, the call is suspicious and gets flagged.
  3. A sample with NO discrete epithelial cluster is reported as not evaluable
     instead of forcing a number out of immune/stromal cells. BC_07_1 is such a
     case: every one of its 19 clusters is immune or stromal (max epithelial
     module score 0.28), so its 34 aneuploid calls sit in stromal cells and are
     false positives.

Usage: python scripts/cnv_table.py
"""
import csv
import glob
import os
import re

LOG_DIR = os.path.join("results", "cnv", "logs")
CNV_DIR = os.path.join("results", "cnv")
OUT = os.path.join("results", "f3f4", "malignant_summary.csv")

STE = {
    "BC_01_1": "No", "BC_02_1": "Yes", "BC_03_1": "No", "BC_04_1": "No",
    "BC_05_1": "No", "BC_06_1": "Yes", "BC_07_1": "Yes", "BC_08_1": "No",
    "BC_08_2": "No", "BC_09_1": "No", "BC_10_1": "Yes", "BC_11_1": "Yes",
    "BC_12_1": "NA",
}
SUBTYPE = {
    "BC_01_1": "ER+/HER2-", "BC_02_1": "NA", "BC_03_1": "ER+/PR+/HER2+",
    "BC_04_1": "NA", "BC_05_1": "ER+/PR+/HER2+", "BC_06_1": "ER+/PR+/HER2-",
    "BC_07_1": "ER+/PR+/HER2-", "BC_08_1": "ER+/PR-/HER2-",
    "BC_08_2": "ER+/PR-/HER2-", "BC_09_1": "ER+/PR+/HER2-",
    "BC_10_1": "ER-/PR-/HER2+", "BC_11_1": "ER+/PR-/HER2-", "BC_12_1": "NA",
}

RE_TAG = re.compile(r"^=+ (BC_\d+_\d) =+")
RE_QC = re.compile(r"cells after QC:\s*(\d+)")
RE_NEW = re.compile(
    r"epithelial:\s*(\d+) available,\s*(\d+) used \| reference:\s*(\d+) \| total passed:\s*(\d+)")
RE_OLD_PASS = re.compile(r"cells passed to CopyKAT:\s*(\d+)")
RE_FALLBACK = re.compile(r"no discrete epithelial cluster")

## ---------- parse run logs ----------
stats = {}
for path in glob.glob(os.path.join(LOG_DIR, "*.log")):
    cur = None
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            m = RE_TAG.match(line.strip())
            if m:
                cur = m.group(1)
                stats.setdefault(cur, {"qc": None, "epi_avail": None,
                                       "epi_used": None, "ref": None,
                                       "passed": None, "fallback": False,
                                       "log": os.path.basename(path)})
                continue
            if cur is None:
                continue
            s = stats[cur]
            if RE_FALLBACK.search(line):
                s["fallback"] = True
                continue
            m = RE_QC.search(line)
            if m:
                s["qc"] = int(m.group(1))
                continue
            m = RE_NEW.search(line)
            if m:
                s["epi_avail"], s["epi_used"], s["ref"], s["passed"] = (
                    int(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4)))
                continue
            m = RE_OLD_PASS.search(line)
            if m and s["passed"] is None:
                s["passed"] = int(m.group(1))


## ---------- parse prediction CSVs ----------
def read_pred(tag):
    """Return dict: scored, aneuploid, has_type, epi, an_epi, ref, an_ref."""
    p = os.path.join(CNV_DIR, tag + "_prediction.csv")
    if not os.path.exists(p):
        return None
    d = {"scored": 0, "aneuploid": 0, "has_type": False,
         "epi": 0, "an_epi": 0, "ref": 0, "an_ref": 0}
    with open(p, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh)
        d["has_type"] = "type" in (rd.fieldnames or [])
        for row in rd:
            d["scored"] += 1
            an = row.get("copykat.pred") == "aneuploid"
            d["aneuploid"] += an
            if d["has_type"]:
                t = (row.get("type") or "").strip()
                if t == "epithelial":
                    d["epi"] += 1
                    d["an_epi"] += an
                elif t in ("immune", "stromal"):
                    d["ref"] += 1
                    d["an_ref"] += an
    return d


def pct(n, d):
    return "%.1f%%" % (100.0 * n / d) if d else ""


rows = []
for tag in sorted(STE):
    s = stats.get(tag, {})
    pred = read_pred(tag)
    epi_avail, epi_used = s.get("epi_avail"), s.get("epi_used")
    qc = s.get("qc")
    subsampled = (epi_avail is not None and epi_used is not None and epi_avail > epi_used)

    row = {
        "sample": tag, "subtype": SUBTYPE[tag], "STE": STE[tag],
        "cells_QC": qc if qc is not None else "",
        "epithelial_total": epi_avail if epi_avail is not None else "",
        "epithelial_passed": epi_used if epi_used is not None else "",
        "cells_scored": "", "aneuploid_called": "", "aneuploid_in_epithelial": "",
        "pct_aneuploid_in_epithelial": "", "pct_aneuploid_in_reference": "",
        "aneuploid_est_total": "", "pct_of_all_cells": "",
        "evaluable": "no", "note": "",
    }

    if pred is None:
        row["note"] = "未运行"
        rows.append(row)
        continue

    notes = []
    row["cells_scored"] = pred["scored"]
    row["aneuploid_called"] = pred["aneuploid"]

    if s.get("fallback"):
        notes.append("无上皮簇")
    if pred["has_type"] and pred["epi"] == 0:
        notes.append("送入细胞无上皮, aneuploid落在免疫/基质簇→假阳性")

    if not pred["has_type"]:
        ## old script version: no type column, epithelial/reference split cannot
        ## be recovered from the CSV; denominator is all cells passed
        row["aneuploid_in_epithelial"] = pred["aneuploid"]
        row["pct_aneuploid_in_epithelial"] = pct(pred["aneuploid"], pred["scored"])
        row["aneuploid_est_total"] = pred["aneuploid"]
        row["evaluable"] = "yes"
        notes.append("旧版本无type列, 上皮/基质无法拆分")
    elif pred["epi"] == 0:
        row["pct_aneuploid_in_reference"] = pct(pred["an_ref"], pred["ref"])
        row["evaluable"] = "no"
    else:
        row["aneuploid_in_epithelial"] = pred["an_epi"]
        row["pct_aneuploid_in_epithelial"] = pct(pred["an_epi"], pred["epi"])
        row["pct_aneuploid_in_reference"] = pct(pred["an_ref"], pred["ref"])
        row["evaluable"] = "yes"
        if subsampled and epi_avail:
            row["aneuploid_est_total"] = "%d*" % int(round(
                pred["an_epi"] / pred["epi"] * epi_avail))
        else:
            row["aneuploid_est_total"] = pred["an_epi"]
        if pred["ref"] and pred["an_ref"] / pred["ref"] > 0.5:
            notes.append("参考簇也判aneuploid(可疑)")
        if pred["epi"] < 200:
            notes.append("上皮<200, 比例精度低")

    ## the fraction of ALL cells must use the back-scaled estimate, otherwise a
    ## subsampled sample looks falsely tumour-poor
    base = row["aneuploid_est_total"]
    if qc and base != "":
        row["pct_of_all_cells"] = pct(int(str(base).rstrip("*")), qc)
    if subsampled:
        notes.append("上皮随机下采样")

    row["note"] = ";".join(notes)
    rows.append(row)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

hdr = ["sample", "subtype", "STE", "cells_QC", "epithelial_total", "epithelial_passed",
       "cells_scored", "aneuploid_called", "aneuploid_in_epithelial",
       "pct_aneuploid_in_epithelial", "pct_aneuploid_in_reference",
       "aneuploid_est_total", "pct_of_all_cells", "evaluable", "note"]
print("\t".join(hdr))
for r in rows:
    print("\t".join(str(r[k]) for k in hdr))
print("\n* 上皮细胞超过上限被随机下采样, 数值为按比例回推的估计")
print("written:", OUT)
