"""Leave-one-patient-out sensitivity of the STE association (F4 robustness).

With 9 testable patients (4 STE+ vs 5 STE-) a single influential sample can
create or destroy the contrast, so every reported association is re-computed
after removing one patient at a time. The output says whether the effect
survives, shrinks, or is carried by one sample.

Pure stdlib on purpose: no scipy/pandas in this interpreter.

Usage: python scripts/ste_sensitivity.py
Input : results/f3f4/program_scores_by_patient.csv
Output: results/f3f4/ste_association_loo.csv
"""
import csv
import os

IN = os.path.join("results", "f3f4", "program_scores_by_patient.csv")
OUT = os.path.join("results", "f3f4", "ste_association_loo.csv")
PROGRAMS = ["invasion_ecm", "emt", "osteomimicry", "proliferation",
            "hypoxia", "ifn_response", "basal_stem"]


def cliff(a, b):
    if not a or not b:
        return ""
    pos = neg = 0
    for x in a:
        for y in b:
            if x > y:
                pos += 1
            elif x < y:
                neg += 1
    return (pos - neg) / (len(a) * len(b))


rows = list(csv.DictReader(open(IN, newline="", encoding="utf-8-sig")))
rows = [r for r in rows if r["STE"] in ("Yes", "No") and r["tag"] != "BC_04_1"]
print("test patients:", len(rows),
      "| STE+:", [r["tag"] for r in rows if r["STE"] == "Yes"],
      "| STE-:", [r["tag"] for r in rows if r["STE"] == "No"])

out = []
for p in PROGRAMS:
    col = "score_" + p
    base_y = [float(r[col]) for r in rows if r["STE"] == "Yes"]
    base_n = [float(r[col]) for r in rows if r["STE"] == "No"]
    base_d = sum(base_y) / len(base_y) - sum(base_n) / len(base_n)
    base_cl = cliff(base_y, base_n)
    deltas, cliffs = [], []
    for r in rows:
        keep = [x for x in rows if x is not r]
        y = [float(x[col]) for x in keep if x["STE"] == "Yes"]
        n = [float(x[col]) for x in keep if x["STE"] == "No"]
        deltas.append(sum(y) / len(y) - sum(n) / len(n))
        cliffs.append(cliff(y, n))
    sign_flip = any((d > 0) != (base_d > 0) for d in deltas)
    worst = min(cliffs, key=lambda c: c if base_cl >= 0 else -c)
    out.append({
        "program": p,
        "diff_all": round(base_d, 4),
        "cliff_all": round(base_cl, 3),
        "diff_loo_min": round(min(deltas), 4),
        "diff_loo_max": round(max(deltas), 4),
        "cliff_loo_min": worst,
        "sign_flips_on_drop": "是" if sign_flip else "否",
    })

order = sorted(out, key=lambda d: -abs(d["cliff_all"]))
with open(OUT, "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=list(order[0]))
    w.writeheader()
    w.writerows(order)

hdr = ["program", "diff_all", "cliff_all", "diff_loo_min", "diff_loo_max",
       "cliff_loo_min", "sign_flips_on_drop"]
print("\t".join(hdr))
for d in order:
    print("\t".join(str(d[k]) for k in hdr))
print("\nwritten:", OUT)
