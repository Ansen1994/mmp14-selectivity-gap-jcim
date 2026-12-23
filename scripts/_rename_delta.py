# -*- coding: utf-8 -*-
"""Rename the selectivity delta to Delta*pIC50; keep Cliff's delta as delta."""
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# --- manuscript: first qualify bare delta's that mean Cliff's delta ----------
p = os.path.join(ROOT, "md_out", "manuscript_v1.md")
s = open(p, encoding="utf-8").read()
qual = [
    ("interval on \u03b4", "interval on Cliff's \u03b4"),
    ("\u03b4 is estimated too imprecisely", "Cliff's \u03b4 is estimated too imprecisely"),
    ("to \u03b4 = 0.60", "to Cliff's \u03b4 = 0.60"),
    ("invasion/ECM \u03b4 = 0.6", "invasion/ECM Cliff's \u03b4 = 0.6"),
    ("hypoxia \u03b4 = 0.7", "hypoxia Cliff's \u03b4 = 0.7"),
    ("gave \u03b4 = 0.75", "gave Cliff's \u03b4 = 0.75"),
    ("lower-right cell: \u03b4 = +0.80", "lower-right cell: Cliff's \u03b4 = +0.80"),
    ("decision rules (\u03b4 \u2265 0.5", "decision rules (Cliff's \u03b4 \u2265 0.5"),
    ("sensitivity gives \u03b4 = 0.67", "sensitivity gives Cliff's \u03b4 = 0.67"),
    ("malignant cells (\u03b4)", "malignant cells (Cliff's \u03b4)"),
    ("lower-right cell (\u03b4 = +0.80", "lower-right cell (Cliff's \u03b4 = +0.80"),
    ("and \u03b4 0.80", "and Cliff's \u03b4 0.80"),
]
for a, b in qual:
    if a in s:
        s = s.replace(a, b)
    else:
        print("WARN not found:", a)
# protect all Clifford deltas
s = s.replace("Cliff's \u03b4", "@@CLIFF@@")
s = s.replace("\u0394\u03b4", "\u0394(\u0394pIC50)")
s = s.replace("\u03b4", "\u0394pIC50")
s = s.replace("@@CLIFF@@", "Cliff's \u03b4")
open(p, "w", encoding="utf-8").write(s)

# --- fig3 script: every delta is the selectivity Delta ----------------------
p = os.path.join(ROOT, "scripts", "fig3_draw.py")
s = open(p, encoding="utf-8").read()
s = s.replace("\u03b4", "\u0394pIC50")
open(p, "w", encoding="utf-8").write(s)

# --- fig6 script: only panel c 'best delta' is selectivity ----------------
p = os.path.join(ROOT, "scripts", "fig6_draw.py")
s = open(p, encoding="utf-8").read()
s = s.replace("best \u03b4 +0.59", "best \u0394pIC50 +0.59")
open(p, "w", encoding="utf-8").write(s)

# --- cover letter ----------------------------------------------------------
p = os.path.join(ROOT, "doc_out", "JCIM_submission", "01_Cover_Letter",
                 "Cover_Letter_JCIM.md")
s = open(p, encoding="utf-8").read()
s = s.replace("Cliff's \u03b4", "@@CLIFF@@")
s = s.replace("\u03b4", "\u0394pIC50")
s = s.replace("@@CLIFF@@", "Cliff's \u03b4")
open(p, "w", encoding="utf-8").write(s)
print("done")
