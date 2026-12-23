# -*- coding: utf-8 -*-
"""Sync English figure captions from the manuscript into results/figs/*_legend.md
(only the English block; internal Chinese notes are preserved)."""
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
t = open(os.path.join(ROOT, "md_out", "manuscript_v1.md"), encoding="utf-8").read()

for n in (1, 2, 3, 4, 5, 6):
    start = t.index("**Figure %d." % n)
    nxt = t.index("**Figure %d." % (n + 1)) if n < 6 else t.index("**Supplementary", start)
    cap = t[start:nxt].strip()
    path = os.path.join(ROOT, "results", "figs", "fig%d_legend.md" % n)
    s = open(path, encoding="utf-8").read()
    if n == 4:
        tail = "## 制图与口径说明" + s.split("## 制图与口径说明", 1)[1]
        new = "# Figure 4 legend\n\n" + cap + "\n\n---\n\n" + tail
    else:
        # keep title line from existing file
        title = s.splitlines()[0]
        tail = "## 中文内部说明" + s.split("## 中文内部说明", 1)[1]
        new = title + "\n\n## English caption (submission text)\n\n" + cap + "\n\n" + tail
    open(path, "w", encoding="utf-8").write(new)
    print("synced", os.path.relpath(path, ROOT), len(cap), "chars")

# Supplementary Figure S1–S3 legends: replace stale copies with the SI captions
for n in (1, 2, 3):
    start = t.index("**Supplementary Figure S%d." % n)
    if n < 3:
        end = t.index("**Supplementary Figure S%d." % (n + 1))
    else:
        end = t.index("**Supplementary Figure S4.")
    cap = t[start:end].strip()
    path = os.path.join(ROOT, "results", "figs", "figs%d_legend.md" % n)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("# Supplementary Figure S%d — legend\n\n"
                 "## English caption (submission text)\n\n" % n + cap + "\n")
    print("synced", os.path.relpath(path, ROOT), len(cap), "chars")

# Supplementary Figure S4 legend
start = t.index("**Supplementary Figure S4.")
end = t.index("**Supplementary Note S1.")
cap = t[start:end].strip()
path = os.path.join(ROOT, "results", "figs", "figs4_legend.md")
with open(path, "w", encoding="utf-8") as fh:
    fh.write("# Supplementary Figure S4 — legend\n\n"
             "## English caption (submission text)\n\n" + cap + "\n")
print("wrote", os.path.relpath(path, ROOT), len(cap), "chars")
