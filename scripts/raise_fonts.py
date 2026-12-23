"""Raise every font size below 6 pt to a 6 pt floor, in the figure scripts.

Why a script and not a find-and-replace: the figures are drawn at 7.0-7.2 in, which is
the double-column width of the target journal, so a 5.2 pt label prints at 5.2 pt. The
journals in scope set 6 pt as the floor. The map is max(x, 6.0), which is monotone --
a 5.6 pt label does not end up larger than a 6.0 pt one -- and leaves every size at or
above the floor untouched, so the title/body hierarchy survives.

Only the numeric literal after `fontsize=` or `labelsize=` is touched. Marker sizes
(`s=`), padding (`pad=`) and line widths are left alone, because raising those changes
the geometry rather than the legibility.

Usage: python scripts/raise_fonts.py [--apply]
"""
import re
import sys
import glob

FLOOR = 6.0
PAT = re.compile(r"(fontsize|labelsize)\s*=\s*([0-9]+(?:\.[0-9]+)?)")

apply = "--apply" in sys.argv
total = 0
report = []

for path in sorted(glob.glob("scripts/fig*_draw.py")):
    src = open(path, encoding="utf-8").read()

    def fix(m):
        global total
        key, val = m.group(1), float(m.group(2))
        if val >= FLOOR:
            return m.group(0)
        total += 1
        return "%s=%s" % (key, ("%g" % FLOOR))

    new = PAT.sub(fix, src)
    n_here = len(PAT.findall(src)) - len(
        [m for m in PAT.finditer(src) if float(m.group(2)) >= FLOOR])
    if n_here:
        report.append((path, n_here))
    if apply and new != src:
        open(path, "w", encoding="utf-8").write(new)

for p, n in report:
    print("%-28s %3d" % (p, n))
print("total below floor: %d" % total)
if not apply:
    print("dry run -- pass --apply to write")
else:
    print("written")
