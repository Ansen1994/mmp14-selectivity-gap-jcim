"""Italicise gene symbols in the manuscript, ACS style.

Why a script rather than search-and-replace: the text contains 190-odd
occurrences, some inside hyphenated compounds (*MMP14*-free), some that must
NOT be italicised (IC50 is a unit, RS1 is a PDB ligand code, E40 and L2U are
ligand codes), and some already inside emphasis markers. A blind replace
corrupts all four categories.

Rules applied
  * only symbols in GENES are touched
  * a symbol is skipped when the preceding character is '*' or a word
    character, which protects *MMP14* and siMMP14-style tokens
  * a following hyphen is kept outside the emphasis: MMP14-free ->
    *MMP14*-free, because the hyphen is punctuation, not part of the symbol
  * fenced code blocks are left alone

Usage: python scripts/italicise_genes.py [--apply]
Without --apply it prints what would change and writes nothing.
"""
import re
import sys

SRC = "md_out/manuscript_v1.md"
GENES = ["MMP14", "MMP13", "MMP11", "MMP9", "MMP7", "MMP2", "MMP1",
         "TWIST2", "TWIST1", "THY1", "RGS5", "NOTCH3", "MYL9", "MYH11",
         "CAV1", "CA9", "ACTA2", "POSTN", "VCAN", "FN1", "LOX", "SPARC",
         ## stromal-score and single-cell marker genes added after the first pass:
         ## the §2.8 list had been half italicised, which reads as carelessness
         "PDGFRB", "FAP", "DES", "MCAM", "TAGLN", "NDUFA4L2", "DCN", "LUM",
         "VEGFA", "COL5A1"]

## longest first so MMP1 does not eat the start of MMP13
GENES = sorted(set(GENES), key=len, reverse=True)

text = open(SRC, encoding="utf-8").read()

## protect fenced code blocks
blocks = []


def stash(m):
    blocks.append(m.group(0))
    return "\x00BLOCK%d\x00" % (len(blocks) - 1)


work = re.sub(r"```.*?```", stash, text, flags=re.S)

counts = {}
for g in GENES:
    pat = re.compile(r"(?<![\*\w])" + g + r"(?![\w])")
    n = len(pat.findall(work))
    if n:
        counts[g] = n
        work = pat.sub("*" + g + "*", work)

for i, b in enumerate(blocks):
    work = work.replace("\x00BLOCK%d\x00" % i, b)

total = sum(counts.values())
print("replacements by symbol:")
for g, n in sorted(counts.items(), key=lambda kv: -kv[1]):
    print("  %-8s %3d" % (g, n))
print("total %d" % total)

## show the compound cases explicitly, they are where this usually goes wrong
for probe in ("MMP14-free", "MMP14-positive"):
    for m in re.finditer(re.escape(probe), text):
        s = max(0, m.start() - 45)
        print("  context: ...%s..." % text[s:m.end() + 25].replace("\n", " "))

## never let a unit or a ligand code through
for bad in ("*IC50*", "*RS1*", "*E40*", "*L2U*"):
    if bad in work:
        raise SystemExit("refusing to write: %s was italicised" % bad)

if "--apply" in sys.argv:
    open(SRC, "w", encoding="utf-8").write(work)
    print("written", SRC)
else:
    print("dry run -- pass --apply to write")
