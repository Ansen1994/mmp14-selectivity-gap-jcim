"""Renumber the reference list into order of first citation (ACS style).

Why a script: the list had been grouped by content, so the body cited [3] before [1] and
refs 4, 6, 7 and 8 were never cited at all. ACS/JCIM numbers references in the order in
which they are cited, so the list has to be reordered and every in-text token rewritten
consistently. A manual pass over 130-odd tokens will introduce at least one wrong digit.

What it does
  1. reads the body (everything before "## References")
  2. expands every [n], [n,m], [n-m] token into individual numbers, in citation order
  3. assigns the new number from the first appearance
  4. rewrites each token, collapsing consecutive runs back into "a–b"
  5. reorders the 17 reference entries and renumbers their prefixes
  6. verifies: 1..N all cited, the map is a bijection, the entry count is unchanged

Usage: python scripts/renumber_refs.py [--apply]
"""
import re
import sys

SRC = "md_out/manuscript_v1.md"
TOK = re.compile(r"\[(\d+(?:\s*[,\u2013-]\s*\d+)*)\]")
ENTRY = re.compile(r"^(\d+)\. ", re.M)


def expand(tok):
    out = []
    for part in re.split(r"\s*,\s*", tok):
        m = re.match(r"^(\d+)\s*[\u2013-]\s*(\d+)$", part)
        if m:
            a, b = int(m.group(1)), int(m.group(2))
            assert a <= b, part
            out.extend(range(a, b + 1))
        else:
            assert part.isdigit(), part
            out.append(int(part))
    return out


def collapse(nums):
    nums = sorted(set(nums))
    runs, start, prev = [], nums[0], nums[0]
    for n in nums[1:]:
        if n == prev + 1:
            prev = n
            continue
        runs.append((start, prev))
        start = prev = n
    runs.append((start, prev))
    parts = []
    for a, b in runs:
        if a == b:
            parts.append("%d" % a)
        elif b == a + 1:
            parts.extend(["%d" % a, "%d" % b])
        else:
            parts.append("%d\u2013%d" % (a, b))
    return ",".join(parts)


def main():
    text = open(SRC, encoding="utf-8").read()
    head, sep, tail = text.partition("## References")
    assert sep, "no References section"

    refs_part, sep2, todo_part = tail.partition("---\n\n## 提交前待办")

    ## every number in the order it is first cited, from the body only
    order = []
    for m in TOK.finditer(head):
        for n in expand(m.group(1)):
            if n not in order:
                order.append(n)
    old_max = max(order) if order else 0
    print("cited, in order of first appearance:", order)
    missing = [n for n in range(1, old_max + 1) if n not in order]
    if missing:
        print("!! never cited:", missing)

    new_of = {old: i + 1 for i, old in enumerate(order)}
    print("map:", {k: v for k, v in sorted(new_of.items())})

    ## rewrite body tokens
    def sub(m):
        return "[%s]" % collapse([new_of[n] for n in expand(m.group(1))])

    body = TOK.sub(sub, head)

    ## split the reference entries
    entries, starts = [], [m.start() for m in ENTRY.finditer(refs_part)]
    assert len(starts) == old_max, (len(starts), old_max)
    for i, st in enumerate(starts):
        en = starts[i + 1] if i + 1 < len(starts) else len(refs_part)
        entries.append(refs_part[st:en].rstrip() + "\n")

    ## re-emit in new order
    by_old = {int(ENTRY.match(e).group(1)): e for e in entries}
    out = []
    for old in order:
        e = by_old[old]
        e = ENTRY.sub("%d. " % new_of[old], e, count=1)
        out.append(e)
    orphan = [o for o in by_old if o not in new_of]
    if orphan:
        print("!! reference entries with no citation:", orphan)
        for o in sorted(orphan):
            out.append(ENTRY.sub("%d. " % (len(out) + 1), by_old[o], count=1))

    new_text = body + sep + "\n\n" + "".join(out) + "\n" + sep2 + todo_part

    ## verification
    got = [n for m in TOK.finditer(new_text.partition("## References")[0])
           for n in expand(m.group(1))]
    uniq = sorted(set(got))
    print("cited numbers after renumbering:", uniq)
    assert uniq == list(range(1, len(out) + 1)), (uniq, len(out))
    assert len(set(new_of.values())) == len(new_of)

    if "--apply" in sys.argv:
        open(SRC, "w", encoding="utf-8").write(new_text)
        print("written, %d entries" % len(out))
    else:
        print("dry run -- pass --apply to write")


main()
