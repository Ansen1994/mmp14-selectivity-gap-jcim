"""Render md_out/manuscript_v1.md to an author-preview PDF via headless Chrome.

The source is the single authoritative markdown; nothing here edits the text.
Only two transformations: the internal "submit checklist" section is dropped
(it is marked 投稿前删除 in the file) and the nine figure PNGs are appended
after the legends so the reader can see panel and caption together.

Usage: python scripts/make_author_preview.py
Output: doc_out/manuscript_v1_preview.html, doc_out/manuscript_v1_preview.pdf
"""
import html
import os
import re
import subprocess
import sys

SRC = "md_out/manuscript_v1.md"
OUT_HTML = "doc_out/manuscript_v1_preview.html"
OUT_PDF = "doc_out/manuscript_v1_preview.pdf"
FIGS = [(n, "results/figs/%s.png" % n) for n in
        ["fig1", "fig2", "fig3", "fig4", "fig5", "fig6",
         "figs1", "figs2", "figs3", "figs4"]]
FIG_LABEL = {"fig1": "Figure 1", "fig2": "Figure 2", "fig3": "Figure 3",
             "fig4": "Figure 4", "fig5": "Figure 5", "fig6": "Figure 6",
             "figs1": "Supplementary Figure S1",
             "figs2": "Supplementary Figure S2",
             "figs3": "Supplementary Figure S3",
             "figs4": "Supplementary Figure S4"}

text = open(SRC, encoding="utf-8").read()

# drop the internal pre-submission checklist
cut = text.find("## 提交前待办")
if cut > 0:
    text = text[:cut].rstrip() + "\n"

lines = text.splitlines()


def inline(s):
    s = html.escape(s)
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    # titles may wrap an italic *gene* inside the bold run (e.g. "Figure 3. ... *MMP14*"),
    # so the bold body is matched lazily rather than excluding asterisks outright
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s, flags=re.S)
    s = re.sub(r"(?<![\w*])\*([^*\n]+)\*(?![\w*])", r"<em>\1</em>", s)
    return s


out, i = [], 0
title_done = False

while i < len(lines):
    ln = lines[i]
    s = ln.strip()

    if not s:
        i += 1
        continue

    if s == "---":
        i += 1
        continue

    m = re.match(r"^(#{1,3}) (.*)$", s)
    if m:
        lvl, body = len(m.group(1)), m.group(2)
        if lvl == 1 and not title_done:
            out.append('<h1 class="title">%s</h1>' % inline(body))
            title_done = True
        else:
            cls = {2: "h2", 3: "h3"}[lvl]
            out.append('<h%d class="%s">%s</h%d>' % (lvl, cls, inline(body), lvl))
        i += 1
        continue

    # table
    if s.startswith("|"):
        block = []
        while i < len(lines) and lines[i].strip().startswith("|"):
            block.append(lines[i].strip())
            i += 1
        rows = [[c.strip() for c in r.strip("|").split("|")] for r in block]
        head = rows[0]
        body = [r for r in rows[1:] if not re.match(r"^[-: ]+$", "".join(r))]
        t = ['<table>', "<thead><tr>"]
        t += ["<th>%s</th>" % inline(c) for c in head]
        t.append("</tr></thead><tbody>")
        for r in body:
            t.append("<tr>" + "".join("<td>%s</td>" % inline(c) for c in r) + "</tr>")
        t.append("</tbody></table>")
        out.append("\n".join(t))
        continue

    if s.startswith(">"):
        out.append('<p class="note">%s</p>' % inline(s.lstrip("> ").strip()))
        i += 1
        continue

    if re.match(r"^\d+\. ", s):
        items = []
        while i < len(lines):
            cur = lines[i]
            if re.match(r"^\d+\. ", cur.strip()):
                items.append(cur.strip())
            elif cur.strip() and cur.startswith("   "):
                items[-1] += " " + cur.strip()
            else:
                break
            i += 1
        out.append("<ol>" + "".join(
            "<li>%s</li>" % inline(re.sub(r"^\d+\. ", "", it)) for it in items
        ) + "</ol>")
        continue

    if re.match(r"^[-*] ", s):
        items = []
        while i < len(lines) and re.match(r"^[-*] ", lines[i].strip()):
            items.append(lines[i].strip()[2:])
            i += 1
        out.append("<ul>" + "".join("<li>%s</li>" % inline(it) for it in items)
                   + "</ul>")
        continue

    # paragraph: join until blank line / structural line
    para = [s]
    i += 1
    while i < len(lines):
        nxt = lines[i]
        ns = nxt.strip()
        if (not ns or ns == "---" or ns.startswith("#") or ns.startswith("|")
                or ns.startswith(">") or re.match(r"^(\d+\.|[-*]) ", ns)):
            break
        para.append(ns)
        i += 1
    out.append("<p>%s</p>" % inline(" ".join(para)))

CSS = """
@page { size: Letter; margin: 20mm 19mm 18mm 19mm; }
html { -webkit-print-color-adjust: exact; print-color-adjust: exact; }
body { font: 10.4pt/1.55 "Times New Roman", Georgia, serif; color:#111;
       text-align: justify; hyphens: auto; }
.banner { border:0.8pt solid #1f4e79; background:#eaf1f8; padding:5pt 7pt;
          margin:0 0 14pt 0; font:8.6pt/1.35 "DejaVu Sans", Arial, sans-serif;
          color:#1f4e79; }
.banner b { letter-spacing:.04em; }
h1.title { font-size:16.5pt; line-height:1.25; margin:0 0 10pt 0; text-align:left; }
p.meta { font:9pt/1.45 "Times New Roman", serif; margin:0 0 2pt 0; }
h2.h2 { font-size:12pt; margin:15pt 0 5pt 0; page-break-after:avoid; }
h3.h3 { font-size:10.8pt; font-style:italic; margin:11pt 0 3pt 0;
        page-break-after:avoid; }
p { margin:0 0 5.5pt 0; }
p.note { background:#f6f6f6; border-left:2.5pt solid #999; padding:3pt 6pt;
         font-size:9.6pt; }
code { font-family:"DejaVu Sans Mono", Consolas, monospace; font-size:9pt;
       background:#f4f4f4; padding:0 1.5pt; }
table { border-collapse:collapse; width:100%; font-size:8.4pt; margin:6pt 0 10pt 0;
        page-break-inside:avoid; }
th, td { border-top:0.5pt solid #bbb; border-bottom:0.5pt solid #bbb;
         padding:2.4pt 3.5pt; text-align:left; vertical-align:top; }
th { background:#f0f3f7; font-weight:bold; }
ol, ul { margin:0 0 6pt 0; padding-left:16pt; }
li { margin:0 0 2.5pt 0; }
figure { margin:12pt 0 14pt 0; page-break-inside:avoid; text-align:center; }
figure img { width:100%; max-width:100%; }
figcaption { font:8.8pt/1.4 "DejaVu Sans", Arial, sans-serif; color:#333;
             margin-top:4pt; text-align:left; }
.pagebreak { page-break-before:always; }
.endnote { font:8.6pt/1.4 "DejaVu Sans", Arial, sans-serif; color:#555;
           border-top:0.5pt solid #bbb; margin-top:14pt; padding-top:5pt; }
"""

head = """<!DOCTYPE html><html><head><meta charset="utf-8">
<title>Author preview — MMP14 selectivity gap</title><style>%s</style></head><body>
<div class="banner"><b>AUTHOR PREVIEW</b> &nbsp;·&nbsp; md_out/manuscript_v1.md
rendered 2026-12-15 &nbsp;·&nbsp; not for submission. Author, affiliation, CRediT,
funding, acknowledgements and repository DOI are placeholders; references are
numbered in order of first citation (27 entries, all with DOI or registry identifier).</div>
""" % CSS

out.append('<div class="pagebreak"></div><h2 class="h2">Figures</h2>')
for key, path in FIGS:
    if not os.path.exists(path):
        print("missing figure:", path, file=sys.stderr)
        continue
    out.append('<figure><img src="file:///%s" alt="%s">'
               '<figcaption><b>%s.</b> Panel-level legend above.</figcaption>'
               '</figure>'
               % (os.path.abspath(path).replace(os.sep, "/"),
                  FIG_LABEL[key], FIG_LABEL[key]))

out.append('<p class="endnote">Internal pre-submission checklist (8 items) and the '
           'line-by-line consistency audit are kept outside this preview: see the end '
           'of <code>md_out/manuscript_v1.md</code> and '
           '<code>results/f9/final_consistency_check.md</code>.</p>')

page = head + "\n".join(out) + "\n</body></html>\n"
os.makedirs("doc_out", exist_ok=True)
open(OUT_HTML, "w", encoding="utf-8").write(page)
print("wrote", OUT_HTML, len(page), "bytes")

chrome = r"C:\Program Files\Google\Chrome\Application\chrome.exe"
url = "file:///" + os.path.abspath(OUT_HTML).replace(os.sep, "/")
## print to a scratch PDF with a private Chrome profile (a running Chrome would
## otherwise accept the command and write nothing), then replace the target.
## The preview panel may hold the target open on Windows; a failed rename is
## handled by overwriting in place.
tmp_pdf = os.path.abspath(OUT_PDF).replace(".pdf", ".tmp.pdf")
tmp_profile = os.path.abspath("doc_out/_chrome_tmp")
os.makedirs(tmp_profile, exist_ok=True)
if os.path.exists(tmp_pdf):
    os.remove(tmp_pdf)
cmd = [chrome, "--headless=new", "--disable-gpu", "--no-sandbox",
       "--user-data-dir=" + tmp_profile,
       "--no-pdf-header-footer", "--print-to-pdf=" + tmp_pdf, url]
proc = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
print("chrome exit", proc.returncode)
if proc.returncode != 0 or not os.path.exists(tmp_pdf):
    print(proc.stderr[-2000:], file=sys.stderr)
    sys.exit(1)
try:
    os.replace(tmp_pdf, OUT_PDF)
    wrote_target = OUT_PDF
except PermissionError:
    # the target (and a previously generated _current copy) may be held open by
    # a PDF viewer on Windows; keep the newest available copy under a fresh name
    wrote_target = None
    for suffix in ("_current", "_latest"):
        alt = OUT_PDF.replace(".pdf", suffix + ".pdf")
        try:
            with open(alt, "wb") as fh:
                fh.write(open(tmp_pdf, "rb").read())
            wrote_target = alt
            break
        except PermissionError:
            continue
    if wrote_target is None:
        raise
    os.remove(tmp_pdf)
import shutil
shutil.rmtree(tmp_profile, ignore_errors=True)
print("wrote", wrote_target, os.path.getsize(wrote_target), "bytes")
