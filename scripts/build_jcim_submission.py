#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Build the JCIM submission package from the current final manuscript.

Outputs under doc_out/JCIM_submission/:
  01_Cover_Letter/            Cover_Letter_JCIM.md / .pdf
  02_Manuscript/              Manuscript_MMP14_selectivity_gap.pdf/.html/.md
  03_Supporting_Information/  Supporting_Information.pdf/.html/.md
                              Table_S1_clinical_field_audit.csv
  04_TOC_Graphic/             toc_graphic.{tiff,eps,pdf,png} + toc_graphic_page.pdf
  05_Figures/                 fig1..6 / figs1..4 .pdf/.png + legends
  06_Forms_Declarations/      CRediT/funding/COI + submission_pack copy
  07_Checklists/              submission_checklist.md
  README_submission_manifest.md

The main text PDF is built cleanly from md_out/manuscript_v1.md (internal
checklist dropped; no author-preview banner).  The Supporting Information is
assembled from the Supplementary sections of the same file plus a 50-row
listing of clinical_field_audit.csv.

Usage: python scripts/build_jcim_submission.py
"""
import csv
import html
import os
import re
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, "doc_out")
PKG = os.path.join(DOC, "JCIM_submission")
SRC = os.path.join(ROOT, "md_out", "manuscript_v1.md")
CHROME = r"C:\Program Files\Google\Chrome\Application\chrome.exe"
FIGS = ["fig1", "fig2", "fig3", "fig4", "fig5", "fig6",
        "figs1", "figs2", "figs3", "figs4"]
FIG_LABEL = {"fig%d" % i: "Figure %d" % i for i in range(1, 7)}
FIG_LABEL.update({"figs%d" % i: "Supplementary Figure S%d" % i for i in range(1, 5)})

CSS = """
@page { size: Letter; margin: 20mm 19mm 18mm 19mm; }
html { -webkit-print-color-adjust: exact; print-color-adjust: exact; }
body { font: 10.4pt/1.55 "Times New Roman", Georgia, serif; color:#111;
       text-align: justify; hyphens: auto; }
h1.title { font-size:16pt; line-height:1.25; margin:0 0 10pt 0; text-align:left; }
h1 { font-size:15pt; margin:0 0 8pt 0; }
h2.h2 { font-size:12pt; margin:15pt 0 5pt 0; page-break-after:avoid; }
h3.h3 { font-size:10.8pt; font-style:italic; margin:11pt 0 3pt 0;
        page-break-after:avoid; }
p { margin:0 0 5.5pt 0; }
p.note { background:#f6f6f6; border-left:2.5pt solid #999; padding:3pt 6pt;
         font-size:9.6pt; }
code { font-family:"DejaVu Sans Mono", Consolas, monospace; font-size:9pt;
       background:#f4f4f4; padding:0 1.5pt; }
table { border-collapse:collapse; width:100%; font-size:7.6pt; margin:6pt 0 10pt 0; }
th, td { border-top:0.5pt solid #bbb; border-bottom:0.5pt solid #bbb;
         padding:2pt 3pt; text-align:left; vertical-align:top; }
th { background:#f0f3f7; font-weight:bold; }
ol, ul { margin:0 0 6pt 0; padding-left:16pt; }
li { margin:0 0 2.5pt 0; }
figure { margin:12pt 0 14pt 0; page-break-inside:avoid; text-align:center; }
figure img { max-width:100%; max-height:8.45in; width:auto; height:auto; }
figcaption { font:8.8pt/1.4 "DejaVu Sans", Arial, sans-serif; color:#333;
             margin-top:4pt; text-align:left; }
.pagebreak { page-break-before:always; }
.small { font-size:8.5pt; color:#444; }
"""

HTML = """<!DOCTYPE html><html><head><meta charset="utf-8"><title>%s</title>
<style>%s</style></head><body>
%s
</body></html>
"""


def inline(s):
    s = html.escape(s)
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s, flags=re.S)
    s = re.sub(r"(?<![\w*])\*([^*\n]+)\*(?![\w*])", r"<em>\1</em>", s)
    return s


def md_to_html(text):
    lines = text.splitlines()
    out, i = [], 0
    while i < len(lines):
        s = lines[i].strip()
        if not s or s == "---":
            i += 1
            continue
        m = re.match(r"^(#{1,3}) (.*)$", s)
        if m:
            lvl, body = len(m.group(1)), m.group(2)
            cls = "title" if lvl == 1 else ("h2" if lvl == 2 else "h3")
            out.append("<h%d class=%s>%s</h%d>" % (lvl, cls, inline(body), lvl))
            i += 1
            continue
        if s.startswith("|"):
            block = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                block.append(lines[i].strip()); i += 1
            rows = [[c.strip() for c in r.strip("|").split("|")] for r in block]
            head = rows[0]
            body = [r for r in rows[1:] if not re.match(r"^[-: ]+$", "".join(r))]
            t = ["<table>", "<thead><tr>"]
            t += ["<th>%s</th>" % inline(c) for c in head]
            t.append("</tr></thead><tbody>")
            for r in body:
                t.append("<tr>" + "".join("<td>%s</td>" % inline(c) for c in r) + "</tr>")
            t.append("</tbody></table>")
            out.append("\n".join(t)); continue
        if s.startswith(">"):
            out.append('<p class="small">%s</p>' % inline(s.lstrip("> ").strip())); i += 1; continue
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
            out.append("<ol>" + "".join("<li>%s</li>" % inline(re.sub(r"^\d+\. ", "", it))
                                         for it in items) + "</ol>")
            continue
        if re.match(r"^[-*] ", s):
            items = []
            while i < len(lines) and re.match(r"^[-*] ", lines[i].strip()):
                items.append(lines[i].strip()[2:]); i += 1
            out.append("<ul>" + "".join("<li>%s</li>" % inline(it) for it in items) + "</ul>")
            continue
        para = [s]; i += 1
        while i < len(lines):
            ns = lines[i].strip()
            if (not ns or ns == "---" or ns.startswith("#") or ns.startswith("|")
                    or ns.startswith(">") or re.match(r"^(\d+\.|[-*]) ", ns)):
                break
            para.append(ns); i += 1
        out.append("<p>%s</p>" % inline(" ".join(para)))
    return "\n".join(out)


def render_pdf(html_doc, html_path, pdf_path):
    os.makedirs(os.path.dirname(os.path.abspath(html_path)), exist_ok=True)
    with open(html_path, "w", encoding="utf-8") as fh:
        fh.write(html_doc)
    tmp_pdf = os.path.abspath(pdf_path).replace(".pdf", ".tmp.pdf")
    tmp_profile = os.path.join(DOC, "_chrome_tmp_pkg")
    os.makedirs(tmp_profile, exist_ok=True)
    if os.path.exists(tmp_pdf):
        os.remove(tmp_pdf)
    url = "file:///" + os.path.abspath(html_path).replace(os.sep, "/")
    cmd = [CHROME, "--headless=new", "--disable-gpu", "--no-sandbox",
           "--user-data-dir=" + tmp_profile, "--no-pdf-header-footer",
           "--print-to-pdf=" + tmp_pdf, url]
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=240)
    if proc.returncode != 0 or not os.path.exists(tmp_pdf):
        sys.stderr.write(proc.stderr.decode("utf-8", "replace")[-2000:])
        raise RuntimeError("chrome failed for " + html_path)
    try:
        os.replace(tmp_pdf, pdf_path)
    except PermissionError:
        with open(pdf_path, "wb") as fh:
            fh.write(open(tmp_pdf, "rb").read())
        os.remove(tmp_pdf)
    shutil.rmtree(tmp_profile, ignore_errors=True)
    print("wrote", os.path.relpath(pdf_path, ROOT), os.path.getsize(pdf_path), "bytes")


def fig_html(keys):
    out = []
    for k in keys:
        p = os.path.join(ROOT, "results", "figs", k + ".png")
        if not os.path.exists(p):
            print("missing figure", p, file=sys.stderr); continue
        out.append('<figure><img src="file:///%s" alt="%s">'
                   '<figcaption><b>%s.</b></figcaption></figure>'
                   % (p.replace(os.sep, "/"), k, FIG_LABEL[k]))
    return "\n".join(out)


def build_manuscript():
    text = open(SRC, encoding="utf-8").read()
    cut = text.find("## 提交前待办")
    if cut > 0:
        text = text[:cut].rstrip() + "\n"
    # SI is supplied as a separate file; do not duplicate it in the main manuscript.
    i_si = text.find("**Supplementary Figure S1.")
    i_ref = text.find("## References", i_si)
    if i_si > 0 and i_ref > i_si:
        text = (text[:i_si].rstrip()
                + "\n\n**Supporting Information.** Supplementary Figures S1–S4, "
                  "Supplementary Note S1, Supplementary Tables S1–S4 and the full "
                  "clinical-field audit listing are provided in the separate "
                  "Supporting_Information.pdf.\n\n"
                + text[i_ref:])
    # Submission copy of the reference list: remove internal reading notes, PMIDs
    # and the bracketed annotations that belong to the working file only.
    i_ref = text.find("## References")
    if i_ref > 0:
        head, refs = text[:i_ref], text[i_ref:]
        refs = re.sub(r"\[(?!(?:⁶⁸Ga|\(Q\)SAR)\])[^\]]*\]", "", refs, flags=re.S)
        refs = re.sub(r"\s*PMID \d+\.", "", refs)
        # blank lines inside an ordered list would split it into several <ol>s
        refs = "\n".join(ln.rstrip() for ln in refs.splitlines() if ln.strip())
        text = head + refs
    body = md_to_html(text)
    body += "\n" + '<div class="pagebreak"></div><h2 class="h2">Figures</h2>\n' + fig_html(FIGS[:6])
    doc = HTML % ("Manuscript — MMP14 selectivity gap", CSS, body)
    outdir = os.path.join(PKG, "02_Manuscript")
    render_pdf(doc, os.path.join(outdir, "Manuscript_MMP14_selectivity_gap.html"),
               os.path.join(outdir, "Manuscript_MMP14_selectivity_gap.pdf"))
    with open(os.path.join(outdir, "Manuscript_MMP14_selectivity_gap.md"),
              "w", encoding="utf-8") as fh:
        fh.write(text)


def s1_markdown():
    rows = list(csv.DictReader(open(os.path.join(ROOT, "results", "f9",
                                                  "clinical_field_audit.csv"),
                                     encoding="utf-8-sig")))
    rows.sort(key=lambda r: (0 if r["patient"] == "BC_01" else 1, int(r["field_index"])))
    out = ["| Patient | Field | Value as deposited | Status | Note | Handling |",
           "|---|---|---|---|---|---|"]
    for r in rows:
        cells = [r["patient"], r["field"], r["value_as_deposited"], r["status"],
                 r["note"] or "—", r["handling_in_this_paper"]]
        cells = [c.replace("|", "\\|").strip() for c in cells]
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


def build_si():
    text = open(SRC, encoding="utf-8").read()
    i_s1 = text.index("**Supplementary Figure S1.")
    i_note = text.index("**Supplementary Note S1.")
    i_t1 = text.index("**Supplementary Table S1.")
    i_t2 = text.index("**Supplementary Table S2.")
    i_t3 = text.index("**Supplementary Table S3.")
    i_t4 = text.index("**Supplementary Table S4.")
    i_ref = text.index("\n---\n\n## References", i_t4)
    b_fig = text[i_s1:i_note].strip()
    b_note = text[i_note:i_t1].strip()
    b_t1 = text[i_t1:i_t2].strip()
    b_t2 = text[i_t2:i_t3].strip()
    b_t3 = text[i_t3:i_t4].strip()
    b_t4 = text[i_t4:i_ref].strip()

    md = [
        "# Supporting Information",
        "",
        "**The selectivity gap for *MMP14* in breast-cancer bone metastasis: a "
        "single-cell and chemical-informatics audit**",
        "",
        "**Authors:** Ansheng Xu, Cheng Chen, Guobing Yin, Jing Luo",
        "",
        "**Correspondence:** Jing Luo (190448@hospital.cqmu.edu.cn); "
        "Guobing Yin (300373@hospital.cqmu.edu.cn)",
        "",
        "## Supplementary Figure Legends",
        "",
        b_fig,
        "",
        "## Supplementary Note S1",
        "",
        b_note,
        "",
        "## Supplementary Tables",
        "",
        b_t1,
        "",
        "**Full Supplementary Table S1 listing.** All 50 rows (BC_01 and BC_04 x 25 "
        "fields) of `clinical_field_audit.csv`, in the order of the source table. "
        "`—` means the source note is empty.",
        "",
        s1_markdown(),
        "",
        b_t2,
        "",
        b_t3,
        "",
        b_t4,
        "",
    ]
    md_body = "\n".join(md)
    figs = fig_html(["figs1", "figs2", "figs3", "figs4"])
    md = (md_body + '\n\n<div class="pagebreak"></div>\n\n'
          "## Supplementary Figures\n\n" + figs)
    outdir = os.path.join(PKG, "03_Supporting_Information")
    with open(os.path.join(outdir, "Supporting_Information.md"), "w", encoding="utf-8") as fh:
        fh.write(md)
    body = (md_to_html(md_body)
            + '\n<div class="pagebreak"></div>\n<h2>Supplementary Figures</h2>\n'
            + figs)
    doc = HTML % ("Supporting Information — MMP14 selectivity gap", CSS, body)
    render_pdf(doc, os.path.join(outdir, "Supporting_Information.html"),
               os.path.join(outdir, "Supporting_Information.pdf"))
    shutil.copyfile(os.path.join(ROOT, "results", "f9", "clinical_field_audit.csv"),
                    os.path.join(outdir, "Table_S1_clinical_field_audit.csv"))


def build_cover_letter():
    src = os.path.join(PKG, "01_Cover_Letter", "Cover_Letter_JCIM.md")
    md = open(src, encoding="utf-8").read()
    doc = HTML % ("Cover letter — JCIM", CSS, md_to_html(md))
    render_pdf(doc, os.path.join(PKG, "01_Cover_Letter", "Cover_Letter_JCIM.html"),
               os.path.join(PKG, "01_Cover_Letter", "Cover_Letter_JCIM.pdf"))


def copy_assets():
    # TOC
    for f in ["toc_graphic.tiff", "toc_graphic.eps", "toc_graphic.pdf",
              "toc_graphic.png", "toc_graphic_page.pdf", "toc_graphic.md"]:
        s = os.path.join(ROOT, "results", "figs", f)
        if os.path.exists(s):
            shutil.copyfile(s, os.path.join(PKG, "04_TOC_Graphic", f))
    # figures + legends
    dst = os.path.join(PKG, "05_Figures")
    for k in FIGS:
        for ext in (".pdf", ".png"):
            s = os.path.join(ROOT, "results", "figs", k + ext)
            if os.path.exists(s):
                shutil.copyfile(s, os.path.join(dst, k + ext))
    legs = os.path.join(dst, "legends")
    os.makedirs(legs, exist_ok=True)
    for k in FIGS:
        s = os.path.join(ROOT, "results", "figs", k + "_legend.md")
        if os.path.exists(s):
            shutil.copyfile(s, os.path.join(legs, os.path.basename(s)))
    # forms / working submission pack
    shutil.copyfile(os.path.join(DOC, "submission_pack.md"),
                    os.path.join(PKG, "06_Forms_Declarations",
                                 "submission_pack_working.md"))


def write_forms_and_checklist():
    fdir = os.path.join(PKG, "06_Forms_Declarations")
    with open(os.path.join(fdir, "author_info_CRediT_COI_funding.md"), "w",
              encoding="utf-8") as fh:
        fh.write("""# Author information, CRediT, COI, funding

**Title:** The selectivity gap for *MMP14* in breast-cancer bone metastasis: a single-cell and chemical-informatics audit

**Authors:** Ansheng Xu¹,⁴, Cheng Chen¹,⁴, Guobing Yin¹,#, Jing Luo²,³,⁴,*  

**Affiliations:**
1. Department of Breast and Thyroid Surgery, The Second Affiliated Hospital of Chongqing Medical University, Chongqing 400010, China
2. Department of Pathology, College of Basic Medicine, Chongqing Medical University, Chongqing 400016, China
3. Molecular Medicine Diagnostic and Testing Center, Chongqing Medical University, Chongqing 400016, China
4. Department of Clinical Pathology Laboratory of Pathology Diagnostic Center, Chongqing Medical University, 1 Yixueyuan Road, Yuzhong District, Chongqing 400016, China

**Corresponding authors:** Jing Luo (190448@hospital.cqmu.edu.cn; ORCID 0009-0007-5465-8122); Guobing Yin (300373@hospital.cqmu.edu.cn)

**CRediT:**
- Ansheng Xu: Conceptualization, Data curation, Formal analysis, Investigation, Methodology, Software, Visualization, Writing – original draft
- Cheng Chen: Data curation, Formal analysis, Investigation, Validation, Visualization, Writing – review & editing
- Guobing Yin: Conceptualization, Project administration, Supervision, Writing – review & editing
- Jing Luo: Conceptualization, Data curation, Methodology, Project administration, Supervision, Writing – review & editing

**Competing interests:** The authors declare no competing interests.

**Funding:** This work received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.

**Acknowledgements:** The authors thank the authors of GSE266330, GSE20685 and GSE176078, and the ChEMBL team, for making their data publicly available.
""")

    cdir = os.path.join(PKG, "07_Checklists")
    with open(os.path.join(cdir, "submission_checklist.md"), "w", encoding="utf-8") as fh:
        fh.write("""# JCIM submission checklist (2026-12-23)

## Ready
- [x] Cover letter (`01_Cover_Letter/Cover_Letter_JCIM.pdf` + .md)
- [x] Main manuscript PDF clean, 36 pp incl. figures (`02_Manuscript/Manuscript_MMP14_selectivity_gap.pdf`)
- [x] Supporting Information PDF (`03_Supporting_Information/Supporting_Information.pdf`)
- [x] TOC graphic `.tiff/.eps/.pdf/.png` + `toc_graphic_page.pdf`
- [x] Figures 1–6 + S1–S4 `.pdf/.png` + legends
- [x] Author/affiliation/corresponding/CRediT/COI/funding/acknowledgements
- [x] 35 references renumbered; Tables S1–S4; Note S1

## Must do before submission
- [ ] Replace `[REPOSITORY TO BE ASSIGNED]` in main text with real repository DOI (authorisation needed)
- [ ] Decide TOC placement: upload separately (use `toc_graphic.tiff`) or append `toc_graphic_page.pdf` (36→37 pp)
- [ ] Fill 3–5 suggested reviewers (optional for ACS; `06_Forms_Declarations` folder)

## Verify at submission
- [ ] JCIM/ACS current Article guidelines, TOC spec, data availability policy
- [ ] Current APC/OA route (subscription route 0 APC per project record)
- [ ] Abstract word count (=248, max 250)

## Known caveats
- `[REPOSITORY TO BE ASSIGNED]` appears in `02_Manuscript/Manuscript_MMP14_selectivity_gap.md/.pdf` until replaced.
- Cover letter is a draft; authors should confirm names/affiliations/CRediT.
- TOC graphic `toc_graphic_page.pdf` may need rerun after final author line (script `scripts/toc_graphic.py`).
""")

    rdir = PKG
    with open(os.path.join(rdir, "README_submission_manifest.md"), "w", encoding="utf-8") as fh:
        fh.write("""# JCIM submission package — manifest

Built 2026-12-23 from `md_out/manuscript_v1.md` (1,796 lines; abstract 248 words; 35 refs).

| Path | What |
|---|---|
| `01_Cover_Letter/Cover_Letter_JCIM.pdf` / `.md` | Cover letter (PDF for ACS upload) |
| `02_Manuscript/Manuscript_MMP14_selectivity_gap.pdf` | Clean manuscript PDF, 36 pp incl. figures (no preview banner) |
| `02_Manuscript/Manuscript_MMP14_selectivity_gap.html` / `.md` | HTML and Markdown source |
| `03_Supporting_Information/Supporting_Information.pdf` | SI: Supplementary Figures S1–S4, Note S1, Tables S1–S4, full 50-row S1 audit listing |
| `03_Supporting_Information/Supporting_Information.html` / `.md` | SI source |
| `03_Supporting_Information/Table_S1_clinical_field_audit.csv` | 50-row machine-readable Table S1 |
| `04_TOC_Graphic/` | `toc_graphic.tiff` (ACS upload), `.eps`, `.pdf`, `.png`, `toc_graphic_page.pdf` |
| `05_Figures/` | `fig1–6` and `figs1–4` `.pdf`/`.png` + `legends/` |
| `06_Forms_Declarations/` | Author/CRediT/COI/funding; working submission pack |
| `07_Checklists/submission_checklist.md` | Status and remaining actions |

## Remaining blockers (user input)
1. Repository DOI: main text still has `[REPOSITORY TO BE ASSIGNED]`.
2. TOC placement: separate upload vs merge into manuscript (merge → 37 pp).
3. Suggested reviewers (3–5) optional.

## Notes
- Source md is the single authoritative text; PDFs were rendered with Chrome headless from it.
- Author preview in `doc_out/manuscript_v1_preview.*` remains for internal use (banner + checklist note); do NOT upload it.
- TOC graphic spec: 3.25 × 1.75 in, 300 dpi TIFF/EPS/PDF.
""")
    print("wrote forms + checklist + README")


def main():
    for d in ["01_Cover_Letter", "02_Manuscript", "03_Supporting_Information",
              "04_TOC_Graphic", "05_Figures", "06_Forms_Declarations", "07_Checklists"]:
        os.makedirs(os.path.join(PKG, d), exist_ok=True)
    build_cover_letter()
    build_manuscript()
    build_si()
    copy_assets()
    write_forms_and_checklist()


if __name__ == "__main__":
    main()
