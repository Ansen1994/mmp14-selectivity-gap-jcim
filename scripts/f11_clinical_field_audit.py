"""Line-by-line clinical-annotation audit for the two patients whose deposited
treatment fields cannot belong to a breast primary (BC_01, BC_04).

Reads the corrected October-2026 patient table of GSE266330 (Table S1 of the
source series) and writes:

    results/f9/clinical_field_audit.csv   one row per patient x field (25 x 2)
    results/f9/clinical_field_audit.md    summary with the pharmacology reading

Nothing is imputed and nothing is changed: the audit records what is deposited,
which fields are flagged, and how each field is used in this paper.

Usage: python scripts/f11_clinical_field_audit.py
"""
import os

import pandas as pd

SRC = ("data/GSE266330/supp/Supplimentary Tables_updated_2026-10/"
       "Table S1 patient infor_corrected_2026-10.xlsx")
OUT = "results/f9"

d = pd.read_excel(SRC, sheet_name="Sheet1", header=1)
assert len(d) == 63, len(d)

COLS = list(d.columns)
assert len(COLS) == 25, len(COLS)

## ---------------------------------------------------------------- the two rows
want = {"BC01": "BC_01", "BC04": "BC_04"}
rows = d[d["cancer.id"].isin(want)].copy()
assert len(rows) == 2
assert set(rows["cancer.id"]) == {"BC01", "BC04"}

## the exact strings the manuscript describes -- asserted, not paraphrased
EXPECT = {
    "BC01": {
        "cancer": "BC",
        "cancer subtype": "ER+,Her2-",
        "Lesion": "Lytic",
        "Soft tissue extension": "No",
        "Neoadjuvant": "Etoposide,carboplatin,atezolizumab",
        "Adjuvant": "Lurbinecttedin, docetaxel",
    },
    "BC04": {
        "cancer": "BC",
        "cancer subtype": "na",
        "Lesion": "Lytic",
        "Soft tissue extension": "No",
        "Adjuvant": "Tarceva",
        "Metastatic": "Tarceva, tagrisso (TKI)",
    },
}

C_NEO = " Neoadjuvant treatment \n(drug name, window, dose)"
C_NEO_R = "Neoadjuvant treatment response"
C_ADJ = "Adjuvant treatment (drug name, window, dose)"
C_MET = "Metastatic treatment \n(drug name, window, dose)"
C_MET_R = "Metastatic \ntreatment response"
C_NEO_C = "Neoadjuvant treatment category"
C_NEO_S = "Neoadjuvant treatment subclass"
C_ADJ_C = "Adjuvant treatment category"
C_ADJ_S = "Adjuvant treatment subclass"

for _, r in rows.iterrows():
    e = EXPECT[r["cancer.id"]]
    assert r["cancer"] == e["cancer"]
    assert r["cancer subtype"] == e["cancer subtype"]
    assert r["Lesion"] == e["Lesion"]
    assert r["Soft tissue extension"] == e["Soft tissue extension"]
assert rows.loc[rows["cancer.id"] == "BC01", C_NEO].iloc[0] == EXPECT["BC01"]["Neoadjuvant"]
assert rows.loc[rows["cancer.id"] == "BC01", C_ADJ].iloc[0] == EXPECT["BC01"]["Adjuvant"]
assert rows.loc[rows["cancer.id"] == "BC04", C_ADJ].iloc[0] == EXPECT["BC04"]["Adjuvant"]
assert rows.loc[rows["cancer.id"] == "BC04", C_MET].iloc[0] == EXPECT["BC04"]["Metastatic"]

## ---------------------------------------------------------------- classification
## default: descriptive; overridden below
DESCRIPTIVE = {
    "MDACC patient ID": "patient identifier",
    "cancer.id": "patient identifier",
    "cancer": "disease group (BC = breast cancer)",
    "cancer subtype": "receptor status as deposited",
    "Resection": "surgical procedure",
    "Anatomy": "bone site",
    "gender": "sex",
    "tissue.origin": "bone site",
    "Race": "race as deposited",
    "patient.id": "patient identifier",
    "cell numbers after demultiplexing from cellranger": "section size",
}
TECHNICAL = {
    "Seq.ID": "sequencing identifier",
    "replicate": "technical replicate",
    "barcodes (CMO)": "library barcode",
}
ANALYSIS = {
    "Lesion": "used in Section 2.1 (8 lytic vs 3 mixed)",
    "Soft tissue extension": "used as the STE grouping (Section 2.4)",
}

FLAG = {
    "BC01": {
        C_NEO: ("non-breast regimen: etoposide-platinum-atezolizumab",
                "flagged: annotation error; drug field not used as a variable"),
        C_NEO_R: ("response recorded for the flagged regimen",
                  "flagged: response field tied to the flagged regimen"),
        C_ADJ: ("lurbinectedin (small-cell lung) with docetaxel",
                "flagged: annotation error; drug field not used as a variable"),
        C_NEO_C: ("derived from the flagged neoadjuvant drug field",
                  "flagged: category inherits the flag"),
        C_NEO_S: ("derived from the flagged neoadjuvant drug field",
                  "flagged: category inherits the flag"),
        C_ADJ_C: ("derived from the flagged adjuvant drug field",
                  "flagged: category inherits the flag"),
        C_ADJ_S: ("derived from the flagged adjuvant drug field",
                  "flagged: category inherits the flag"),
    },
    "BC04": {
        C_ADJ: ("non-breast regimen: erlotinib (Tarceva)",
                "flagged: annotation error; drug field not used as a variable"),
        C_MET: ("non-breast regimen: erlotinib plus osimertinib (Tagrisso)",
                "flagged: annotation error; drug field not used as a variable"),
        C_MET_R: ("response recorded for the flagged regimen",
                  "flagged: response field tied to the flagged regimen"),
        C_ADJ_C: ("derived from the flagged adjuvant drug field",
                  "flagged: category inherits the flag"),
        C_ADJ_S: ("derived from the flagged adjuvant drug field",
                  "flagged: category inherits the flag"),
    },
}

recs = []
for _, r in rows.iterrows():
    pid_long = want[r["cancer.id"]]
    for i, c in enumerate(COLS):
        val = r[c]
        sval = "" if pd.isna(val) else str(val)
        note, decision = "", ""
        if r["cancer.id"] in FLAG and c in FLAG[r["cancer.id"]]:
            note, decision = FLAG[r["cancer.id"]][c]
            status = "flagged"
        elif c in ANALYSIS:
            status, decision = "analysis_variable", ANALYSIS[c]
        elif c in TECHNICAL:
            status, decision = "technical", TECHNICAL[c]
        elif c in DESCRIPTIVE:
            status, decision = "descriptive", DESCRIPTIVE[c]
        else:
            status, decision = "descriptive", "as deposited"
        if sval.lower() in ("na", "not recorded", "nan", "") and status not in ("flagged",):
            status = "missing_at_source"
            decision = "missing at source; not imputed"
        recs.append({
            "patient": pid_long,
            "section": r["cancer.id"],
            "field_index": i + 1,
            "field": c.replace("\n", " ").strip(),
            "value_as_deposited": sval,
            "status": status,
            "note": note,
            "handling_in_this_paper": decision,
        })

aud = pd.DataFrame(recs)
assert len(aud) == 50
n_flag = int((aud.status == "flagged").sum())
assert n_flag == 12, n_flag      # 7 in BC_01 + 5 in BC_04
os.makedirs(OUT, exist_ok=True)
aud.to_csv(os.path.join(OUT, "clinical_field_audit.csv"), index=False)

## ------------------------------------------------------------------ summary md
n_an = int((aud.status == "analysis_variable").sum())
n_miss = int((aud.status == "missing_at_source").sum())
lines = [
    "# 临床注释逐行审计：BC_01 与 BC_04",
    "",
    "**目的** 回应审稿意见「缺 BC_01/BC_04 临床字段修订的逐行审计表」。",
    "**来源** `%s`（源系列 2026-10 更正版；本课题未改动该表）。" % SRC,
    "**产物** `clinical_field_audit.csv`（50 行 = 2 例 × 25 字段）、本文件。",
    "**生成** `python scripts/f11_clinical_field_audit.py`（脚本内断言源表值与正文一致）。",
    "",
    "## 结论（三句）",
    "",
    "1. 两例的治疗字段分别记的是肺癌方案：BC_01 新辅助为依托泊苷+卡铂+阿替利珠单抗，",
    "   辅助含芦比替定；BC_04 辅助/转移为厄洛替尼（Tarceva）与奥希替尼（Tagrisso）。",
    "2. 这些字段**未进入任何分析变量**；本文只用到 `Lesion`（溶骨/混合）与",
    "   `Soft tissue extension`（STE 分组），二者在两例中均为「Lytic / No」，与其它 7 例同一口径。",
    "3. 两例确为乳腺来源（谱系审计：上皮 panel 0.97 / 1.51；乳腺 panel 1.69 / 0.52），",
    "   因此判为注释错位而非取样错位；两例在敏感性分析中均已单独处理，结论不变。",
    "",
    "## 被标红的字段（12 行 = BC_01 7 + BC_04 5）",
    "",
    "| 病人 | 字段 | 记录值 | 判读 | 处理 |",
    "|---|---|---|---|---|",
]
FLAG_ROWS = [
    ("BC_01", "新辅助治疗", "Etoposide,carboplatin,atezolizumab",
     "依托泊苷+铂+PD-L1，广泛期小细胞肺癌一线方案", "标为注释错误；不作变量"),
    ("BC_01", "新辅助疗效", "progression", "随被标方案记录", "标为注释错误；不作变量"),
    ("BC_01", "辅助治疗", "Lurbinecttedin, docetaxel（源表拼写如此）",
     "芦比替定为小细胞肺癌二线药；多西他赛在乳腺癌有效 → 混合记录", "标为注释错误；不作变量"),
    ("BC_01", "新辅助类别/亚类", "Chemotherapy + Immunotherapy",
     "由被标药物字段派生", "继承标记"),
    ("BC_01", "辅助类别/亚类", "Chemotherapy / Taxane + DNA-binding",
     "由被标药物字段派生", "继承标记"),
    ("BC_04", "辅助治疗", "Tarceva", "厄洛替尼（EGFR-TKI），非小细胞肺癌", "标为注释错误；不作变量"),
    ("BC_04", "转移治疗", "Tarceva, tagrisso (TKI)", "厄洛替尼 + 奥希替尼（EGFR-TKI），非小细胞肺癌",
     "标为注释错误；不作变量"),
    ("BC_04", "转移疗效", "Progression", "随被标方案记录", "标为注释错误；不作变量"),
    ("BC_04", "辅助类别/亚类", "Targeted therapy / EGFR TKI",
     "由被标药物字段派生", "继承标记"),
]
lines += ["| `%s` | %s | %s | %s | %s |" % r for r in FLAG_ROWS]
lines += [
    "",
    "## 两例其余字段（逐行见 CSV）",
    "",
    "| 字段 | BC_01 | BC_04 | 用途 |",
    "|---|---|---|---|",
    "| 病理亚型 | ER+,Her2- | na（缺失） | 仅描述 |",
    "| 骨部位 | 左胫骨（Metadiaphysis） | 髋臼（Metaphysis） | 仅描述 |",
    "| 病灶类型 | Lytic | Lytic | **分组描述（§2.1）** |",
    "| 软组织延伸 | No | No | **STE 分组（§2.4）** |",
    "| 性别 | 女 | 女 | 仅描述 |",
    "| 切取方式 | Curettage | Reaming | 仅描述 |",
    "| 测序细胞数 | 894 | 2,243 | 仅描述 |",
    "",
    "## 为什么不影响结论",
    "",
    "- 两例的治疗字段本来就不是模型协变量：全部 9 例的 STE 对比只用 `Soft tissue extension`，",
    "  §3.5 的外部队列（GSE20685）也只按年龄校正（其临床表另有右移一列的问题，§2.1 已写）。",
    "- BC_04 已因恶性细胞仅 28 个被排除出全部比较分析（§2.1）；BC_01 是 STE− 组 5 例之一，",
    "  敏感性分析「再剔 BC_01」给出 δ 0.75（0.00–1.00）、p 0.086，正文已写（§3.1 末段）。",
    "- 乳腺来源的转录证据（簇 14 上皮 0.97 / 乳腺 1.69，BC_01 占 97%；簇 17 上皮 1.51 / 乳腺 0.52，",
    "  BC_04 占 100%）来自 `results/f3f4/cluster_lineage_audit.csv`，说明错的是注释不是组织。",
    "",
    "## 统计",
    "",
    "| 类别 | 行数 |",
    "|---|---|",
    "| 分析变量（Lesion / STE） | %d |" % n_an,
    "| 仅描述 | %d |" % int((aud.status == "descriptive").sum()),
    "| 技术字段 | %d |" % int((aud.status == "technical").sum()),
    "| 标为注释错误（含派生） | %d |" % n_flag,
    "| 源缺失（na / not recorded，未插补） | %d |" % n_miss,
    "",
]
with open(os.path.join(OUT, "clinical_field_audit.md"), "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

print("rows", len(aud), "| flagged", n_flag, "| analysis", n_an, "| missing", n_miss)
print(aud.groupby(["patient", "status"]).size().to_string())
print("wrote", os.path.join(OUT, "clinical_field_audit.csv"),
      "and", os.path.join(OUT, "clinical_field_audit.md"))
