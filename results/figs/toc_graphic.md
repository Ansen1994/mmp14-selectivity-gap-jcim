# TOC / 图文摘要（ACS · JCIM）

**生成时间**：2026-12-14 23:05 ｜ **脚本**：`scripts/toc_graphic.py` ｜ **状态**：已完成，待作者信息补齐后可原样提交

---

## 1. 规格核对（为什么是 3.25 × 1.75 in）

ACS《TOC/Abstract Graphics Guidelines》2024-02-28 修订版与 JCIM 老页面给的是两套数：

| 来源 | 宽 | 高 |
|---|---|---|
| ACS 2024-02-28 | ≤ 3.25 in | ≤ 1.75 in |
| JCIM 稿件模板页（旧） | ≤ 3.5 in | ≤ 1.375 in |

两套上限取交集 → **3.25 × 1.75 in**（8.26 × 4.45 cm），两边都满足。交接卡原写的 3.5 × 2.5 in 高度超限，已订正。

其余：无衬线（Arial，与 Helvetica 同度量）、字号 **6–6.8 pt（无小于 6 pt）**、TIFF **300 dpi** RGB / EPS 字体内嵌、正文仅短标签（ACS 明确反对长句）。

## 2. 图里说的话

一句话：**靶点有表达证据，工具没有选择性窗口。**

| 区域 | 元素 | 数值 | 出处 |
|---|---|---|---|
| 左 | STE+ 均值 | 0.145 | `results/f9/gene_level_selfcheck.csv` MMP14 行 `mean_yes` |
| 左 | STE− 均值 | 0.015 | 同上 `mean_no` |
| 左 | 样本量 4 / 5 | n_yes / n_no | 同上 |
| 左 | δ = 0.80 | Cliff's δ | 同上 `cliff`（p = 0.0238，图内未标） |
| 右 | 42 个分子、37 个有实测 δ | 5 未测 | `results/f6/selectivity_matrix.csv` |
| 右 | 最高 δ = +0.59，唯一 3–10× 分子 | 1 | 同上 `min_delta`（CHEMBL16520） |
| 右 | ≥10× 区间为空 | **0** | 同上，(min_delta ≥ 1.0).sum() = 0 |

阈值换算：δ 为 pIC50(MMP14) − pIC50(反靶点)，故 3× = log10 3 = 0.477、10× = 1.0。图内灰实线 = δ 0（"equal"）、灰点线 = 3×、红虚线 = 10×。

## 3. 脚本内的断言（任一失败即报错，防手抄）

```
len(SEL) == 42
分档计数 == {anti-target >10x:21, 3-10x:9, non-selective:6, 未测:5, MMP14 3-10x:1, MMP14 >10x:0}
d.notna().sum() == 37 ; (d >= 1.0).sum() == 0 ; (d >= 0.477).sum() == 1 ; d.max() == 0.59
mean_yes == 0.1452 ; mean_no == 0.0149 ; cliff == 0.80 ; p_exact == 0.0238 ; (n_yes, n_no) == (4, 5)
输出尺寸 == 975 × 525 px（3.25 × 1.75 in @ 300 dpi）
```

## 4. 产物

| 文件 | 用途 |
|---|---|
| `results/figs/toc_graphic.tiff` | 300 dpi RGB，LZW 压缩 —— 首选上传件 |
| `results/figs/toc_graphic.eps` | 矢量，Type 42 字体内嵌 —— 备选 |
| `results/figs/toc_graphic.pdf` | 矢量，页面尺寸恰为 234 × 126 pt（= 3.25 × 1.75 in） |
| `results/figs/toc_graphic.png` | 975 × 525 px，仅用于预览/网页 |
| `results/figs/toc_graphic_page.pdf` | 单页 Letter：`For Table of Contents Only` + 标题 + 作者行 + 图 —— 若期刊要求"放在稿件最后一页"，直接把这一页并到正文 PDF 末尾 |

作者行现为 `[AUTHOR LIST TO BE COMPLETED]`，与正文第 5 行占位同一口径；补齐作者后重跑脚本即更新。

## 5. 复现

```bash
python scripts/toc_graphic.py
```

约 3 秒，只读两张表，不写任何中间数据。

## 6. 与红线的衔接（重要）

红线⑧要求「0 of 42」不得单独出现，必须同句给出全库口径（4/567，且全部 pIC50 < 6.8、无细胞效力）。

图内已用两处限定把分母钉死在短名单上：右区标题 **"42 shortlisted inhibitors"**、带内 **"0" + "of 42"**。但图没有、也不该有空间写全库数字。因此：

- **cover letter 必须写一句**：全库 567 个 MMP14 记录中过 10× 窗的 4 个，pIC50 均 < 6.8 且无细胞效力数据；短名单内 0 个过窗。
- 正文 §3.4 已有该句（P0-1 家族审计段），审稿人追问时指过去即可。
- 图内不出现任何"无选择性抑制剂存在"的表述——它只说明**这批 42 个**里没有。

## 7. 还没做的

- 作者/单位补齐后需重跑一次（只影响单页 PDF 的作者行）。
- 若期刊要求图像单独上传，`.tiff` 即终点；若要求并入稿末，用 `toc_graphic_page.pdf` 合并，正文 PDF 会由 26 页变 27 页（**未擅自改动**）。
