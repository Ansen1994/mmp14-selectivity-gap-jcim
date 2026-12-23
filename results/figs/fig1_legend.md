# Figure 1 — legend

## English caption (submission text)

**Figure 1. The clinical anchor, and how little the cohort can support.** (a) Cohort
construction: 13 sections from 12 patients reduced to nine patients after excluding BC_04
(138 epithelial cells, 28 of them malignant) and BC_07 (no epithelial cells), merging the two BC_08
sections, and dropping BC_12 (no STE record). With four STE+ and five STE− patients there
are C(9,4) = 126 possible assignments, so the smallest attainable exact p is 1/126 =
0.0079 before multiplicity correction. The cell-count cascade is 39,150 cells → 4,833
malignant → 4,639 after audit → 4,350 in the nine-patient test set. (b) Per-patient mean *MMP14* expression in
malignant cells (mean log1p(CP10K)); each point is one patient (x axis is patient number)
and marker area is proportional to the number of malignant cells scored. Open circles mark
the two patients excluded from the STE comparison — BC_04 (28 malignant cells) and BC_12
(261 cells); BC_07 is absent from the axis because it was excluded at the per-sample
epithelial check. The dashed line is the mean over the nine-patient analysis cohort
(0.073), not over all eleven plotted patients. (c) Cliff's δ for seven
transcriptional programs, STE+ versus STE−, with 95% bootstrap confidence intervals
(patient-level resampling, 5,000 draws). Exact permutation p and Benjamini–Hochberg q are
printed to the right of each row; no program reaches q < 0.10. (d) The same two effect
sizes for *MMP14* alone: absolute difference 0.130 (95% CI 0.036–0.213) and Cliff's δ 0.80
(0.20–1.00). (e) All 84 program genes ranked by q; the minimum q is 0.5838 (*MMP14*, tied
across eight genes) and no gene falls below the 0.10 line.

## 中文内部说明

### 数据溯源

| Panel | 源文件 | 关键字段 |
|---|---|---|
| a | `results/f3f4/malignant_summary.csv` | 13 行（BC_08 有两个切片）；`STE`、`evaluable`、`note` |
| b | `results/f9/cell_program_scores.csv` | 4,639 细胞 × 11 病人；`patient`、`MMP14`（0/1） |
| c | `results/f9/program_level_selfcheck.csv` | `cliff`、`cliff_lo/hi`、`p_exact`、`p_bh` |
| d | `results/f9/gene_level_selfcheck.csv` | MMP14 行：`abs_diff`、`cliff` 及各自 CI |
| e | 同上，84 行 | `p_bh` 排序 |

### 三个必须对齐的口径

1. **9 个病人 vs 11 个病人**。`cell_program_scores.csv` 里有 11 个病人、4,639 个细胞；程序层检验用的是 9 个病人、4,350 个细胞。差在 BC_04（上皮 <200，F4 起就排除）和 BC_12（无 STE 记录）。panel b 画 11 个（把 2 个排除者画成空心以示诚实），panel c 的 n 是 9。**两者不能混引**。
2. **4,639 与 4,350 不能互换**。前者是全部打分细胞，后者是分析队列细胞。panel a 的漏斗终点必须用 4,350。
3. **panel b 的虚线是 9 人均值 5.6%**，不是 11 人均值 5.2%。

### 三条红线（写作时不得越界）

- 不得写 "MMP14 is upregulated in STE+ tumours"。可以写 "MMP14 ranked first by BH q among 84 programme genes, but no gene survived multiplicity control (minimum q = 0.5838)"。
- 不得把 q = 0.5838 表述为"接近显著"或"趋势"。它就是不显著，且 126 种排列的下限决定了在 n=9 时几乎不可能显著。
- 不得用 panel b 的均值差替代逐病人数据。4 vs 5 的分组里，STE+ 有 BC_11（26.2%）和 BC_02（13.8%），也有 BC_06（1.3%）；STE− 有 BC_08（5.1%），也有两个 0%（BC_01、BC_03）。分布是重叠的。

### 复现

```bash
python scripts/fig1_draw.py
# → results/figs/fig1.pdf (1 page, 56.7 KB, TrueType embedded)
# → results/figs/fig1.png (400 dpi)
# → results/figs/fig1_panel{a..e}.pdf/.png
```

### 待补（若审稿人要求）

- 病人级临床注释（分级、治疗史、随访）目前不在图上；panel a 只给了 STE 状态。
- BC_01 与 BC_11 的 `note` 标注"旧版本无 type 列，上皮/基质无法拆分"，其恶性细胞判定精度低于其余样本。这一点应在 Methods 里写明，而不是藏在 CSV 里。
