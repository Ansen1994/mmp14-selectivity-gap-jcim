# Figure 2 — legend

## English caption (submission text)

**Figure 2. The chemical evidence base, and where the QSAR model stops being useful.**
(a) Curation of the ChEMBL *MMP14* IC50 set: 1,179 records, 32 in non-nM units and 349
censored, leaving 798 exact values that collapse to 721 unique molecules; bar lengths are
to scale and grey hatched segments mark records removed at each step. (b) Distribution
of the 798 exact measurements by assay type; biochemical assays (n = 729) sit 1.26 log
units above functional/cellular assays (n = 59). (c) Scaffold size distribution on
log–log axes; the 577 training molecules span 315 Murcko scaffolds (72% singletons) and
the 144 held-out molecules span six scaffolds, the largest contributing 37. (d) Model
performance; points are R² and bars are 95% bootstrap intervals (2,000 resamples) for the
two held-out scaffold-split models or ±1 SD for the five-fold GroupKFold. Entries are, from
top: RandomForest and PLS scaffold-split held-out, a Ridge baseline on descriptors (0.305),
RandomForest five-fold GroupKFold, RandomForest five-fold CV on training, and a random
80/20 split. (e) Applicability domain of the 144 held-out molecules: nearest-
neighbor Morgan similarity against descriptor-space D² on a
log scale, with the cutoffs used here (Tanimoto > 0.35, D² ≤ 425.5). Of the 144, 140
(97.2%) pass the similarity criterion and 125 (86.8%) pass the D² criterion; 125 pass both,
because the similarity arm rejects no molecule that the D² arm keeps. (f) Predicted versus measured
pIC50 for the held-out molecules, colored by domain membership; the dashed line is
identity. (g) Held-out calibration: mean measured pIC50 (±95% CI) against mean predicted
pIC50 in six equal-count bins for RandomForest and PLS; lines are the fitted calibration
slopes (RF 0.90, 95% CI 0.64–1.15; PLS 0.80, 0.63–0.98) and the diagonal is identity.
(h) Y-randomization: held-out R² after 100 RandomForest and 200 PLS permutations of the
response; vertical lines mark the observed R² (0.286 and 0.290).

## 中文内部说明

### 数据溯源

| Panel | 源文件 | 说明 |
|---|---|---|
| a | `results/f6/curation_report.txt` | 各步计数；1147 = 1179 − 32，798 = 1147 − 349，721 = 798 − 77（去重） |
| b | `results/f6/chembl_CHEMBL3869_activities.csv` | 798 条 `standard_relation == "="` 且单位为 nM 的记录；`assay_type` B/F/A |
| c | `results/f6/scaffold_split.csv` | 321 个骨架；train 315 / test 6 |
| d | `results/f6/qsar_test_predictions.csv` + `qsar_report.txt` | R² 与 bootstrap CI 由逐分子预测重算；CV 与随机划分从报告解析 |
| e | `results/f6/qsar_applicability_fixed.csv` | 只用 `group` 以 `test` 开头的 144 行 |
| f | `results/f6/qsar_test_predictions.csv` | `pIC50_obs` vs `pIC50_RF`，按 `in_domain` 着色 |

### 四个必须交代的口径

1. **panel c 暴露了一个此前未记录的事实：test 集只有 6 个骨架。** 144 个分子里最大一个骨架占 37 个（25.7%），且没有一个单例骨架。这意味着 R² 的 bootstrap 区间（panel d）虽然按分子重采样，但**有效独立样本量远小于 144**，真实不确定性比 [0.08, 0.44] 更宽。这一条必须写进 Limitation。
2. **panel b 没有年份维度。** 图骨架 v2 原写"按 assay 类型与文献年份分层"，但年份在 ChEMBL document 表里，本地没有缓存（只有 `document_chembl_id`）。本图只做 assay 类型分层，年份异质性在图注中声明为未评估。
3. **panel e 的 86.8% 不是"化学多样性"陈述。** 相似度判据在留出集上零增量（见 `F6_applicability_report.md` 交叉表：相似度过/leverage 不过 15 个，反过来 0 个）。
4. **panel d 的 CV 与随机划分没有置信区间**，因为盘上没有它们的逐分子预测输出。只有 held-out 两条有 CI。不要给这两条画假的误差棒。

### 三条红线

- 不得写 "R² = 0.29 indicates good predictive power"。0.29 的区间下限是 0.08，只能支撑"弱排序"。
- 不得把 panel e 的 86.8% 单独引用而不带"leverage 主导"的限定。
- 不得用 panel b 的 B/F 差异论证"细胞活性更低所以靶点不可成药"——n(F) = 59 且来自不同实验室，这个差值只说明**不能合并**，不说明生物学。

### 复现

```bash
python scripts/fig2_draw.py
# → results/figs/fig2.pdf (1 page, 72.5 KB, TrueType embedded)
# → results/figs/fig2.png (400 dpi)
# → results/figs/fig2_panel{a..f}.pdf/.png
```

### 待补（若审稿人要求）

- ChEMBL document 年份（需调 `document_chembl_id` → `document_year`），可补 panel b 的第二个分层维度。
- test 集 6 个骨架的具体结构式（附图 S3 可放）。
- 按骨架分组的交叉验证（GroupKFold）作为 panel d 的补充，可回答"144 个分子实际只有 6 个独立单元"带来的乐观偏差。
