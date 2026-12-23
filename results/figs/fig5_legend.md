# Figure 5 — legend

## English caption (submission text)

**Figure 5. External validation in GSE20685 and GSE176078: the invasion/ECM program carries the
outcome association, *MMP14* does not.** GSE20685 contains 327 tumors, 83 deaths, 83
distant metastases, median follow-up 97.2 months, mean age 47.9 ± 10.7 years (median 46),
all pre-trastuzumab CAF/CMF era; in 83 of 327 records the characteristics block is offset
by one slot, parsing by key recovers T/N/M stage and subtype for all 327 patients, and the
two event indicators disagree in 22 patients. (a) Age- and stage-adjusted Cox hazard
ratios per SD for the seven program scores and *MMP14* alone, for OS and MFS; each
estimate comes from a separate marginal model and rows are ordered by OS effect size.
Cells give HR (95% CI) and significance (* p < 0.05; ** p < 0.0031, Bonferroni over the
16 marginal tests). The invasion/ECM program is the third strongest of the seven program
scores at both endpoints (OS 1.29, 1.02–1.63, p = 0.037; MFS 1.26, 1.00–1.60, p = 0.052);
*MMP14* alone (boxed row) is also associated (1.25, 1.02–1.53, p = 0.033 / 1.24,
1.01–1.51, p = 0.039). (b) Age- and stage-adjusted estimates in one combined model
sequence; horizontal rules separate the three blocks. Upper four rows: removing *MMP14*
from the program changes nothing (1.29 versus 1.29), and entering *MMP14* alongside the
*MMP14*-free program leaves its term without effect (1.13, 0.81–1.58; 1.15, 0.83–1.59;
likelihood-ratio p = 0.46 and 0.41). Middle two rows: adding a 15-gene stromal score to
the proliferation-adjusted model attenuates the program estimate at both endpoints
(OS 1.27, 0.92–1.74, p = 0.14; MFS 1.11, 0.81–1.51, p = 0.52; stromal term OS 1.17,
MFS 1.42, p = 0.41 and 0.074). Bottom four rows: within the program, the signal is
carried by the structural/collagen half (OS 1.33, 1.03–1.73, p = 0.032; MFS 1.32,
1.02–1.71, p = 0.035) while the protease half alone is marginal (OS 1.24, 1.00–1.55,
p = 0.054; MFS 1.21, 0.97–1.51, p = 0.087) and falls to 0.99 (0.61–1.59) / 0.90
(0.56–1.44) when entered with the structural half. (c) GSE176078 same-cohort admixture
check. Left: Spearman ρ between *MMP14* and the 29-gene invasion score across 24 bulk
tumors (0.950), after partialling out stromal and immune scores (0.927), and within
malignant epithelium (20 patients, 0.544); the dashed line is the maximum of the
stratified permutation null (0.767). Right: paired *MMP14* expression in normal and
malignant epithelium from 10 tumors; 9 of 10 lie lower, median paired Δ = −0.10
log1p(CP10K) units.

## 中文内部说明

### 数据溯源

| Panel | 源文件 | 说明 |
|---|---|---|
| a | `results/f8/gse20685_clinical.csv` | n=327；`os_event`.sum=83；`mfs_event`.sum=83；`time_m`.median=97.2（该列**已是月**，不要再除 12）；age 47.9±10.7 |
| b | `results/f8/gse20685_survival.csv` | 用 `HR_adj`/`lo_adj`/`hi_adj`/`p_adj`（仅校正年龄），8 个变量 × 2 终点 |
| c | `results/f8/gse20685_loo_stroma.csv` | 模型 `inv_full`、`inv_lo14`、`inv_lo14 + MMP14`（两个系数）；LRT p 取 `gse20685_f8c_report.txt` |
| d | 同上 | `inv_lo14`、`inv_lo14 + prolif`、`inv_lo14 + prolif + stroma` 的 `z_inv_lo14`；r(inv,stroma)=0.583 只在 f8c 报告文本里，未导出成表 |
| e | 同上 | `protease only`、`structural only`、`protease + structural`（两组系数）；r(protease,structural)=0.858 同样只在报告文本里 |

脚本内有断言：n=327、两个终点各 83 事件、两事件列在 22 例上不一致、r(inv,MMP14)=0.777、r(inv,prolif)=−0.080。任一不符立即中止，避免在错版本数据上出图。

### 四个必须交代的口径

1. **panel b 的 8 行是"各自一个模型"的边际关联，不是互相校正后的联合模型。** 只有靠 `incremental.csv` 的 LRT（增殖之外加入侵袭，OS p=0.0045 / MFS p=0.0109）才能说"独立于增殖"。图注已写明 marginal，正文不得把 panel b 读成多变量森林图。
2. **panel a 的 83/83 是巧合，不是同一列。** 22 例不一致已在脚本里断言。2026-12 曾担心这是重复字段，核实后排除。
3. **"分期不可用"是数据缺陷，不是分析选择。** 83/327 条记录从 `subtype` 起字段左移一位（`subtype` 槽里是 0、0.2、…、10.6 这类连续数字）。早期把 stage 放进 Cox 得到 HR 39.36 的无穷大系数，据此写过"校正分期后塌掉"的结论，**该结论已撤回**。全文只用年龄校正，任何一个"分期校正后仍显著"的句子都不能出现。
4. **r(invasion, stroma)=0.583、r(protease, structural)=0.858、r(protease, MMP14)=0.760 三个数只存在于报告文本**，没有 CSV 导出。若审稿人要脚本级复现，应把 f8c 的相关系数也写成表；本图注释里的这两个值属于人工转录，已在脚本顶部以常量 + 注释标明来源。

### 三条红线

- 不得写 "MMP14 is an independent prognostic factor"。panel c 给出的正是反证：程序之外 MMP14 HR 1.03（p=0.87）。**MMP14 与预后相关，但完全可以由所在程序解释**，这句可以写；"独立预后因子"不行。
- 不得用本图给靶点提名提供效力（power）。效应量仅 1.3–1.4 倍/SD，且 MFS 上被间质吸收；本图在论文中的位置是**背景支柱**，不是载荷支柱。
- 不得写 "the cohort validates the target"。本图支持的是"侵袭/基质轴有临床相关性"。这两句话在审稿人眼里差别极大。

### 复现

```bash
python scripts/fig5_draw.py
# → results/figs/fig5.pdf (1 page, 54.4 KB, TrueType embedded, no Type3)
# → results/figs/fig5.png (400 dpi)
# → results/figs/fig5_panel{a..e}.pdf/.png
```

脚本会打印队列计数、两个终点的 adjusted HR，以及联合模型里 MMP14 项的 HR/p，与图注数字逐项对应。

### 待补（若审稿人要求）

- KM 曲线（按侵袭评分三分位）可作附图 S4：本图刻意没画，因为主图的任务是拆解关联而不是展示它；若审稿人要求"给人看的生存曲线"，用 `gse20685_program_scores.csv` + `clinical.csv` 的成本极低。
- 分期校正：需要从 GEO 原始 series matrix 之外重新取临床注（或改从 METABRIC/TCGA 取），本环境不可行，已在 Limitations 写明。
- 间质评分若要更硬，可改用 ESTIMATE/xCell 的基质评分做敏感性分析，替换当前 15 基因自建评分。
