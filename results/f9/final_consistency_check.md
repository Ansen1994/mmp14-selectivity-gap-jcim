# 终稿一致性自查（F9-final）

日期：2026-12-14 ｜ 对象：`md_out/manuscript_v1.md`（792 行 / 7,259 英文词 / 摘要 **248 词** ≤ 250）
方法：不引记忆值。每个数字从 `results/` 用 pandas / R 重算，或从产出报告逐字对照；每条给"结论 ← 图/表 ← 源文件"。图面数字以 `results/figs/*_legend.md` 的 English caption 为准（那 9 段已过一遍数据核对）。

---

## 0. 结论

- **7 处不一致已改**（§3），改后 0 处未解决的数值冲突。
- 6 个红线数字全部复核通过（§1），q 与 p 均并列出现（§2）。
- 表 1、表 2 逐行通过（§4）。
- 剩余空白只有"需用户给的信息"与"需查出版商记录"两类（§6），不影响数值一致性。

---

## 1. 六个红线数字（逐条）

| # | 正文写法 | 重算值 | 源 | 判定 |
|---|---|---|---|---|
| 1 | 负 δ：31 of 37（83.8%），中位 −1.07 | `min_delta` 非空 37、其中 <0 **31** → 31/37 = **83.78%** | `results/f6/selectivity_matrix.csv`；Fig 3c；Table 2 | ✓ **分母是 37**。31/42 = 73.8% 是另一个量，正文没有用错 |
| 2 | tier B δ = 8.11–8.82 | role=B 组 pIC50 min **8.114** / max **8.824** | 同上；Fig 3a | ✓ 不是 9.49 |
| 3 | Phe 189.9 Å³ 比 Leu 166.7 大 **14%** | 189.9/166.7 = 1.139 → +13.9%；Ala 88.6 < 96.8（半 Tyr） | `results/f7/F7b_structure_report.md` | ✓ 未出现 "more than twice" |
| 4 | QC：≥500 UMI、<25% mito、基因 ≥3 细胞 | `nCount_RNA>=500 & percent.mt<25`；`min.cells=3, min.features=200` | `scripts/seurat_lineage.R` L56–57；`scripts/f3_integrate.R` | ✓ |
| 5 | BC_04 肿瘤含量 1.3% | 29/2243 = **1.2929%** | `results/f3f4/logs_f3.log`；`malignant_summary.csv` | ✓（1.2929 → 1.3%） |
| 6 | 4 个结构：5H0U 2.24 / 8H78 2.40 / 4WZV 1.65 / 830C 1.60 | inventory 4 行，全部 motif 叠合到 830C | `results/f7/F7b_structure_inventory.csv` | ✓ 含 8H78（曾经漏过） |

补充核验（同批）：

- 5 个 p<0.05 基因：MMP14 0.0238、VEGFA 0.0397、COL5A1 0.0476、TWIST2 0.0476、CA9 0.0476 → 与 `gene_level_selfcheck.csv` 逐位一致；"4.2 expected by chance" = 84×0.05 ✓
- MMP14 效应量：abs_diff 0.1302（0.0363–0.2132）、Cliff 0.80（0.20–1.00）、p = 0.0238 = 3/126 → "third-smallest of 126" ✓
- 表皮/间质审计：拒 3 簇 = #11 121 + #13 43 + #15 30 = 194；4,833 − 194 = **4,639** ✓
- 产出率：min 1.29%（BC_04）、max 34.04%（BC_02）、median 13.03% ✓
- 克隆层：12 段中 11 段 k=1；BC_03_1 k=2（58/21）、sil **0.1817**、ARI 1.0、η²(inv) **0.0519**（p 0.0519，null p95 0.0523）、η²(emt) 0.6223、osteo 0.2531、hypoxia 0.1469、basal 0.0881 ✓；eta2_MMP14 为空（两克隆 MMP14 均为 0）
- 18 个 S1′ 位点：13 identical / 4 conservative / 1 DIVERGENT（+1 位）✓
- QSAR：R² 0.286 / RMSE 1.011 / MAE 0.763；PLS 0.290 / 1.008 / 0.843；CV 0.586；random split 0.528；EF 2.39 [1.67,3.43] 与 2.88 [1.47,4.53]；适用域 97.2/86.8/86.8 ✓
- 42 分子 / 34 scaffold；21+9+6+5+1 = 42；0 of 42 ✓
- 选择性实测对：**88**（126 − 38 缺失）；缺失 9（MMP2）+12（MMP9）+17（MMP13）= 38；`n_measured_anti` 分布 0:5 / 1:4 / 2:15 / 3:18 → 4+30+54 = 88 ✓

---

## 2. q 与 p 必须并列（正文已满足）

| 层级 | p | q | 位置 |
|---|---|---|---|
| MMP14（基因） | 0.0238（3/126） | **0.5838**（与 4 个基因并列最小） | §3.1、Fig 1e |
| invasion_ecm（程序） | 0.0952 | **0.3332**（与 hypoxia 并列） | §3.1、Fig 1c |
| hypoxia（程序） | 0.0556 | 0.3332 | Fig 1c |

数学边界：1/126 = **0.0079**；84 检验要 q<0.10 需 p ≤ 0.10/84 = **0.00119**；比值 **6.6×**（0.0079/0.00119）——正文"6.6-fold"与"p ≤ 0.0012"一致。

---

## 3. 本轮发现并改掉的 7 处

| # | 位置 | 原文（错） | 问题 | 改为 | 依据 |
|---|---|---|---|---|---|
| 1 | Fig 3b 图注 | "never measured (MMP2 for 33 compounds, MMP9 for 30, MMP13 for 25)" | **极性反了**：33/30/25 是"测过"的化合物数；未测的是 9/12/17 | "9 compounds lack an MMP2 value, 12 an MMP9 value and 17 an MMP13 value" | 42−33/30/25；缺失计数 9/12/17 |
| 2 | §3.1 | "0% (three patients)" | 9 人队列里只有 BC_01、BC_03 是 0%（BC_04、BC_12 也是 0 但已排除） | "0% (BC_01 and BC_03)" | `cell_program_scores.csv` 逐病人百分比 |
| 3 | §3.1 | "with a mean of 5.6%…; BC_02 contributed 13.8%" | 5.6% 是 4,350 细胞的**合并比例**（5.59%），逐病人百分比的算术平均是 7.28%；"contributed" 把病人自身阳性率说成贡献份额 | "pooled mean"; "BC_02 sat at 13.8% and BC_06 at 1.3%" | 同上 |
| 4 | §3.4 | "+19 is Ala258 in MMP14 and MMP2" | MMP2 的 +19 是 **Ala140**，不是 258 | "Ala258 in MMP14, Ala140 in MMP2, Tyr245 in MMP9 and Phe241 in MMP13" | `F7b_pocket_alignment.csv`（MMP2 ALA140） |
| 5 | §3.4 | "The two positions that differ most in character sit at the mouth and the floor" | 唯一 **DIVERGENT** 位点是 +1（Glu→Ala，MMP2），不在口/底；−38 与 +19 都只是 conservative | 先点 divergent +1，再写"改变侧链体积、大体积配体真的会碰到"的两个位点 | `F7b_pocket_conservation.csv`（verdict） |
| 6 | §3.5 | "likelihood-ratio p = 0.0045 for OS and **0.0109** for MFS" | 0.0109 是 OS 的 **log-rank** p（`gse20685_report.txt` 的 `p_lr` 列实为 log-rank，不是 LRT），不是 MFS 的 LRT | "0.0045 for OS and **0.011** for MFS" | R 重拟合：加 invasion 到 proliferation+age 的 LRT OS **p=0.00450**、MFS **p=0.01058** |
| 7 | 参考文献 | §2.7 用 4 个结构却只引 [10–12]，**8H78 无条目** | 文献缺口 | 插 8H78 为 11，830C→12、4WZV→13、Zamyatnin→14、BH→15、Cox→16、Therneau→17；正文 5 处引文同步（[14]→[15]、[10–12]→[10–13]、[13]→[14]、[15,16]→[16,17]、[11,12]→[12,13]） | `F7b_structure_inventory.csv` |

**第 6 条的附带发现（重要）**：`gse20685_f8b_report.txt` 把该模型标为 "inv + prolif + age/**stage**"，但只用年龄（不含 stage）重拟合即逐位复现 p = 0.0045，说明模型实际未用 stage。因此正文"no stage-adjusted estimate is reported anywhere"与该 LRT **不矛盾**；报告里的标签是笔误，不必改正文这一句。

**表述级修改（不计入 7 处）**：
- 摘要首句加 "aggregated to nine patients"（原句易被读成细胞层检验）；为守 250 词同步删 1 词 → **248 词**。
- §2.3 "each **dominated** by a single section（26%）" → "**concentrated** in"（26% 不足以称 dominated；另两个是 100% 和 60%）。
- §3.2 补 "difference of medians；the remaining 10 records name no assay type"（729+59 = 788，另 10 条 A 型；均值差 1.38、中位数差 1.26）。
- `results/figs/fig1_legend.md` 中文"三个 0%"→"两个 0%（BC_01、BC_03）"。

---

## 4. 表 1 / 表 2 逐行

关键两条容易被混用的计数：

- **39,150** = `logs_f3.log` 中 12 个 section 的 `n_cells_total` 之和（12 行、恶性 4,833），即"进对象、未筛恶性"的总数 ✓。`malignant_summary.csv` 的 `cells_QC` 列是 QC 后且 BC_01 空缺，两者**不可混用**（该列合计 34,107，加 BC_01 的 875 = 34,982）。
- **4,350** = `cell_program_scores.csv` 中 patient ∈ 9 人队列的细胞数 ✓（4,639 − BC_04 28 − BC_12 261）。

其余逐行：12/13 病人段、9（4+5）、4,833/4,639、1.3–34.0%（中位 13.0%）、18/15/3、84 基因、327/83/83、97.2 月、1,179/798/721、42/34——全部与源文件一致。

---

## 5. 六个审稿人必问（可直接用于 response letter）

1. **n = 9 的检验力**：设计下限 1/126 = 0.0079；84 基因 q<0.10 需 p ≤ 0.0012，比下限还小 6.6 倍 → 不是 MMP14 失败，是设计不可能。口径：报效应量与 CI，不报"显著"。
2. **GSE20685 分期**：83/327 记录中 `subtype` 之后字段整体右移一列；只用年龄校正；曾有 stage 模型给出 HR 39.36 + infinite coefficient，已撤回。
3. **83/83 巧合**：`event_death` 与 `event_metastasis` 是两个向量，22 例不一致（脚本断言），不是重复列。
4. **bulk 分不清侵袭与间质**：r(inv, stroma) = 0.583；加 15 基因间质分后 MFS HR 1.07（p = 0.66，stromal LRT 0.018）。
5. **克隆层**：11/12 单克隆；唯一可分辨的 BC_03_1 里侵袭 η² = 0.052（p = 0.052，null p95 0.0523）、EMT 0.622 → 侵袭是细胞状态；MMP14 在两克隆均为 0，无法计算（不是"无关联"）。
6. **QSAR 只用于排序**：留出 R² 0.286（bootstrap 0.08–0.44）、144 分子但只有 6 个骨架（最大 37）、CV 0.586 与 random split 0.528 说明随机划分有 0.24–0.30 乐观偏差；EF 2.39 支撑排序，不支撑定量。

另备两条：MMP1 未覆盖（胶原降解论证的最大反靶点）；5 个化合物无 anti-target 数据，且短名单按 MMP14 效力选、天然富集 pan 抑制剂。

---

## 6. 不可核实 / 待补（不阻塞本自查）

- 作者、单位、通讯、CRediT、基金、致谢、仓库 DOI：正文占位。
- 文献 1–4、7–9 的作者与卷页：需出版商记录（DOI/PMID 已给，不得凭记忆填）。
- hashing 9.9–46.8%：来自数据集描述（汇编 §2.2），本课题**无逐样本导出表**；审稿人索要需回原始矩阵重算（`results/` 内 grep 0 命中）。
- §3.2"assay 差异反映底物/酶原活化"是解释性语句，不能引本课题数据，只能引 ChEMBL assay 描述。
- JCIM 图文摘要（TOC）未做。

---

## 7. 复现（本轮两条重算）

选择性审计（Python）：

```python
m = pd.read_csv("results/f6/selectivity_matrix.csv")
d = m.min_delta.dropna()                      # 37
(d < 0).sum(), (d < 0).mean()                 # 31, 0.8378
m[["pIC50_MMP2","pIC50_MMP9","pIC50_MMP13"]].notna().sum().sum()   # 88
m[["pIC50_MMP2","pIC50_MMP9","pIC50_MMP13"]].isna().sum()          # 9, 12, 17
```

Cox / LRT（R）：

```r
library(survival)
sc <- read.csv("results/f8/gse20685_program_scores.csv", check.names=FALSE)
cd <- read.csv("results/f8/gse20685_clinical.csv", check.names=FALSE)
d  <- merge(sc, cd[,c("sample","age_at_diagnosis","time_m","os_event","mfs_event")], by="sample")
for (v in c("invasion_ecm","proliferation","MMP14_expr")) d[[paste0("z_",v)]] <- as.numeric(scale(d[[v]]))
d$z_age <- as.numeric(scale(d$age_at_diagnosis))
# age-adjusted HR: 1.367 (1.073-1.743) p=0.0115 / MFS 1.334 (1.046-1.700) p=0.020
# LRT invasion added to proliferation+age: OS 0.00450, MFS 0.01058
anova(coxph(Surv(time_m, os_event) ~ z_proliferation + z_age, d),
      coxph(Surv(time_m, os_event) ~ z_invasion_ecm + z_proliferation + z_age, d), test="LRT")
```
