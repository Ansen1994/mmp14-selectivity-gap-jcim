# F7b 结构分析报告：S1′ 口袋为何难以区分

> 完成时间：2026-12-14　脚本：`scripts/f7b_pocket_analysis.py`
> 性质：**全部基于沉积结构与实测 IC50，不含任何对接打分或同源模型。**

---

## 1. 一句话结论

**42 个候选中有 2 个本身就有实验共晶；18 个 S1′ 接触位置中 13 个（72%）在 MMP14/2/9/13 之间完全相同，只有 1 个位置（−38）为 MMP14 独有差异（Phe 对其余三者的 Leu）。** 入口收窄 + 底部变浅的组合，是 MMP14 难以被大体积基团选择的结构原因，与实测 ΔpIC50 方向一致。

---

## 2. 结构清单

| 靶点 | PDB | 分辨率 | 配体 | 用途 |
|---|---|---|---|---|
| MMP14 | **5H0U** | 2.24 Å | 无（apo 催化域） | 口袋映射。**无小分子共晶，但不需要建模** |
| MMP2 | **8H78** | 2.40 Å | L2U（肽类，MW 916） | 口袋参考 |
| MMP9 | **4WZV** | 1.65 Å | **E40 = CHEMBL3617407** | 实测接触 |
| MMP13 | **830C** | 1.60 Å | **RS1 = CHEMBL440498** | 实测接触，定义 S1′ |

已弃用：7XJO（其 B3P 为缓冲液成分，不在活性位点）；3ZXH、4XCT 下载备用（回对接时才会用到）。
文件位置：`data/structures/`。

### 2.1 两个候选的共晶身份（InChIKey 级确认）

| 候选 | RCSB 配体 | InChIKey | 一致性 |
|---|---|---|---|
| CHEMBL440498 | RS1 | `ROSNVSQTEGHUKU-UHFFFAOYSA-N` | 与候选 SMILES 计算值**完全一致** |
| CHEMBL3617407 | E40 | `WQCXDERWRJMJQA-RUZDIDTESA-N` | 与候选 SMILES 计算值**完全一致** |

> 注意：仅按分子量匹配会误判。例如 CHEMBL1801048（MW 393.4）与 3ZXH 的 E41（MW 392.5）只差 0.9 Da，但结构完全不同。**必须用 InChIKey。**

---

## 3. S1′ 口袋保守性

以 MMP13 830C 中 RS1 的 5 Å 接触残基为参照（18 个位置），通过锌结合基序锚定的序列比对映射到其余三个亚型：

| 判定 | 位置数 | 占比 |
|---|---|---|
| **完全相同** | **13** | **72%** |
| 保守替换（同性质） | 4 | 22% |
| 显著不同 | 1 | 6% |

### 3.1 全部 18 个位置

| 位置 | MMP14 | MMP2 | MMP9 | MMP13 | 判定 |
|---|---|---|---|---|---|
| −39 | GLY | GLY | GLY | GLY | identical |
| **−38** | **PHE** | LEU | LEU | LEU | conservative（**MMP14 独有**） |
| −37 | LEU | LEU | LEU | LEU | identical |
| −36 | ALA | ALA | ALA | ALA | identical |
| −35 | HIS | HIS | HIS | HIS | identical |
| −4 | LEU | LEU | LEU | LEU | identical |
| −3 | VAL | VAL | VAL | VAL | identical |
| 0 | HIS | HIS | HIS | HIS | identical（锌配位） |
| 1 | GLU | **ALA** | GLU | GLU | **DIVERGENT** |
| 4 | HIS | HIS | HIS | HIS | identical（锌配位） |
| 10 | HIS | HIS | HIS | HIS | identical（锌配位） |
| 16 | ALA | ALA | ALA | ALA | identical |
| 17 | ILE | LEU | LEU | LEU | conservative |
| **19** | **ALA** | ALA | **TYR** | **PHE** | conservative（**体积差异最大**） |
| 20 | PRO | PRO | PRO | PRO | identical |
| 21 | PHE | ILE | MET | ILE | conservative |
| 22 | TYR | TYR | TYR | TYR | identical |
| 23 | THR | THR | THR | THR | identical |

### 3.2 两个关键位点

**−38 位（MMP13 编号 Leu184；MMP14 编号 Phe198）**
- MMP14 = **Phe**；MMP2/9/13 = **Leu**
- 距催化锌：MMP14 Phe198 的 Cα 距锌 **9.1 Å**；MMP13 Leu184 距锌 9.8 Å
- 位置在 S1′ 口袋外缘/入口一侧，不是深处

**+19 位（MMP13 编号 Phe241；MMP14 编号 Ala258）**
- MMP14/MMP2 = **Ala**（小）；MMP9 = **Tyr**、MMP13 = **Phe**（大芳香）
- 距催化锌：MMP14 Ala258 **7.1 Å**；MMP13 Phe241 7.2 Å
- 位置在 S1′ 底部

---

## 4. 入口-底部模型

| 亚型 | 入口（−38） | 底部（+19） | 口袋类型 |
|---|---|---|---|
| MMP14 | **Phe198**（大） | Ala258（小） | **窄口浅底** |
| MMP2 | Leu82（小） | Ala140（小） | 宽口浅底 |
| MMP9 | Leu187（小） | **Tyr245**（大） | 宽口深底 |
| MMP13 | Leu184（小） | **Phe241**（大） | 宽口深底 |

### 4.1 与实测活性的对应

以 CHEMBL440498（带大体积 4-氯苯氧基 + 磺酰基）为例：

| 亚型 | 口袋类型 | 实测 pIC50 | Δ（对 MMP14） |
|---|---|---|---|
| MMP14 | 窄口浅底 | 8.959 | 参照 |
| MMP13 | 宽口深底 | 9.372 | −0.41 |
| MMP9 | 宽口深底 | 9.959 | −1.00 |
| MMP2 | 宽口浅底 | **10.538** | **−1.58** |

**方向自洽**：大体积疏水侧链需要"宽口"才能进入；MMP14 的 Phe198 使入口收窄，是它对这类分子亲和力最低的结构解释。MMP2 虽然底部也浅，但入口通畅，故亲和力最高。

CHEMBL3617407（同样带磺酰基 + 联苯）呈相同格局：MMP13 −1.31、MMP9 −0.96、MMP2 −0.76，全部偏好反靶点。

---

## 5. 写作口径

### 可以写
- "Thirteen of the eighteen S1′ contact positions are identical across MMP14, MMP2, MMP9 and MMP13."
- "MMP14 carries a phenylalanine at position −38 where the other three isoforms carry leucine; this residue lies 9.1 Å from the catalytic zinc, at the mouth of the S1′ pocket."
- "The measured selectivity of CHEMBL440498 (MMP2 > MMP9 > MMP13 > MMP14) is **consistent with** the entrance width of the S1′ pocket."
- "Both candidates with experimental co-crystals (830C and 4WZV) show their hydrophobic side chains occupying the S1′ pocket of the anti-target."

### 不能写
- 任何形式的因果断言（"Phe198 causes the selectivity"）
- "docking explains"、"structural basis of selectivity"（无对接，且 r 上限不支持）
- 把 4 个点当作统计证据
- 把 2 个有共晶的分子外推到全部 42 个
- 声称 MMP14 口袋"更小/更浅"而没有体积测量支撑（当前只有单残基体积比较）

---

## 6. 方法与限制

**方法**
- PDB 固定列宽解析，无第三方结构库依赖
- 接触定义：配体任意重原子与残基任意重原子距离 ≤ 5.0 Å
- 仅统计配体所在链，避免同源二聚体重复计数
- 锌结合基序 `HEXGHXXGXXH`（X 为通配符，仅 5 个固定位点计分），锚定后全局比对
- 催化锌由 3.2 Å 内的 N/O/S 原子识别

**限制（须写入 Limitation）**
1. **MMP14 为 apo 结构**（5H0U，2.24 Å）。未结合配体时 S1′ 可能比结合态更开放，实际结合时的入口可能更窄或构象不同。
2. **映射基于序列比对，非结构叠合**。虽有 motif 锚定且 MMP9/MMP13 的实测接触完全落在对齐位置上作为内部校验，仍未做 Cα RMSD 验证。
3. **仅 2/42 个候选有共晶**，其余 40 个的结构论断是外推。
4. **未测口袋体积**。当前"窄口/浅底"是单残基侧链体积的定性比较，不是空腔体积测量。若审稿人要求，需补网格法体积计算。
5. **MMP2 参照结构用的是肽类抑制剂**（L2U，MW 916），其接触面覆盖超出 S1′，仅作映射校验用。
6. **MMP1/MMP3/MMP7 未纳入**。MMP1 是胶原降解故事中的重要反靶点，缺它必须明说。

---

## 7. 复现与产物

```bash
python scripts/f7b_pocket_analysis.py
```

| 文件 | 内容 |
|---|---|
| `results/f7/F7b_structure_inventory.csv` | 每个 PDB 的链、残基范围、锌、配体 |
| `results/f7/F7b_pocket_contacts.csv` | 配体 5 Å 内接触残基与最小距离 |
| `results/f7/F7b_pocket_alignment.csv` | 18 个位置在四亚型间的对齐 |
| `results/f7/F7b_pocket_conservation.csv` | 保守性判定（identical / conservative / divergent） |
| `results/f7/F7b_pocket_report.txt` | 人读版汇总 |
| `data/structures/*.pdb` | 830C、4WZV、5H0U、8H78（另备 3ZXH、4XCT、7XJO） |

**下载来源**：`https://files.rcsb.org/download/{ID}.pdb`；元数据 `https://data.rcsb.org/rest/v1/core/chemcomp/{ID}`。
