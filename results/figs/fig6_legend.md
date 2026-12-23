# Figure 6 — legend

## English caption (submission text)

**Figure 6. Synthesis: how far *MMP14* sits from a target claim, and what would be
needed.** (a) Quadrant map of expression evidence in malignant cells (Cliff's δ) against chemical
selectivity (compounds clearing a 10-fold window over every measured anti-target). *MMP14*
occupies the lower-right cell (Cliff's δ = +0.80; 0 of 42); dashed lines mark this study's
decision thresholds (Cliff's δ ≥ 0.5, at least one compound), not literature cutoffs. The
annotation "0.60 myeloid-adj." gives the same patient-level contrast residualized on the
sample's 17-gene myeloid module score (Cliff's δ = +0.60, 20,000-draw permutation
p = 0.047). The cell is
the only one occupied because the selectivity audit was run for *MMP14* alone. (b) The six
candidates (*MMP14*, *MMP13*, *MMP9*, *PLAUR*, *CTSB*, *CTSS*) across four auditable
dimensions — STE enrichment (Cliff's δ), ChEMBL IC50 record count, PDB entries with a
drug-like ligand, and PubMed bone-metastasis paper count (search strings and date in
Section 2.11) — with raw values printed; color encodes rank
within a row, because the dimensions are not on a common scale. (c) The minimum dataset a
target claim would require and the status of each item: no selective compound, no
cell-based potency, no in vivo work, no gene-level clinical association; only the genetic
dependency test is feasible within the declared assay capability. Symbols: ✓ present,
○ feasible within the declared assay capability, ✗ absent.

## 中文内部说明

### 数据溯源

| Panel | 源文件 | 说明 |
|---|---|---|
| a | `results/f5/target_gene_stats.csv`（`cliff_raw`）、`results/f6/selectivity_matrix.csv` | x = MMP14 `cliff_raw` = 0.80（脚本断言等于 0.8）；y = `selectivity == "MMP14 >10x (all)"` 计数 = 0（断言） |
| b | `results/f5/druggability.csv` + `druggability_extra.csv`、`target_gene_stats.csv`、`literature_crowding.csv` | 四行：`cliff_raw` / `n_IC50` / `n_pdb_druglike_ligand` / `bone_mets`；每行按行内极差归一化取色，格内打印原值 |
| c | 本文结论汇总 | 四条 ✗ 分别指向 `results/f6`、`results/f8`、湿实验范围、动物实验范围；○ 对应可执行的 siMMP14 + rescue |

**MMP14 与 MMP13 不在 `literature_crowding.csv` 里**（该表 15 个基因不含这两个），脚本用 `CROWD_MISSING = {"MMP14": 3, "MMP13": 27}` 人工补齐，来源是 `results/f5/F5_target_decision.md` 第 5 节与第 113 行（MMP14 172/3/4）。这是全图唯一一处非 CSV 取数，已在脚本注释中标明；若审稿人要脚本级复现，应把这两个基因补进 crowding 表后重跑。

### 五个必须交代的口径

1. **panel a 的象限阈值是本文的判定线，不是文献阈值。** δ ≥ 0.5、至少 1 个化合物。图注已写明，正文不得写成 "predefined literature cutoff"。
2. **panel a 只有一个点，这是结论不是缺陷。** 选择性审查只对 MMP14 做过（42 个分子全部来自 MMP14 的 ChEMBL 集）。把另外五个候选画进来必须给它们编一个 y 坐标，那是造假。图注已正面说明这一点。
3. **MMP13 的 δ 与 MMP14 完全相同（都是 0.80）。** 所以 panel a 的横轴不能支持"MMP14 表型关联最强"这个说法——`F5_target_decision.md` 原文用的是"唯一在两种口径（含去髓系）下都显著"。正文若要写"最强"，必须写成"在去髓系混杂口径下仍显著"，不能写"δ 最大"。
4. **panel b 的颜色是行内秩，不是跨维度综合评分。** 四个维度量纲不同（δ、记录数、结构数、论文数），共用色标会暗示一个不存在的比较。图注已写明。任何"MMP14 综合排名第几"的表述都不允许出现。
5. **0 个共晶（`n_pdb_druglike_ligand = 0`）是图 4 用 MMP13/MMP9 实测结构的原因**，不是图 4 的替代。两图要能互相解释：本图说"没有自己的结构"，图 4 说"用同族实测结构说明口袋差异"。

### 三条红线

- 不得写 "MMP14 is the most promising / optimal target"。MMP13 在同口径下 δ 相同，且另外五个候选**从未做过选择性审查**——没有比较就没有排序。可以说的是"MMP14 是唯一同时满足化学数据量、文献空白、机制具体性三条保留理由的候选"，并把这三条明确标为**选择理由**而非比较证据。
- 不得把 panel b 读成"MMP14 各方面都最差"。它 IC50 记录 1,179 条（第三多）、结构覆盖 0（最少）——这些是**特征**，不是优劣评分。
- 不得把 panel c 的四条 ✗ 说成"未来工作会补上"。本文的贡献是量化缺口；四条里只有遗传学敲低在能力范围内，其余三项（选择性分子、细胞活性、体内）不在声明范围内，正文必须写在 Limitations 而不是 Future work 的许诺里。

### 复现

```bash
python scripts/fig6_draw.py
# → results/figs/fig6.pdf (1 page, 48.5 KB, TrueType embedded, no Type3)
# → results/figs/fig6.png (400 dpi)
# → results/figs/fig6_panel{a..c}.pdf/.png
```

脚本打印六基因的 δ、ChEMBL 记录数、含 drug-like 配体的结构数、骨转移文献数，与图注表格逐项对应；并断言 `cliff_raw(MMP14)=0.8`、`0 of 42`，任一不成立立即中止。

### 待补（若审稿人要求）

- 把 MMP14/MMP13 补进 `literature_crowding.csv`，消除唯一的人工取数点。
- 若日后对 2–3 个候选做了同样的 10 倍窗口审查（如 CTSB/CTSS 的 cathepsin 家族反靶点），panel a 就能从"一个点"变成真正的二维比较——这是本图最容易被要求补的一项，成本是 ChEMBL 活性数据 + 一轮矩阵计算，不需要湿实验。
- panel c 第 3 项若在本轮湿实验完成，可把 ○ 改为 ✓，是本图唯一会随本文实验进展变化的格子。
