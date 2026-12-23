# Figure 4 legend

**Figure 4. The S1′ pocket is conserved across the MMP family, and both candidates with
experimental co-crystals occupy it in their anti-target.** (a) Catalytic domain of *MMP13*
(PDB 830C, 1.60 Å) with the 18 S1′ contact positions (Cα spheres) and the bound ligand RS1. (b)
Residues at the 18 positions across *MMP14*, *MMP2*, *MMP9* and *MMP13*, aligned on the
zinc-binding motif; 14 of 18 are identical and four are same-class substitutions (all four
uncharged C/H-rich side chains), with no divergent position. The lollipop shows the
cross-isoform side-chain volume difference ((max − min)/min, %) at each position; the
four substitutions are labelled with their residues and only offset +19 (†) exceeds the
50% criterion (dashed line; Ala in *MMP14*/*MMP2* vs Tyr/Phe in *MMP9*/*MMP13*, +118%),
while the other three differ by at most 17%. All 18 offsets are labelled on the x axis,
open diamonds mark the three Zn²⁺-coordinating histidines (offsets 0, +4, +10), and the
complete alignment is reproduced in Supplementary Table S4. Wild-type residues are used; the E404A
construct 8H78 is shown as Glu404. (c)
CHEMBL440498 (= RS1) bound in *MMP13* (830C, 1.60 Å). (d) CHEMBL3617407 (= E40) bound in
*MMP9* (4WZV, 1.65 Å); dashed lines connect ligand atoms to protein atoms within 5 Å. No
docked pose, homology model or predicted complex is shown. (e) S1′ pocket geometry for the
four deposited structures: voxel volume within 4 Å of the 18 contact residues (4 Å shell,
1.4 Å probe) against bottleneck radius, the largest probe radius at which the pocket
remains open to bulk. Values are *MMP14* 806 Å³, 2.2 Å (5H0U); *MMP2* 712 Å³, 2.8 Å
(8H78); *MMP9* 824 Å³, 2.7 Å (4WZV); *MMP13* 812 Å³, 2.5 Å (830C). Open symbol: 5H0U
(ligand-free); filled: holo complexes.

---

## 制图与口径说明（内部用，不入正文）

**数据溯源**

| Panel | 结构 / 数据 | 文件 |
|---|---|---|
| a, c | PDB 830C（MMP13 + RS1） | `data/structures/830C.pdb` |
| d | PDB 4WZV（MMP9 + E40） | `data/structures/4WZV.pdb` |
| b | 序列比对映射（野生型校正） | `results/f7/F7b_pocket_alignment.csv`、`F7b_pocket_conservation_wildtype.csv`（`scripts/f7c_wildtype_conservation.py`） |
| e | 侧链体积 + 实测 IC50 | `selectivity_matrix.csv` |

**共晶身份**：CHEMBL440498 = RS1（InChIKey `ROSNVSQTEGHUKU-UHFFFAOYSA-N`）、CHEMBL3617407 = E40（InChIKey `WQCXDERWRJMJQA-RUZDIDTESA-N`），均由候选 SMILES 计算的 InChIKey 与 RCSB 记录逐一比对确认。**不得用分子量替代此校验**。

**接触定义**：配体任意重原子与残基任意重原子距离 ≤ 5.0 Å；仅统计配体所在链。

**保守性判定**：完全同残基 = identical；同化学性质 = conservative；其余 = divergent。四亚型中 **14 identical / 4 conservative / 0 divergent**（野生型序列口径）。**8H78 为 ΔFnII 设计构建体 + E404A 催化失活替换**（8H78 Ala122 ↔ UniProt P08253 Glu404；SEQRES 121–125 HAFGH vs 野生型 HEFGH），其沉积丙氨酸不得计入亚型自然分歧。原沉积结构表 `F7b_pocket_conservation.csv`（13/4/1）保留不改，仅作记录。

**侧链体积**：Zamyatnin (1972) 值。ALA 88.6、LEU 166.7、PHE 189.9、TYR 193.6 Å³。

**三条红线**
1. 图中不得出现 "docking"、"predicted pose"、"homology model" 字样——本图无任何预测成分。
2. 正文动词限于 indicate / are consistent with；不得写 "Phe198 causes the selectivity"。
3. 不得把 (e) 写成相关性分析（n = 4 亚型，未做统计检验）。

**待补（若审稿人要求）**
- 结构叠合验证（当前 S1′ 位置映射基于 motif 锚定的序列比对，非 Cα RMSD 叠合）。
- 口袋空腔体积的网格法测量（当前仅单残基侧链体积比较）。

---

## 出图命令

```bash
python scripts/fig4_draw.py
```

输出：`results/figs/fig4.pdf`（矢量，字体已嵌入）+ `fig4.png`（400 dpi）+ 5 个单 panel 文件 `fig4_panel{a..e}.pdf/.png`。
