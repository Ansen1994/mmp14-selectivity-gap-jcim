# Figure 3 — legend

## English caption (submission text)

**Figure 3. The selectivity gap: no compound in the shortlist sustains a 10-fold *MMP14*
window.** (a) Measured potency against *MMP14* for all 42 compounds, ordered by tier and
then by decreasing pIC50; marker area is proportional to the number of *MMP14* measurements.
The dashed line marks 10 nM (pIC50 8.0). (b) ΔpIC50 = pIC50(*MMP14*) − pIC50(anti-target) for
*MMP2*, *MMP9* and *MMP13*, sorted by each compound's worst ΔpIC50; red indicates the anti-target
wins and hatched cells had no exact IC50 (9 compounds lack an *MMP2* value, 12 an *MMP9*
value and 17 an *MMP13* value). (c) Accounting of the 42 compounds by selectivity class: 21 more than 10-fold weaker
against at least one anti-target, nine in the 3–10-fold window, six non-selective, five
without anti-target data, one with a 3–10-fold *MMP14* preference, and zero clearing a
10-fold window over every measured anti-target; ΔpIC50 is negative for 31 of 37 (median
−1.07). (d) Distribution of the minimum ΔpIC50 across the 567 molecules of the full
721-molecule set that carry at least one anti-target IC50 (median −1.18); the red line
marks the 10-fold window (ΔpIC50 = 1.0), and four molecules lie to its right. (e) The only
compound with a nominal 3–10-fold window, CHEMBL16520 (pIC50 8.72, MW 315), selective over
*MMP2* (3.9-fold) and *MMP9* (6.3-fold) but not measured against *MMP13*.
(f) Internal target-swap control: the same 10-fold criterion applied with each isoform in
turn as the target (MMP14, MMP2, MMP9, MMP13) in the same 721-molecule set; bars are the
percentage of molecules clearing over every measured anti-target (95% CI), hatched bars
require at least two measured anti-targets. Clearing molecules have median pIC50 6.48
(*MMP14*; none ≥7), 7.39 (*MMP2*; 16 of 59 ≥8), 9.70 (*MMP9*; all 5 ≥7.74) and 8.48
(*MMP13*; 57 of 73 ≥8). (g) Matched molecular pairs: distribution of |Δ(ΔpIC50)| for all
4,771 pairs with an anti-target measurement (blue) and for the 2,358 pairs whose two
anti-target measurements share a ChEMBL document (orange); vertical lines mark 1 and 2 log
units.

## 中文内部说明

### 数据溯源

| Panel | 源文件 | 说明 |
|---|---|---|
| a | `results/f6/selectivity_matrix.csv` | `pIC50_MMP14`、`mmp14_n`（点面积）、`role`（tier） |
| b | 同上 | `d_MMP2` / `d_MMP9` / `d_MMP13`，NaN 一律画斜线填充 |
| c | `results/f6/selectivity_report.txt` + 同上 `selectivity` 列 | 21 / 9 / 6 / 5 / 1 / 0，与报告 "ALL" 行逐项一致 |
| d | 同上 | `nsmallest(3, "min_delta")` → CHEMBL198039 −3.81、CHEMBL3932562 −3.07、CHEMBL1939876 −2.88（三个都输在 MMP13）；结构由 RDKit `MolDraw2DCairo` 现渲染 |
| e | `CHEMBL16520` 行 | δ(MMP2) = +0.59、δ(MMP9) = +0.80、δ(MMP13) = NaN |
| f | `results/f9/target_swap_control.csv` | 靶点互换对照：每靶点 n / clear / CP CI / ≥2 反靶敏感性 / 过窗者 pIC50；源表 `family_audit_matrix.csv`（脚本 `scripts/f9m_target_swap.py`） |

### 三条必须交代的口径

1. **panel a 用的是实测 pIC50，不是模型预测。** 图骨架 v2 原写"按预测 pIC50 排序"，但 `f6_select_report.txt` 明确排序键是实测值，理由是所有 721 个分子都已有实测（用预测排序是循环论证）。**图 3 完全不用模型预测**，这一点与图 2 的分工要保持一致：图 2 评模型，图 3 评化学。
2. **"0 of 42" 与 "21 个 anti-target >10x" 是相反的两句话，不能混。** 21 表示"至少对某一个反靶点弱 10 倍以上"（坏消息），0 表示"对全部已测反靶点都强 10 倍"（好消息，但没有分子做到）。图里两行分置上下，颜色一红一蓝，就是为了防止把 21 读成通过。
3. **CHEMBL16520 的 3–10 倍是条件性的。** 只对 MMP2（3.9×）、MMP9（6.3×）成立，MMP13 未测。报告文本里该行打印 `d(2/9/13) 0.59 / 0.80 / 0.00`，其中 0.00 是缺测被填成 0 的显示假象，`selectivity_matrix.csv` 里是 NaN；图中按缺测画（× 号 + "not measured"），正文不得引用那个 0.00。

### 三条红线

- 不得写"we found no selective MMP14 inhibitor"。本图只支持"在本 shortlist 内、在已测反靶点范围内，没有化合物达成 10 倍窗口"。5 个化合物无反靶点数据、shortlist 本身按 MMP14 效力挑选（富集泛抑制剂），两条都写在图注里。
- 不得用 δ 的跨文献数值做定量构效讨论。不同实验室/底物/酶激活状态的 IC50，< 0.5 log 的差值当噪声处理。
- 不得因为 panel c 的 21 个"弱于反靶点"就得出"MMP14 不可成药"。它只说明**小分子无法承担靶点归因**，归因必须靠遗传学对照（siMMP14/CRISPR + rescue），这是全文的定位。

### 复现

```bash
python scripts/fig3_draw.py
# → results/figs/fig3.pdf (1 page, 64.7 KB, TrueType embedded, no Type3)
# → results/figs/fig3.png (400 dpi)
# → results/figs/fig3_panel{a..f}.pdf/.png
```

排序与计数会在 stdout 打印（`counts` / `delta medians` / `worst three`），与本文件所写数字一一对应，可作提交前自查。

### 待补（若审稿人要求）

- MMP1 的 ChEMBL 反靶点数据（本图未覆盖，是胶原降解叙事里最要紧的一个缺口）。
- 42 个化合物的完整选择性矩阵（42×3 表）可作补充表 S；图中只画了三列，未含 MMP3/MMP8 等同族。
- 若补测 MMP13，CHEMBL16520 的窗口即可从"2 of 3"升级为完整判定；这是唯一一个补一个数据点就能改变结论的地方。
