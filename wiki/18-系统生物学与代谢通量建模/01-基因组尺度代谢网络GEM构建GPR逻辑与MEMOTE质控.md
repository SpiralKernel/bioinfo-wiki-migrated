---
title: "代谢网络图上的连线，哪些有证据支持？"
aliases: ["基因组尺度代谢网络 GEM 构建、GPR 逻辑与 MEMOTE 质控"]
topic: "18-系统生物学与代谢通量建模"
updated: "2027-01-01"
---

# 代谢网络图上的连线，哪些有证据支持？

> 一张图把数千个反应连在一起，看起来像一幅完整的地图。可图里有一条连线，只说明模型收录了这种关系。读到某个反应时，要分清文献里观察到了什么、作者根据注释推断了什么，以及模型为保持一致做了哪些假设。

---

## 一、代谢网络重建双路线：自下而上 `Bottom-up` vs `CarveMe` 自上而下裁剪

如何从一颗刚刚测完组装的细菌或真核物种基因组注释，建出一套能直接放进线性规划预测生长的表网络？（图 18-01-1）：

![基因组尺度代谢重建双路线：传统Bottom-up需繁琐Gap-filling vs CarveMe从已平衡通用全景模型自上而下裁剪](assets/18-01-gem-bottomup-vs-carveme-topdown.svg)

1. **传统自下而上路线（Bottom-up Reconstruction）的修补泥潭**：
   * 基因功能注释（如 `KEGG / MetaCyc / BiGG Models` ID 对齐） $\to$ 逐条拼凑酶反应 $\to$ 极易留下数百个 **代谢死胡同（Dead-end Metabolites）**，造成全模型直接放进测试培养基预测 **生长率为 `0`（无法产出完整生物质前体）**，必须经过很耗时的人工文献考证或黑盒 `Gap-filling` 才算勉强跑通，还顺手极易带入质量不平的漏水反应。
2. **`CarveMe`（Machado 等, *Nucleic Acids Research* 2018）自上而下裁剪范式**：
   * **完全颠倒思路**：先人工严密校对出一套 **跨物种超级“通用代谢模型（Universal Model）”**——该总库自身保证每一条内部反应在元素和电荷层面严格守恒、绝对不带热力学永动机，且能正常运行生产基础生物质；
   * 面对任何新测序微生物，用 **`DIAMOND / HMMER`** 扫描基因组基因与通用反应酶库同源得分，随后求解混合整数线性规划（MILP），在 **保留生物质可生长最小连通性约束前提下，把缺少基因组同源证据的多余反应从通用全集里干净“雕刻裁剪（Carving）”掉**，一键吐出 **即买即用、可仿真（Simulation-ready）的高质量单菌及群落 GEM**。
3. **`BiGG` 统一标准化命名空间**：所有构建务必尽量对齐国际共享标准 **`BiGG Models` ID（如 `glc__D_e`, `PYK`）** 与跨库映射（`KEGG / ChEBI / MetaNetX`），否则不同实验室算出来的矩阵根本无法交叉合并对照。

---

## 二、`GPR`（基因–蛋白–反应）布尔关联：`AND` 复合物 vs `OR` 同工酶

把基因敲除或转录组表达变化映射进反应速度的桥梁不是一对一连线，而是严格反映生化学四级结构的 **布尔逻辑关系式（`GPR`, Gene-Protein-Reaction Rules）**（图 18-01-2）：

![基因蛋白反应GPR布尔规则示意图：多亚基酶复合物用AND串联而可替代同工酶用OR并联](assets/18-01-gpr-boolean-and-or-rules.svg)

1. **`AND` 逻辑——多亚基蛋白酶复合物（Enzyme Complex）**：
   * 如果某步关键酶由 3 个必需亚基共同组装起效，例如 `(GeneA AND GeneB AND GeneC)`，敲除其中 **任意一个** 基因，整个反应通量上限立刻归零 (`v = 0`)；映射转录组表达时取短板 **`min(exprA, exprB, exprC)`**（木桶效应）。
2. **`OR` 逻辑——同工酶替代途径（Isoenzymes）**：
   * 如果细胞内存在两条都能单独催化这一步的旁系同工酶 `(Isozyme1 OR Isozyme2)`，单独敲掉 `Isozyme1` 时 `Isozyme2` 立刻补位顶上，反应依然畅通；只有 **双双同时敲除** 才令该反应失活。映射表达量时通常取 **`max` 或 `sum`**。
3. **混合复合表达式**：真实细胞广泛存在 **`(Subunit1 AND Subunit2) OR AlternateEnzyme`** 的多层级嵌套布尔规则，这也是后续 `in silico` 预测“单敲毫无影响、双敲瞬间全线死灭（合成致死）”的最核心数学基础。

---

## 三、`MEMOTE`（Lieven 等, *Nat Biotechnol* 2020）：把“化学永动机”挡在门外

发布在顶刊但质量不过关的早期模型常存在一个严重问题：不给模型喂任何碳源、把培养基全部进料关闭（`Glucose uptake = 0`），求解器却居然能够凭空造出几百份 `ATP` 无中生有继续增长。 **`MEMOTE`**（Metabolic Model Testing, Lieven 等, *Nature Biotechnology* 2020）成为全球出版界强制质控金标准（图 18-01-3）：

![MEMOTE全方位代谢模型体检框架：质量电荷原子守恒、化学计量一致性、SBML fbc标准与Energy Generating Cycles查杀](assets/18-01-memote-mass-charge-egc-qc.svg)

| `MEMOTE` 核心审计类别 | 严厉检查的底线物理规律与规范 | 典型失败 BUG 与后果 |
|---|---|---|
| **1. 原子质量与电荷守恒<br>（`Mass & Charge Balance`, `test_reaction_mass_balance`）** | 除系统边界交换（Exchange）、需求（Demand/Sink）及生物质（Biomass）伪反应例外外，**100% 内部生化反应左右两侧 C/H/O/N/P/S 原子数与总电荷必须分毫不差严密相等。** | 只要写漏了一颗质子 `H+` 或一分子水 `H2O`，求出的最优解立刻借那条漏洞无限套利“无中生有产能量/碳架”。 |
| **2. 化学计量一致性与无效能量循环（`EGC`, Unbounded Loops）** | 验证矩阵 `S` 不存在“封闭纯正通量环路凭空自产 ATP/NADH（Thermodynamically Infeasible Cycles / Energy-Generating Cycles）” | 关掉全部外部碳源营养输入，如果 ATP 水解反应依然能维持 `v_ATP > 0`，即坐实存在 `EGC` 永动机伪回路——模型结果全盘报废。 |
| **3. 跨库注释与 `SBML Level 3 fbc` 标准格式** | 核查基因/代谢物/反应是否在 `BiGG / KEGG / ChEBI / InChIKey` 上拥有规范映射且按 **`SBML Level 3 fbc`** 规范保存上下界与 `BOF` | 缺乏规范命名与单位，导致他人或 CI 自动化测试完全无法读入复现与跨库融合。 |

---

## 四、`COBRApy` 守恒体检与 `MEMOTE` 标准化审计

### 1. `COBRApy` 读入 SBML 模型：检查质量/电荷守恒、封阻反应与 EGC 永动机

```python
import cobra
from cobra.flux_analysis import find_blocked_reactions

# 读入本地 SBML Level 3 fbc 模型（离线演练可改用 cobra.io.load_model("textbook")）
model = cobra.io.read_sbml_model("draft_gem.xml")
print(f"Model: {model.id} | Rxns: {len(model.reactions)} | Mets: {len(model.metabolites)} | Genes: {len(model.genes)}")

# 1) 检查内部反应的原子质量/电荷守恒（跳过交换/需求/汇集边界反应及生物质伪反应）
boundary_ids = {r.id for r in model.boundary}
missing_chem, imbalanced = [], []

for rxn in model.reactions:
    if rxn.id in boundary_ids or "biomass" in rxn.id.lower():
        continue
    # 关键：若代谢物缺少 formula/charge，check_mass_balance() 可能遗漏真实失衡，须单独标记
    if any(not m.formula or m.charge is None for m in rxn.metabolites):
        missing_chem.append(rxn.id)
        continue
    mb = rxn.check_mass_balance()
    if any(abs(val) > 1e-6 for val in mb.values()):
        imbalanced.append((rxn.id, mb))

print(f"Missing formula/charge rxns: {len(missing_chem)} | Mass/charge imbalanced rxns: {len(imbalanced)}")

# 2) 扫描在当前边界约束下永远无法承载通量的封阻反应 (Blocked Reactions)
blocked = find_blocked_reactions(model)
print(f"Blocked reactions: {len(blocked)} / {len(model.reactions)}")

# 3) 边界约束与 EGC（无效能量循环）冒烟测试：关闭全部外部摄取，检验 ATP 维持反应能否凭空产 ATP
with model:
    for ex in model.exchanges:
        ex.lower_bound = 0.0
    if "ATPM" in model.reactions:
        model.reactions.ATPM.lower_bound = 0.0
        model.objective = "ATPM"
        egc_sol = model.optimize()
        print(f"Zero-uptake max ATPM flux: {egc_sol.objective_value:.6f} (应严格等于 0)")
```

### 2. `MEMOTE` 一键生成发表级质控报告（与 `CarveMe` 构建衔接）

```bash
# （可选）使用 CarveMe 从蛋白组序列自上而下雕刻可仿真 GEM：
# carve organism_proteins.faa -o draft_gem.xml --gapfill M9

# 1) 生成交互式 HTML 全维度质量审计快照（含评分总览、原子/电荷平衡、化学计量一致性和跨库注释率）
memote report snapshot --filename memote_report.html draft_gem.xml

# 2) 在 CI/修模迭代中仅定向重跑质量与电荷守恒测试，加速定位修复
memote run --pytest-args "-k 'test_reaction_mass_balance or test_reaction_charge_balance'" draft_gem.xml
```

---

## 五、常见问题

| 异常现象 | 根因定位 | 排查与修正动作 |
|---|---|---|
| 关闭全部外部碳源摄取后，生长率或 `ATPM` 通量仍 `> 0` | 内部反应缺失 `H+`/`H2O` 导致原子不平，或存在可逆转运/氧化还原闭合 `EGC` 永动机环路 | 先排查 `imbalanced` 反应表修正化学式与质子，再用 `MEMOTE` 检查无界通量环并核对转运反应热力学方向 |
| `rxn.check_mass_balance()` 返回空字典 `{}`，但 `MEMOTE` 仍报守恒失败 | 参与代谢物缺失 `formula` 或 `charge` 字段，导致 COBRApy 跳过对应元素平衡检查 | 统计并补全 `missing_chem` 代谢物的标准 `ChEBI / BiGG` 分子式与生理 pH 下电荷后再复测 |
| 已知可生长培养基下 `model.optimize()` 返回 `0` 或 `infeasible` | 必需微量元素/辅因子 `EX_*` 下界误锁为 `0`，或非生长维持项 `ATPM` 下界高于最大产 ATP 能力 | 在 `with model:` 中临时将 `ATPM.lower_bound = 0` 并核对 `model.medium` 营养清单，逐项定位真正缺口 |
| 直接修改 `model.medium["EX_o2_e"] = 0` 后模型仍表现为有氧生长 | `model.medium` 返回的是新拷贝字典，就地修改不会写回反应边界 | 先取出 `med = model.medium; med["EX_o2_e"] = 0.0`，再显式回写 `model.medium = med` |

---

> [!question]- 模型的内部一致性得分很高，能证明每条反应都在样本里发生过吗？
> 不能。规则之间没有矛盾，和每条规则都有独立的观测依据，是两个问题。

相关基础　[线性模型、分类指标与过拟合](../00-公共基座/实验设计与统计基础/线性模型与分类评估及过拟合防线.md)

## 关联关键词卡

* [基因组尺度代谢网络GEM与CarveMe构建](../关键词库/系统生物学与代谢建模/基因组尺度代谢网络GEM与CarveMe构建.md)
* [基因蛋白反应GPR布尔逻辑AND_OR映射](../关键词库/系统生物学与代谢建模/基因蛋白反应GPR布尔逻辑AND_OR映射.md)
* [代谢模型质控MEMOTE质量电荷守恒与无效循环](../关键词库/系统生物学与代谢建模/代谢模型质控MEMOTE质量电荷守恒与无效循环.md)
