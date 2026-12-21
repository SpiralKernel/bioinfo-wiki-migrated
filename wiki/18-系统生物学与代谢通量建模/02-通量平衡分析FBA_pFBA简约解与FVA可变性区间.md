---
title: "通量平衡分析：FBA、pFBA 简约解与 FVA 可变性区间"
topic: "18-系统生物学与代谢通量建模"
updated: "2026-12-19"
---

# `02｜通量平衡分析`：`FBA`、`pFBA` 简约解与 `FVA` 可变性区间

> **本篇定位**：没有测出几千个酶的精确米氏动力学常数 $K_m, V_{\max}$，照样能把一个涵盖两千多条反应的完整代谢网精准运行起来吗？答案是肯定的！**通量平衡分析（`FBA`）** 通过假定细胞内代谢处于“拟稳态”把复杂非线性动力学化归为高速线性规划（`COBRApy`, Ebrahim 等 2013）。但初学 `FBA` 最大的认知错觉在于——**拿求解器随便吐出的一个单解 $v^*$ 当成了唯一真理，却不知还有千万组截然不同的分流方案都能产出完全一模一样的最高生长率！**

---

## 一、`COBRApy` 核心底盘：化学计量矩阵 $S \cdot v = 0$ 与生物质 `BOF`

假设网络里有 $m$ 种体内代谢物和 $n$ 条化学反应（通常未知反应数远多于代谢物方程数 $n > m$，呈现高度 **欠定自由度空间**）：（图 18-02-1）：

![化学计量稳态矩阵Sv0几何解空间锥体与生物质目标函数BOF线性规划最大化原理](assets/18-02-stoichiometric-sv0-biomass-bof.svg)

1. **核心数学架构三要素（`COBRApy` 标准模型 `model.optimize()`）**：
   * **化学计量稳态约束**：$S \cdot v = 0$（对于细胞内部任意一种中间代谢物，“全部生成它的反应总速率精确等于全部消耗它的反应总速率”，内部物质既不无限堆积也不会莫名消失；通常反应速度尺度相对几分钟到几小时细胞倍增期快得多，拟稳态近似极稳健）。
   * **上下界容许边界（`lb ≤ v ≤ ub`）**：由热力学可逆方向（不可逆反应 `lb = 0`）与培养基真实测定摄取上限（如葡萄糖摄入 `EX_glc ≤ 10 mmol/gDW/h`，厌氧无氧设定 `EX_o2 = 0`）构成一个高维封闭可行多面体（Solution Space）。
   * **生物质目标函数（`BOF`, Biomass Objective Function）**：在缺乏更精细信息时，进化论视角下的细菌/指数增殖细胞通常旨在**最大化自身生物质合成前体总装反应（按实测氨基酸、核苷酸、脂质、辅因子与维持 ATP 比例组装）**：$\max c^T v$。

---

## 二、警惕 `FBA` 最优非唯一简并多解性 $\implies$ 用 `pFBA` 寻找最小酶耗简约流

哪怕已经给定了最高的生物质生长速率 $Z^* = \max v_{\text{biomass}}$，高维多面体的“最优切平面”通常**不是一个孤立的尖角顶点，而是一整块平坦的边缘平台（Alternative Optima / Degeneracy）**！（图 18-02-2）：

![FBA最优平坦平台呈现无数个同生长率替代解vs pFBA二次优化最小化总通量和找到最省酶单解](assets/18-02-fba-multiple-optima-vs-pfba.svg)

1. **为什么直接读原始 `model.optimize().fluxes` 极危险？**
   * 求解器随机撞上最优面上哪一个角落，完全取决于 LP 单纯形算法内部数值排序规则（甚至不同操作系统或底层求解器 `GLPK vs Gurobi/HiGHS` 算出来的内部途径流向截然相反！），经常把毫无生物学理由的大尺度内部无效绕圈旁路填上巨大通量。
2. **`pFBA`（简约通量平衡分析, `cobra.flux_analysis.pfba()`）**：
   * 基于生理学合理假设：**在达到同样最大生长速率（或维持 ≥ 99%–100% 最优生长目标）的前提下，细胞合成每一种蛋白酶都要耗费高昂核糖体与 ATP 资源，因此偏好以“全网络所有反应绝对通量总和最小”的极简高效路径运作**：
     $$\min \sum_{i=1}^n |v_i| \quad \text{s.t.}\quad S v = 0,\; lb \le v \le ub,\; v_{\text{biomass}} \ge \gamma Z^*$$
   * 一举砍掉绝大多数不必要的无效旁路兜圈，得到紧致而符合酶资源经济学的代表性生理流图（注意若要更严谨拟合蛋白酶总量上限，现代前沿会使用整合了酶催化周转率 $k_{\text{cat}}$ 与分子量的 **酶约束模型 `ecModel / GECKO`**）。

---

## 三、`FVA`（通量变异性分析）：测算每条反应到底有多少“冗余可替余地”

`pFBA` 给出了“最节省的一种参考流”，而要严谨回答“在维持高效生长（例如维持最大生长率的 `γ = 90%` 或 `99%`）前提下，糖酵解那条反应是 **非跑不可、上下界死死卡死在狭窄区间的硬瓶颈**，而哪几条旁路完全可以自由互换关掉一个仍不影响生长？”，必须运行 **`FVA`（Flux Variability Analysis, `flux_variability_analysis(model, fraction_of_optimum=0.95)`）**！（图 18-02-3）：

![FVA通量变异性分析对比每条反应的最小最大值区间识别刚性瓶颈酶vs完全冗余可替代旁路](assets/18-02-fva-flux-variability-bottlenecks.svg)

* **数学机制**：在固定 $v_{\text{biomass}} \ge \gamma Z^*$ 的最优近邻子空间内，遍历每一条反应 $j \in \{1 \dots n\}$ 依次单独求解两次线性规划：先求它的最小值 $v_j^{\min}$、再求最大值 $v_j^{\max}$。
* **实战诊断价值三分类**：
  1. **允许通量区间 `[v_min, v_max]` 严格不包含零（即正向 `v_min > 0`，或可逆反应呈全负区间 `v_max < 0`），尤其当区间极窄（`v_min ≈ v_max`）时**：**刚性必需反应（Essential Bottleneck）**——必需性的核心标准在于区间严格不含零，不仅正向 `v_min > 0` 属于必需，**可逆反应若出现全负区间 `v_max < 0` 同样代表反向通量刚性必需（不可关闭）**；哪怕其它所有酶想办法绕路，该反应一旦停摆都会导致无法达成既定生长目标，是极高确定性抗菌或抗肿瘤代谢靶点！
  2. **区间包含零且存在非零变化（如 `v_min = 0` 且 `v_max > 0`，或可逆反应 `v_min < 0` 且 `v_max = 0`）**：**完全可替代冗余旁路（Flexible / Alternative Pathway）**——代表细胞存在可切换的平行路径或同工反应备用方案。
  3. **出现正负跨度极端巨大（如 `[-1000, +1000]`）**：往往报警网络里面潜藏着 **未加 `loopless = True` 约束的闭合可逆无效内环（Internal Loops）**，提醒你需要做去环清洗（`loopless_fva`）后再做定量解释！

---

## 四、实战工作流模板：`COBRApy` 完整 `FBA / pFBA / Loopless FVA` 骨架

以下代码基于 `COBRApy` 内置大肠杆菌核心模型 `textbook`（可直接离线运行；处理自有模型时替换为 `cobra.io.read_sbml_model("your_model.xml")` 并确认生物质目标反应 ID）：

```python
import cobra
from cobra.io import load_model
from cobra.flux_analysis import pfba, flux_variability_analysis

# 1) 加载模型并明确求解器与生物质目标反应 ID
model = load_model("textbook")  # 内置 e_coli_core 模型（95 条反应）
model.solver = "glpk"
biomass_id = "Biomass_Ecoli_core"

# 2) 标准 FBA：求解最大生物质生长速率（务必检查 status == "optimal"）
fba_sol = model.optimize(raise_error=True)
assert fba_sol.status == "optimal"
wt_growth = fba_sol.objective_value
print(f"[FBA]  Max growth = {wt_growth:.4f} h^-1 | PFK = {fba_sol.fluxes['PFK']:.4f}")

# 3) 简约通量平衡分析 pFBA：在保持最优生长下最小化全网绝对通量和 sum(|v_i|)
# 注意：pfba_sol.objective_value 是最小化的总通量和，而非生长速率！生长率应从 fluxes[biomass_id] 读取
pfba_sol = pfba(model)
print(
    f"[pFBA] Growth = {pfba_sol.fluxes[biomass_id]:.4f} h^-1 | "
    f"Total |v| = {pfba_sol.objective_value:.2f} | PFK = {pfba_sol.fluxes['PFK']:.4f}"
)

# 4) 去环通量变异性分析 FVA（维持 >= 95% 最优生长率，阻断闭合无效内环）
# 提示：COBRApy >= 0.30 推荐 loopless="fastSNP"（布尔 loopless=True 仍兼容但会给弃用提示）
fva_df = flux_variability_analysis(
    model,
    fraction_of_optimum=0.95,
    loopless=True,
    processes=1,
)
fva_df["span"] = fva_df["maximum"] - fva_df["minimum"]

# 5) 严格按区间排除零（正反向均纳入）识别刚性必需瓶颈 vs 冗余旁路 vs 封阻反应
TOL = 1e-6
forward_essential = fva_df[fva_df["minimum"] > TOL]
reverse_essential = fva_df[fva_df["maximum"] < -TOL]
all_essential     = fva_df[(fva_df["minimum"] > TOL) | (fva_df["maximum"] < -TOL)]
rigid_bottlenecks = all_essential[all_essential["span"] < 0.5]
flexible_alt      = fva_df[(fva_df["minimum"] <= TOL) & (fva_df["maximum"] >= -TOL) & (fva_df["span"] > TOL)]
blocked_rxns      = fva_df[(fva_df["minimum"].abs() <= TOL) & (fva_df["maximum"].abs() <= TOL)]

print(
    f"[FVA @95%] Essential total={len(all_essential)} "
    f"(forward={len(forward_essential)}, reverse={len(reverse_essential)}) | "
    f"Rigid bottlenecks={len(rigid_bottlenecks)} | Flexible={len(flexible_alt)} | Blocked={len(blocked_rxns)}"
)
print(all_essential[["minimum", "maximum", "span"]].head(10))
```

---

## 五、常见排障自查表

| 异常现象 | 根因定位 | 排查与修正动作 |
|---|---|---|
| `pfba(model).objective_value` 高达数百，与 `FBA` 生长率相差悬殊 | `pFBA` 第二阶段目标为最小化全网绝对通量总和 $\sum\|v_i\|$，而非生物质通量 | 始终从 `pfba_sol.fluxes[biomass_id]` 读取生长率，将 `pfba_sol.objective_value` 仅解释为总酶耗代理指标 |
| `FVA` 输出大量 `[-1000, +1000]` 巨幅震荡区间 | 未开启 `loopless` 去环导致闭合热力学无效内环自由空转，或 `fraction_of_optimum` 设得过低 | 启用 `loopless=True`（COBRApy ≥ 0.30 用 `loopless="fastSNP"`）复算，并结合业务场景设定 `0.90–0.99` 最优比例 |
| 仅按 `minimum > 1e-6` 筛选必需反应，遗漏了糖酵解/转运中的关键可逆酶 | 忽略了全负区间（`maximum < -1e-6`）对应的**反向刚性必需反应** | 同时判定 `(minimum > 1e-6) | (maximum < -1e-6)`，将正、反两类区间严格不含零的反应一并纳入必需瓶颈清单 |
| 同一模型在 `GLPK` 与 `HiGHS / Gurobi` 下 `FBA` 内部途径通量完全不同 | 线性规划存在最优简并多解平台，不同求解器落在了平台的不同顶点 | 禁止汇报裸 `FBA` 单解；改用 `pFBA` 作为简约参考流，并以 `FVA` 最小–最大区间呈现真实通量不确定性 |

---

## 关联关键词卡

* [化学计量稳态矩阵Sv0与生物质目标函数BOF](../关键词库/系统生物学与代谢建模/化学计量稳态矩阵Sv0与生物质目标函数BOF.md)
* [通量平衡FBA多解性与简约通量pFBA筛选](../关键词库/系统生物学与代谢建模/通量平衡FBA多解性与简约通量pFBA筛选.md)
* [通量变异性FVA最小最大区间与代谢瓶颈](../关键词库/系统生物学与代谢建模/通量变异性FVA最小最大区间与代谢瓶颈.md)