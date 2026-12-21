---
title: "代谢工程基因敲除、OptKnock 与通量采样空间解析"
topic: "18-系统生物学与代谢通量建模"
updated: "2026-12-19"
---

# `03｜代谢工程基因敲除`、`OptKnock` 与通量采样空间解析

> **本篇定位**：把计算模型推向应用前线的三板斧：① 如何在电脑里几秒测遍百万种单/双基因敲除找到 **肿瘤代谢合成致死靶点**；② 为什么直接靠 `FBA` 追求“最大化化工厂目标产物产量”会算出“细菌压根不生长 `v_biomass = 0` 的废方案”，从而必须依靠双层优化 **`OptKnock`** 实现生长偶联；③ 当分化的哺乳动物神经或肌肉细胞根本不再追求“疯狂裂殖生长”时，怎么用 **无目标均匀采样（`Flux Sampling`）** 描绘真实代谢状态分布？

---

## 一、`In Silico` 单敲、合成致死双敲与 `Gap-filling` 缺口填补边界

结合前述 **`GPR` 布尔映射**，在 `COBRApy` 中执行 `single_gene_deletion` 与 `double_gene_deletion` 能极低成本筛选药物靶点（图 18-03-1）：

![利用GPR逻辑进行单基因敲除与合成致死双基因敲除模拟对比](assets/18-03-single-vs-double-knockout-synthetic-lethality.svg)

1. **必需基因（Essential Genes）与合成致死（Synthetic Lethality, SL）**：
   * 单敲某基因令 `v_biomass` 坍塌低于野生型 `5%–10%`，即判为**条件必需基因**（注意高度依赖于具体培养基成分设置——在全营养 LB 培养基与最低限葡萄糖基本培养基里的必需基因榜单相差极大！）。
   * 若单敲基因 A 与单敲基因 B 各自均维持近 `100%` 正常生长（归因于 `OR` 同工酶或平行旁路代谢绕行），但**同时敲除 `A + B`** 时生长率瞬间崩盘归零——即是极具选择性杀伤价值的 **合成致死基因对**（如肿瘤常预先丢失了一侧基因 A，只需单药抑制基因 B 即可特异性杀死癌细胞而保全正常组织！）。
2. **`Gap-filling`（缺口填补）防作弊警告**：当模型因为缺失 1–2 步酶注释导致在明确可知能存活的实测培养基上预测零生长时，MILP 算法会从参考库抓出最少数量候选反应塞进缺口救活生长；但每次填补出的候选反应**必须逐一做同源序列弱命中复核（BLASTP / Pfam）**，绝不能无脑把真核或跨门荒诞反应硬塞进去强凑通量。

---

## 二、代谢工程冲突破解：`OptKnock` 双层优化（生长偶联 `Growth Coupling`）

在合成生物学与工业菌株改造中，新手常犯的一个天真错误是：“我想多产丁二酸或青蒿素，直接把 `FBA` 的目标函数换成 `max v_product` 看看能产多少！” 结果算出来确实产量极高——但一看生长速率 `v_biomass = 0`！因为在代谢网络里，细胞本来是自私的“最大生长优化器”，它绝不会拿宝贵的碳源和还原力白白送去合成与自身增殖无关的工业品（甚至传几代进化就通过突变把工程质粒踢掉了）（图 18-03-2）：

![OptKnock双层嵌套优化原理：外层寻找基因敲除组合使内层细胞不得不一边最大化生长一边顺带强制高分泌目标产物](assets/18-03-optknock-bilevel-growth-coupling.svg)

* **双层嵌套优化破局——`OptKnock`（Burgard 等, *Biotechnol Bioeng* 2003）**：
  * **外层工程决策（寻最小敲除基因集合）**：搜索敲除 `2–5` 个特定非必需基因，**堵死细胞本来用来排放副产物平衡氧化还原力或生成副产 `ATP` 的捷径**；
  * **内层细胞自私选择（依然遵从 $\max v_{\text{biomass}}$）**：当捷径被彻底焊死之后，剩下的唯一一条既能把多余 `NADH` 排掉、又能继续维持较高生物质增殖的生存通道，恰恰被迫经过我们想要生产的 **目标产物合成路径**！
  * **核心成就——生长偶联包络线（Production Envelope）**：在最佳敲除菌株下，**“细胞长得越快，目标产物就必须被强制同步分泌得越多”**！哪怕细菌自然演化和传代，它自身选择压力也会主动帮工程师把产率越筛越高！

---

## 三、当目标并非“长得越快越好”：无目标通量采样（`ACHR` / `OptGpSampler`）

把用于指数生长期大肠杆菌的 $\max v_{\text{biomass}}$ 直接硬套在 **人类心肌细胞、脑神经元、成熟肝实质细胞甚至静态植物叶片** 上极其荒诞——这些高度分化的细胞早已退出细胞周期，核心功能是维持稳态电生理与解毒而不是“最快倍增变成两颗肝细胞”！（图 18-03-3）：

![无特定生长目标下的可行空间均匀采样：ACHR与OptGpSampler在多面体内部捕获多组学差异通量概率密度分布](assets/18-03-flux-sampling-achr-optgpsampler.svg)

1. **绕开人为编造目标函数的 `Flux Sampling`**：
   * 只需利用实验测得的糖/氧/氨基酸宏观消耗边界和转录/蛋白表达约束限定住 $S v = 0, lb \le v \le ub$ 的高维凸多面体几何边界，不再假设细胞去最大化某条单一虚拟目标，而是派出一支马尔可夫链随机游走采样军团（**`ACHR` 人工中心击中走或并行极速版 `OptGpSampler`**，Megchelenbrink 等 2014），在整个多面体内部均匀抽取出数万组 (`n = 5,000–10,000`) 合法可行的稳态通量快照！
2. **输出丰富的全网络通量概率密度与统计学比较**：
   * 经过采样的每一条反应在两组实验条件（如肿瘤组 vs 正常组织）下不再是一个冷冰冰的单点值，而是一条完整的 **概率分布直方图（Flux Probability Distribution）**——可用 KS 检验或均值对比直接量化病理微环境下通量迁移程度、并直接揭示哪些反应之间存在着强烈的统计负相关或正相关共变约束！

---

## 四、实战工作流模板：合成致死筛选、生产包络曲线与通量采样

### 1. `single_gene_deletion` + `double_gene_deletion` 筛选合成致死基因对

```python
from cobra.io import load_model
from cobra.flux_analysis import single_gene_deletion, double_gene_deletion

model = load_model("textbook")
wt_growth = model.slim_optimize(error_value=None)
assert wt_growth > 0

# 1) 单基因敲除：区分必需基因（< 5% WT）与存活基因（>= 50% WT）
single_res = single_gene_deletion(model, processes=1)
single_res["gene"] = single_res["ids"].apply(lambda s: next(iter(s)))

viable_genes = single_res.loc[
    single_res["status"].eq("optimal") & (single_res["growth"] >= 0.50 * wt_growth),
    "gene",
].tolist()
print(f"WT growth={wt_growth:.4f} | Viable single-KO genes={len(viable_genes)}/{len(model.genes)}")

# 2) 仅在“单敲存活”基因池内跑双基因敲除，精准捕捉合成致死对 (Synthetic Lethal Pairs)
double_res = double_gene_deletion(model, gene_list1=viable_genes, processes=1)
# 关键：double_gene_deletion 结果包含单元素自配对集合，必须过滤 len(ids) == 2
pairs_only = double_res[double_res["ids"].apply(len) == 2].copy()

# 双敲致死判据：求解可行但生长坍塌 (< 5% WT)，或因无法满足 ATPM 维持约束变为 infeasible
sl_pairs = pairs_only[
    (pairs_only["status"] != "optimal")
    | (pairs_only["growth"].fillna(0.0) < 0.05 * wt_growth)
]
print(f"Synthetic lethal pairs found: {len(sl_pairs)}")
print(sl_pairs[["ids", "growth", "status"]].head(10))
```

### 2. 生产包络曲线（`production_envelope`）评估生长–产物偶联权衡与 `OptGPSampler` 采样校验

```python
from cobra.flux_analysis import production_envelope
from cobra.sampling import OptGPSampler

biomass_id = "Biomass_Ecoli_core"
product_id = "EX_etoh_e"  # 以厌氧乙醇分泌为例评估生长-产物偶联

def eval_coupling(mdl, knockouts=()):
    with mdl:
        # 切换厌氧条件（注意 medium 必须重新赋值回模型）
        med = mdl.medium
        med["EX_o2_e"] = 0.0
        mdl.medium = med
        for rxn_id in knockouts:
            mdl.reactions.get_by_id(rxn_id).knock_out()
        env = production_envelope(
            mdl,
            reactions=[biomass_id],
            objective=product_id,
            carbon_sources="EX_glc__D_e",
            points=15,
        )
    return env[[biomass_id, "flux_minimum", "flux_maximum", "carbon_yield_maximum"]]

# 对比野生型 vs 敲除竞争副产物途径（乳酸脱氢酶 LDH_D + 磷酸转乙酰酶 PTAr）
env_wt = eval_coupling(model)
env_ko = eval_coupling(model, knockouts=("LDH_D", "PTAr"))
print("=== WT anaerobic ethanol envelope (tail @ near-max growth) ===")
print(env_wt.tail(4))
print("=== KO(LDH_D, PTAr) growth-coupled envelope (关注最大生长处 flux_minimum > 0) ===")
print(env_ko.tail(4))

# 3) 无目标可行空间均匀采样（例如固定维持 >= 80% 生长率或在分化细胞中仅施加上下游实测交换边界）
with model:
    model.reactions.get_by_id(biomass_id).lower_bound = 0.80 * wt_growth
    sampler = OptGPSampler(model, processes=1, thinning=100, seed=42)
    samples = sampler.sample(500)  # 生产分析建议 >= 5000 样本并做多链收敛检验
    assert (sampler.validate(samples) == "v").all(), "存在违反稳态或边界约束的非法采样点！"
    print(samples[["PFK", "G6PDH2r", biomass_id]].describe())
```

---

## 五、常见排障自查表

| 异常现象 | 根因定位 | 排查与修正动作 |
|---|---|---|
| `double_gene_deletion` 把单敲就致死的基因也混进“合成致死对” | 未剔除返回表中的单元素自配对（`len(ids) == 1`），且未预先把单敲必需基因排除在候选池外 | 仅将 `single_gene_deletion` 存活基因传入 `gene_list1`，并严格过滤 `ids.apply(len) == 2` |
| 用 `dropna()` 清洗敲除结果后漏掉了真实致死突变体 | 当模型含非零 `ATPM` 下界时，致命敲除常表现为 `status == "infeasible"` 且 `growth = NaN` | 单独归类 `status != "optimal"` 的记录并确认是能量崩溃所致，切忌粗暴丢弃 `NaN` |
| 敲除副产物基因后，目标产物理论最大值 `flux_maximum` 并未升高 | 基因敲除只能裁剪可行多面体，永远无法突破野生型的理论上限 | 评价 `OptKnock` 生长偶联的黄金指标是最大生长率处产物的**最低保障通量 `flux_minimum > 0`**，而非上限提升 |
| `Flux Sampling` 两次独立运行得到的均值差异明显 | `thinning` 步长过小或样本量不足（如仅几百点），马尔可夫链尚未充分混合 | 增大 `thinning`（`≥ 100–500`）与采样规模（`≥ 5,000`），校验 `sampler.validate(samples)` 全为 `"v"` 并对比双独立链分布 |

---

## 关联关键词卡

* [合成致死双基因敲除与缺口填补GapFilling](../关键词库/系统生物学与代谢建模/合成致死双基因敲除与缺口填补GapFilling.md)
* [生物制造双层优化OptKnock生长偶联产率](../关键词库/系统生物学与代谢建模/生物制造双层优化OptKnock生长偶联产率.md)
* [无目标通量采样ACHR与OptGpSampler空间探索](../关键词库/系统生物学与代谢建模/无目标通量采样ACHR与OptGpSampler空间探索.md)