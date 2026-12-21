---
title: "动态生化网络：SBML / Antimony 建模与 Tellurium 仿真"
topic: "18-系统生物学与代谢通量建模"
updated: "2026-12-19"
---

# `05｜动态生化网络`：`SBML / Antimony` 建模与 `Tellurium` 仿真

> **本篇定位**：基因调控震荡时钟、细胞周期双稳态开关与酶促级联脉冲，无法只靠稳态化学计量模型 $S \cdot v = 0$ 去刻画瞬时浓度跃升与滞后反馈！此时必须转向 **动力学方程建模**。但手写 `XML` 格式极其繁琐，纯靠 `SciPy solve_ivp` 跑百万次蒙特卡洛搜索又慢得像蜗牛，更常换台电脑就复现失败。本篇讲透现代黄金集成生态 **`Tellurium + Antimony + libRoadRunner`** 与 **`SBML / SED-ML / COMBINE Archive`** 全流程可复现规范。

---

## 一、`Tellurium`（Choi 等 2018）三剑客：`Antimony` 极简建模与 `libRoadRunner` JIT 编译加速

由 Herbert Sauro 与 Kiri Choi 团队打造的 **`Tellurium`**（*BioSystems* 2018）彻底解放了 Python 系统生物学动力学建库效率（图 18-05-1）：

![Tellurium系统生态架构：Antimony文本dsl翻译成SBML再由libRoadRunner LLVM实时JIT编译极速数值求解](assets/18-05-tellurium-antimony-sbml-roadrunner.svg)

1. **`Antimony`——直白如化学课板书的建模语言**：
   * 无需面对动辄几千行可读性为零的 `<reaction><listOfReactants>...</listOfReactants></reaction>` 原始 XML 标签！用近似自然生化反应方程的 `Antimony` 字符串几行就写清拓扑与速率律（如 `R1: S1 -> S2; k1 * S1 / (Km + S1);`），并内置自动双向无损编译成官方标准 `SBML`。
2. **`libRoadRunner`——LLVM 即时机器码编译器（JIT）引擎**：
   * 与纯 Python 解释执行回调函数算导数不同，`libRoadRunner` 直接在底层把你写好的 `SBML` 反应网络经 **LLVM** 编译为接近原生 C++ 速度的机器码运行，配合稳健自适应刚性求解器（**`CVODE`**, BDF 针对快慢时间尺度跨越很大的刚性系统 Stiff ODEs），仿真与全局参数扫描速度比手写纯 Python 脚本快成百上千倍！

---

## 二、什么时候用连续确定性 `ODE`，什么时候必须切换随机 `SSA`（Gillespie 算法）？

同样一套转录抑制负反馈振荡线路（Repressilator 或基因切换 Toggle Switch），用同一组参数 `simulate()` 与 `gillespie()` 跑出来有时大相径庭（图 18-05-2）：

![确定性常微分ODE平滑唯一均值曲线vs极低拷贝数量级下Gillespie随机SSA捕捉双稳态噪声自发跳变](assets/18-05-ode-deterministic-vs-ssa-stochastic.svg)

| 核心模拟体系 | 物理适用前提条件 | 确定性 `ODE` 必然失真的生死边界 |
|---|---|---|
| **1. 确定性常微分方程（`ODE`, `rr.simulate()`）** | 适用**大分子拷贝数（通常成百上千至微摩尔级浓度 `N >> 100–1,000` 分子/细胞）**：由大数定律保障单反应波动相对均值可以忽略，浓度可当作连续实数平滑演进 | 当面临细菌质粒里**只有 `1–2` 份基因 DNA 拷贝、且 mRNA 同时仅存 `5–20` 条低拷贝数**时，`ODE` 算出来一条不痛不痒平滑停留的单一均值曲线，彻底掩盖“单细胞人群分化成两群极端双峰（Bimodal Switching）”的真实命运！ |
| **2. 随机化学主方程模拟（`SSA / Gillespie`, `rr.gillespie()`）** | 将每种物质分子数量严格追踪为 **离散非负整数（$0, 1, 2, \dots$）**，以倾向函数（Propensity）依精确随机抽样逐个发生反应跃迁，自带原生态内在生物噪音（Intrinsic Noise） | 对于大分子反应高拷贝（如百万级高丰度糖酵解酶代谢池）强行跑精确 `SSA`，每个微秒发生数百万起独立碰撞会令算力直接卡死（须过渡至 τ-leaping 或混合耦合模型）。切记：**使用随机速率常数为绝对分子数尺度，切忌随意混淆摩尔浓度系数！** |

---

## 三、全球系统建模可复现铁规范：`SBML` + `SED-ML` → `COMBINE Archive (.omex)`

为什么过去文献附录里“贴一段代码”或仅给几张正文表哥，换个学者重画文章图 3 时总怎么都对不上波形？因为 **仅靠模型结构本身（“是什么反应”）绝对不足以唯一复现“如何跑出来的实验”**！

![COMBINE Archive (.omex)可复现容器规范：将SBML网络实体与SED-ML模拟协议图表指令打包成一体](assets/18-05-sedml-combine-omex-reproducibility.svg)

1. **`SBML`（系统生物学标记语言）** 只负责严谨存下“模型实体本身”：物种初始量、区室容积、守恒化学计量、速率动力学数学方程及严格物理量纲单位（`Units` 验证不可缺！）。
2. **`SED-ML`（仿真实验描述标记语言）** 负责存下“实验操作手册”：精确指定究竟选用了哪个确定性或随机算法（`KiSAO` 本体算法编号，如 `CVODE` 还是 `Gillespie`）、步长、时间窗口 `[0, 100]`、对哪几个参数做了扫描扰动以及最终输出哪个变量比值曲线。
3. **`COMBINE Archive (.omex)` 一键封装交付**：把上述 `.xml`（`SBML` 模型）、`.sedml`（实验指令）与实验校验对照表 `.csv` 打包成单一标准压缩档案 **`.omex`**——Tellurium 直接一条 `te.executeCombineArchive('paper.omex')` 即可在任何机器原封不动完美重现原论文全部数据图表（BioModels 仓库推荐金标准）（图 18-05-3）。

---

## 四、实战工作流模板：`Tellurium + Antimony` 对比确定性 `ODE` 与 `Gillespie` 随机双稳态切换

以下脚本用 `Antimony` 构建一个相互抑制的基因双稳态开关（Toggle Switch，稳态吸引子约为 `(A≈56, B≈4)` 与 `(A≈4, B≈56)` 分子/细胞），演示在低拷贝数尺度下 **确定性 `ODE` 锁死在单一吸引子**，而 **`Gillespie SSA` 捕捉到内在随机噪音驱动的自发双稳态翻转**：

```python
import numpy as np
import tellurium as te

# 1) 使用 Antimony 语法定义低拷贝数双稳态互抑网络
# 关键：使用 Gillespie 随机模拟时，所有物种量与速率常数必须采用“离散分子拷贝数”尺度，而非摩尔浓度！
antimony_model = """
model toggle_switch
  compartment cell = 1;
  species A in cell, B in cell;

  # 初始分子数（位于高 A / 低 B 吸引盆内）
  A = 40;
  B = 5;

  # 相互抑制转录合成（Hill 系数 n = 2）与一级降解
  J_prod_A: -> A; alpha1 / (1 + (B / K)^n);
  J_deg_A:  A -> ; gamma1 * A;
  J_prod_B: -> B; alpha2 / (1 + (A / K)^n);
  J_deg_B:  B -> ; gamma2 * B;

  alpha1 = 15.0; alpha2 = 15.0;
  gamma1 = 0.25; gamma2 = 0.25;
  K = 15.0; n = 2.0;
end
"""

rr = te.loada(antimony_model)

# 2) 确定性 ODE 仿真（CVODE 求解器）：始终平滑收敛至 (A≈56, B≈4)，永不发生状态跳转
rr.integrator = "cvode"
rr.integrator.relative_tolerance = 1e-8
rr.integrator.absolute_tolerance = 1e-10
res_ode = rr.simulate(0, 600, 601, selections=["time", "A", "B"])
print(f"[ODE] Final steady state: A = {res_ode[-1, 1]:.2f}, B = {res_ode[-1, 2]:.2f}")

# 3) Gillespie 随机主方程模拟（SSA）：运行多条独立随机轨迹，统计低拷贝数下的噪声自发翻转率
n_runs = 20
switched_runs = 0
for run_idx in range(n_runs):
    rr.resetToOrigin()  # 每次新轨迹必须重置物种初始值与时间！
    rr.integrator = "gillespie"
    rr.integrator.seed = 100 + run_idx
    res_ssa = rr.gillespie(0, 600, 601, selections=["time", "A", "B"])
    # 若轨迹期间出现 B > 40 且 A < 10，判定发生向另一吸引子 (Low-A / High-B) 的随机切换
    if np.any((res_ssa[:, 2] > 40) & (res_ssa[:, 1] < 10)):
        switched_runs += 1

print(f"[Gillespie SSA] Spontaneous switching observed in {switched_runs}/{n_runs} trajectories")

# 4) 导出标准 SBML Level 3 模型（结合 SED-ML 可进一步打包为 .omex 并用 te.executeCombineArchive 复现）
rr.resetToOrigin()
rr.exportToSBML("toggle_switch.xml", current=False)
```

---

## 五、常见排障自查表

| 异常现象 | 根因定位 | 排查与修正动作 |
|---|---|---|
| 运行 `rr.gillespie()` 报错或物种瞬间归零/通量异常 | 直接将摩尔浓度（如 `1e-6 mol/L`）喂给 `Gillespie`，导致整数拷贝数离散化失效 | 通过 $N = C \cdot N_A \cdot V$ 换算为整数分子个数，并同步将二阶结合速率常数按区室体积缩放为分子数尺度 |
| 多次参数扫描或重复随机轨迹时结果互相串扰 | 新一次仿真前未调用 `rr.resetToOrigin()` 或 `rr.resetAll()`，沿用了上次终点状态 | 每次变更条件或启动新轨迹前务必先重置状态；更稳妥的做法是每组实验从干净 `SBML` 重新加载 |
| 刚性多尺度生化网络运行 `CVODE` 报 `CV_TOO_MUCH_WORK` | 存在快慢跨度超过 6 个数量级的反应且默认步数上限不足或容差过松 | 显式设置 `rr.integrator.maximum_num_steps = 50000` 并收紧 `relative_tolerance / absolute_tolerance`；严禁人为截断负浓度掩盖发散 |
| 仅分享 `SBML (.xml)` 文件导致他人复现曲线走势不一致 | 缺失求解器类型（`CVODE` vs `Gillespie`）、容差、时间窗及扰动步骤记录 | 将 `SBML` 与 `SED-ML` 协议打包为标准 `COMBINE Archive (.omex)`，并在交付前用 `te.executeCombineArchive()` 实测回放一致性 |

---

## 关联关键词卡

* [动力建模生态Tellurium与Antimony_libRoadRunner](../关键词库/系统生物学与代谢建模/动力建模生态Tellurium与Antimony_libRoadRunner.md)
* [确定性常微分ODE与随机SSA模拟边界](../关键词库/系统生物学与代谢建模/确定性常微分ODE与随机SSA模拟边界.md)
* [系统生物可复现标准SBML_SEDML与COMBINE归档](../关键词库/系统生物学与代谢建模/系统生物可复现标准SBML_SEDML与COMBINE归档.md)