---
title: "13C 同位素代谢流分析（13C-MFA）与 EMU 基本代谢单元算法"
topic: "18-系统生物学与代谢通量建模"
updated: "2026-12-19"
---

# `04｜13C 同位素代谢流分析（13C-MFA）`与 `EMU` 基本代谢单元算法

> **本篇定位**：普通代谢组只能测出某中间物“静态池子装了多少毫升”，却看不出“流过这根水管的是每小时 1 升的死水还是每秒 100 升的奔流”！与此同时，纯靠外部营养消耗做 `FBA` 也永远拆不开细胞内并行的两条通路或正逆双向快速交换。**`13C-MFA`** 喂给活细胞特定位置带重碳标记的葡萄糖，凭借质谱高精度称量产物的 **质量同位素异构体分布（`MID`）**——配合 **Antoniewicz (2007) 革命性的 `EMU` 降维算法**，把无法直接肉眼观测的胞内绝对反应通量精确测量出来。

---

## 一、为什么 `FBA` 算不清平行途径与双向可逆交换？`13C` 质谱裂分怎么破局？

假设 `[1,2-13C2]-葡萄糖`（只在第 1、2 号碳位置挂了两个重 `13C` 原子，其余 4 个都是普通 `12C`）进入活细胞代谢，直面两条同样生成 `3-磷酸甘油醛/丙酮酸` 的核心分岔路口（图 18-04-1）：

![1,2-13C2葡萄糖经EMP糖酵解产出M+2丙酮酸vs经磷酸戊糖途径PPP脱去1号碳产生M+1丙酮酸精确拆解平行通路比](assets/18-04-13c-isotopomer-splitting-parallel-pathways.svg)

1. **走糖酵解（`EMP`）通道**：6 碳链一刀劈成两半，前半截直接变成带着完整 1、2 号双 `13C` 的 **`M+2` 丙酮酸**（加上后半截未标记 `M+0`）。
2. **走氧化磷酸戊糖（`oxPPP`）通道**：氧化脱羧步骤（经 **6-磷酸葡萄糖酸脱氢酶** 催化）会把最顶端的 **第 1 号标记碳（C1）作为 `CO2` 切掉吹走！** 于是原本剩下的骨架再绕回来形成丙酮酸时，只剩孤零零 **1 颗 `13C`（产生特征的 `M+1` 丙酮酸！）**。
3. **直观区分内部相对分流比例**：只需要把细胞拿去 **`GC-MS / LC-MS`**（经天然丰度校正 `Natural Abundance Correction`）直接量出丙酮酸/乳酸里 `M+1` 与 `M+2` 质量的 **质量同位素分布（`MID`, Mass Isotopomer Distribution）**，即可直接区分糖酵解与 `oxPPP` 的**相对分流比例**（而要进一步得到各反应的**绝对通量值**，仍需联合底物摄取/产物分泌速率与完整 `MID` 拟合）；同样原理对反向循环与不可见双向交换通量（Forward vs Backward Exchange Flux）也具有极强分辨力。

---

## 二、突破维度灾：`EMU`（Elementary Metabolite Units，Antoniewicz 2007）分解框架

直接用数学方程描述网络内每个分子上可能出现的“标记组合（Isotopomers）”曾是计算噩梦！一个含 $k$ 个碳原子的代谢物拥有高达 $2^k$ 种位置异构体组合（6 碳葡萄糖就有 $2^6=64$ 种、16 碳棕榈酸就飙升至 $2^{16}=65,536$ 种，一个几十个反应的中心碳网络需要同时联立 **数万甚至数百万个非线性平衡方程** 去套参数拟合，算力完全崩盘！）。

**Maciek Antoniewicz 等（*Metabolic Engineering* 2007）** 发明的 **`EMU`（基本代谢单元）框架** 将其进行了降维打击（图 18-04-2）：

![EMU基本代谢单元分解架构图：从目标质谱观测片段反向追踪仅需参与的最小碳原子子集网络按尺寸解耦求解](assets/18-04-antoniewicz-emu-decomposition.svg)

1. **核心数学洞见——只算为了解释实测质谱片段真正需要的“最小原子子集”！**
   * 一个完整 **`EMU`** 定义为某特定代谢物内部“特定若干个任意组合的碳原子子集”。如果在本次质谱实验里你只测定了丙酮酸的 `C1-C2-C3` 与丝氨酸全片段 `MID`，那些与生成这两个小目标碎片在原子映射拓扑上毫不相干的长链组合碳排列，根本无需全部显式跟踪！
2. **反向图追踪（Graph Decomposition）与按尺寸自底向上级联解耦（Size Decoupling）**：
   * 算法从质谱实际测到的测量 `EMU` 出发沿着生物化学 **原子转移映射表（Atom Transitions）** 逆流向回寻找全部前体父代 `EMU`，随后按该 `EMU` 所包含的原子个数（Size 1, Size 2, Size 3...）把庞大系统拆解成按尺寸**自底向上级联解耦**的低维线性子方程体系（而非各尺寸层完全孤立并行）：
   * 每一高阶尺寸层通过低阶 `EMU` 质量分布向量的**柯西卷积（Cauchy product / convolution）**耦合依赖低阶计算结果，逐层向上递推——最终将成千上万甚至百万级的同位素方程 **猛砍压缩几个数量级至区区几十至几百个低维子变量（运算速度加速百至上千倍）**！
   * 正是 **`EMU` 引擎** 奠定了如今全部主流软件（如 **`INCA`、`Metran`、`OpenFLUX2`**）以及多核素同时追踪（`13C + 2H + 15N`）的运算底座！

---

## 三、非稳态动力学示踪 **`INST-MFA`** 与同位素库池稀释防坑

经典稳态 `13C-MFA` 假设细胞已吸收标记物足够长时间，令胞内代谢物全部达到 **同位素稳态（Isotopic Steady State）**（一般哺乳动物细胞需数小时至 24h）。但有些系统压根等不到这一步：

![同位素非稳态INST-MFA追踪极快标记爬坡曲线测量代谢物池大小及防范外部未标记血清稀释与死区假慢](assets/18-04-inst-mfa-nonstationary-pools.svg)

1. **何时必须上非稳态 **`INST-MFA`**（Isotopically Nonstationary MFA）？**
   * ① **光自养生物（蓝藻/植物叶片）**：以 `13CO2` 作唯一碳源时，如果真等到全网进入稳态，所有碳位置都会均一变成全 `100%` `13C` —— 所有途径信息瞬间归零消失！只有在引入标记后的 **`几秒到几分钟极早时间序列（Time-course）`** 里抓拍各下游池爬坡动力学曲线才看得清路径；
   * ② 细胞倍增慢或中心池子太大，无法耗完内源未标储备。`INST-MFA` 用一阶常微分方程组（`ODEs`）求解各 `EMU` 瞬时爬坡轨迹，从而同步测量到 **“反应通量 $v$”与“胞内代谢物绝对池大小 $C$”的比值动力学**。
2. **常见实验/拟合防坑线**：
   * 务必在结果转换前执行严格的 **天然重同位素丰度校正（去除自然界 1.1% 的 `13C` 与 `N/O/Si` 衍生剂同位素基底）**；
   * 若体系出现未代谢活跃亚细胞器隔室或外部胎牛血清里带着大量未标记氨基酸/葡萄糖稀释进胞内，在模型中必须加设“未标记外源稀释汇入或静止无效池参数（Dilution / Inactive Pool Fraction）”再进行 **卡方拟合优度检验（`χ²` Goodness-of-Fit, $\chi^2$）**！

---

## 四、实战工作流模板：天然同位素丰度校正、`oxPPP / EMP` 相对分流初估与 `EMU` 拟合衔接

### 1. Python 演示：天然 $^{13}\text{C}$ 校正矩阵 + `[1,2-13C2]-葡萄糖` 丙酮酸 `M+1 / M+2` 分流估算

```python
import numpy as np
from math import comb
from scipy.optimize import nnls

def build_carbon_correction_matrix(n_carbons: int, p13: float = 0.0107) -> np.ndarray:
    """构建 n 碳分子的天然 13C 丰度校正矩阵 L，满足 m_obs = L @ m_true。"""
    L = np.zeros((n_carbons + 1, n_carbons + 1), dtype=float)
    for j in range(n_carbons + 1):          # j: 真实示踪剂标记的 13C 原子数
        unlabeled = n_carbons - j
        for i in range(j, n_carbons + 1):   # i: 质谱观测到的总质量偏移 M+i
            k = i - j                       # k: 来自天然丰度的额外 13C 原子数
            L[i, j] = comb(unlabeled, k) * (p13 ** k) * ((1.0 - p13) ** (unlabeled - k))
    return L

def correct_natural_abundance(m_obs: np.ndarray, n_carbons: int) -> np.ndarray:
    """使用非负最小二乘 (NNLS) 求解真实示踪剂 MID，避免噪声引起负占比。"""
    L = build_carbon_correction_matrix(n_carbons)
    m_true, _ = nnls(L, m_obs / np.sum(m_obs))
    return m_true / np.sum(m_true)

# 示例：LC-MS 实测丙酮酸 (C3H4O3, n_carbons=3) 原始质量同位素峰 [M+0, M+1, M+2, M+3]
# （注：若为 GC-MS TBDMS/TMS 衍生化数据，须计入 Si/O/N/H 杂原子，推荐直接调用 IsoCor 或 AccuCor）
pyruvate_obs = np.array([0.521, 0.068, 0.402, 0.009])
pyruvate_mid = correct_natural_abundance(pyruvate_obs, n_carbons=3)
print("Corrected Pyruvate MID [M+0..M+3]:", np.round(pyruvate_mid, 4))

# 在 [1,2-13C2]-葡萄糖示踪下（无 PGI 回流一阶近似）：
# - 1 mol Glc 经 EMP 产 1 mol M+2 + 1 mol M+0 丙酮酸
# - 3 mol Glc 经 oxPPP 脱去 C1-CO2 后，经非氧化 PPP 重排产 1 mol M+1 + 1 mol M+2 + 3 mol M+0 丙酮酸
# 由此导出相对分流比：f_oxPPP = 3*(M+1) / ((M+2) + 2*(M+1))
m1, m2 = pyruvate_mid[1], pyruvate_mid[2]
f_oxppp = (3.0 * m1) / (m2 + 2.0 * m1)
f_emp = 1.0 - f_oxppp
print(f"Estimated relative split (1st-order no-recycling): oxPPP = {f_oxppp:.1%}, EMP = {f_emp:.1%}")
```

### 2. 从“相对分流初估”升级为“绝对胞内通量”：衔接 `IsoCor` + `INCA / OpenFLUX2` EMU 拟合

```bash
# 步骤 A：GC-MS / 高分辨 LC-MS 全元素天然丰度校正（含 Si/O/N/H 衍生基团）
# isocorcli measurements.tsv -M Metabolites.dat -D Derivatives.dat -I Isotopes.dat -t 13C

# 步骤 B：将校正后的多代谢物 MID（丙酮酸、乳酸、丝氨酸、柠檬酸、谷氨酸等）与外部实测摄取/分泌速率
# （v_glc_uptake, v_lac_secretion, v_gln_uptake, 生长速率 μ）共同输入 EMU 引擎：
#   1) 定义带精确碳原子转移映射表的反应网络（例如 EMP: Glc(abcdef) -> DHAP(cba) + GAP(def);
#      oxPPP: G6P(abcdef) -> Ru5P(bcdef) + CO2(a)）
#   2) 在 INCA (MATLAB) 或 OpenFLUX2 中运行多起点非线性最小二乘 EMU 拟合（如 50-100 次随机重启）
#   3) 核验全局拟合优度 χ² 落入 95% 自由度置信区间，并用参数延续/蒙特卡洛导出每条绝对通量的 95% CI
```

> **方法论红线**：上方的 `M+1 / M+2` 解析公式属于**无循环一阶快速初估**，仅用于判断 `oxPPP / EMP` 相对趋势；真实细胞普遍存在 `PGI`（`F6P ↔ G6P`）双向回流与 `TKT/TAL` 可逆重排，**唯有联合外部摄取/分泌速率与完整原子转移表送入 `INCA / OpenFLUX2` 执行全局 EMU 拟合，才能获得可发表的绝对代谢通量及 95% 置信区间**。

---

## 五、常见排障自查表

| 异常现象 | 根因定位 | 排查与修正动作 |
|---|---|---|
| 天然丰度校正后出现负的同位素占比（如 `M+3 = -0.02`） | 直接矩阵求逆 $L^{-1} m_{\text{obs}}$ 放大了低丰度峰基线噪音或杂峰误差 | 改用非负最小二乘（`NNLS`）约束求解，并回查质谱提取离子流（EIC）排除共洗脱干扰峰 |
| GC-MS 衍生化代谢物只用纯碳校正后 `M+1 / M+2` 依然虚高 | 遗漏了 TBDMS/TMS 衍生试剂引入的大量天然重 `Si`、`O`、`N`、`H` 同位素背景 | 改用 `IsoCor` 或 `AccuCor` 传入完整衍生后化学式与仪器分辨率参数进行全元素校正 |
| `INCA / OpenFLUX2` 全局 EMU 拟合卡方检验 $\chi^2$ 严重超标 | 未建模外源未标记血清稀释（Dilution）、惰性隔室池（Inactive Pool）或关键可逆交换反应（如 `PGI` / 苹果酸酶） | 检查残差最大的特定代谢物片段，在网络中补充稀释参数与可逆交换反应，并核查质谱技术重复标准差是否低估 |
| `M+1 / M+2` 经验比值估算的 `oxPPP` 与完整 EMU 拟合结果偏差显著 | 细胞存在强 `F6P → G6P` 多次循环（碳二次脱羧）或非氧化 PPP 双向重排 | 放弃单指标经验比值，增补 `R5P / S7P / F6P` 片段并依赖完整 `EMU` 网络解算绝对通量 |

---

## 关联关键词卡

* [同位素示踪13CMFA解析平行途径与可逆通量](../关键词库/系统生物学与代谢建模/同位素示踪13CMFA解析平行途径与可逆通量.md)
* [基本代谢单元EMU分解降维算法Antoniewicz](../关键词库/系统生物学与代谢建模/基本代谢单元EMU分解降维算法Antoniewicz.md)
* [动态非稳态INST_MFA与同位素库池稀释效应](../关键词库/系统生物学与代谢建模/动态非稳态INST_MFA与同位素库池稀释效应.md)