---
title: "PAML codeml 枝位点检验与 MSA 假阳性"
category: "序列与演化"
aliases: ["PAML", "codeml", "branch-site model", "HyPhy RELAX", "alignment artifact", "BEB"]
updated: "2026-12-16"
summary: "Branch-site Model A (Test 2) 用 fix_omega=1, omega=1 vs fix_omega=0 做 LRT 并经目标集合 BH-FDR 控制；两枝估计差异不能直接证伪正选择或确证松弛，须以 HyPhy RELAX 检验强度系数 K；错位 gap 是假阳性元凶。"
---

# `PAML codeml` 枝位点检验与 `MSA` 假阳性

## 一句话定义

**`codeml` 枝–位点模型 A（Test 2）** 检验预先标注的目标前景演化枝上是否存在部分密码子位点呈现 $\omega_2 > 1$；必须配合严格的密码子无移码对齐质量审查、多重检验校正以及 **`HyPhy RELAX`**（区分选择强度变化方向，注意不能替代理性比对检查排除错位伪迹）。

## 四大检验区分与假阳性排雷

| 混淆类型 / 陷阱 | 常见错误表述 | 严谨科研规范 |
|---|---|---|
| **分支模型 $\omega_1 = 0.45 > \omega_0 = 0.12$** | 写成“前景物种该基因经历了显著正选择（或仅凭此即断言放松）” | 只说明前景平均估计高于背景；需用 **`HyPhy RELAX`** 检验 $K=1$（显著时 $K<1$ 示松弛、$K>1$ 示强化） |
| **比对错位与末端预测截断** | 直接拿批量输出的 `P < 0.05` 基因发文章 | 全基因组正选择富集常源自局部未对准 gap！务必在基因 LRT 显著后目视核查全比对与 `BEB (> 0.95)` 位点质量 |
| **10,000 基因全组扫描不校正** | 报出 `~500` 个未校正 `P < 0.05` 假阳性 | 必须对全扫描基因（及多前景组合）LRT 的 $P$ 值执行 **`BH-FDR`** 校正 |
| **树文件未标 `#1` 或误设 `cleandata=1`** | 跑 `model=2` 忘了给前景枝标 `#1`；用 `cleandata=1` 删丢关键位点（`cleandata=1` 删掉的是**含缺失或空位整列位点**） | 树文件严格加 `#1` 标签（`HyPhy` 另标 `{Foreground}/{Reference}`）；批扫给每模型建独立目录防覆盖 `rst/mlc` |

## 延伸阅读

* `codeml` 控制卡参数与 `HyPhy` 命令：[06. 分子演化选择压力 dN/dS 与基因家族扩张 · 第 2、4 节](../../06-序列比对组装与分子演化/06-分子演化选择压力dNdS与基因家族扩张.md)
* 关联词条：[选择压力 dN/dS 与 Nei–Gojobori 路径](选择压力dNdS与Nei_Gojobori路径.md) · [多重检验校正 FWER 与 BH-FDR](../统计与实验设计/多重检验校正FWER与BH_FDR.md)
