---
title: "确定性常微分 ODE 与随机 SSA 模拟边界"
aliases: ["ODE", "SSA", "Gillespie", "Stochastic simulation", "Intrinsic noise"]
topic: "系统生物学与代谢建模"
updated: "2026-12-19"
---

# 确定性常微分 `ODE` 与随机 `SSA` 模拟边界

## 一句话本质

当分子拷贝极高（`N >> 100–1,000`）时，波动相对微弱，`ODE` 平滑曲线极其精准；但面临细菌 `1–2` 拷贝质粒 DNA 与仅存 `5–20` 条 mRNA 的基因开关时，连续 `ODE` 单一均线完全掩盖双峰噪音自发跳变！此时必切为以离散整数计分子数的 **`Gillespie SSA` 随机主方程模拟**（忌混用浓度与分子数速率单位）。

## 关联概念与延伸阅读

* [动力建模生态Tellurium与Antimony_libRoadRunner](动力建模生态Tellurium与Antimony_libRoadRunner.md)
* [系统生物可复现标准SBML_SEDML与COMBINE归档](系统生物可复现标准SBML_SEDML与COMBINE归档.md)
* 正文详解：[动态生化网络：`SBML / Antimony` 建模与 `Tellurium` 仿真](../../18-系统生物学与代谢通量建模/05-动态生化网络SBML_Antimony建模与Tellurium仿真.md)