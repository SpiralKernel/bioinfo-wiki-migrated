---
title: "动力建模生态：Tellurium 与 Antimony / libRoadRunner"
aliases: ["Tellurium", "Choi 2018", "Antimony", "libRoadRunner", "LLVM JIT", "CVODE"]
topic: "系统生物学与代谢建模"
updated: "2026-12-19"
---

# 动力建模生态：`Tellurium` 与 `Antimony / libRoadRunner`

## 一句话本质

`Tellurium`（Choi 等, *BioSystems* 2018）告别繁琐手工 XML：人类可读 DSL 语言 **`Antimony`** 几行即可写成生化动力网络并互转标准 `SBML`；底层 **`libRoadRunner`** 利用 `LLVM` 即时（JIT）编译为原生机器码运行刚性求解器 `CVODE` 与 `Gillespie` 随机模拟，速度超越纯 Python 解释器数百倍。

## 关联概念与延伸阅读

* [确定性常微分ODE与随机SSA模拟边界](确定性常微分ODE与随机SSA模拟边界.md)
* [系统生物可复现标准SBML_SEDML与COMBINE归档](系统生物可复现标准SBML_SEDML与COMBINE归档.md)
* 正文详解：[动态生化网络：`SBML / Antimony` 建模与 `Tellurium` 仿真](../../18-系统生物学与代谢通量建模/05-动态生化网络SBML_Antimony建模与Tellurium仿真.md)