---
title: "系统生物可复现标准：SBML、SED-ML 与 COMBINE 归档"
aliases: ["SBML", "SED-ML", "COMBINE Archive", "omex", "KiSAO"]
topic: "系统生物学与代谢建模"
updated: "2026-12-19"
---

# 系统生物可复现标准：`SBML`、`SED-ML` 与 `COMBINE` 归档

## 一句话本质

仅有模型文件无法保证他人在另一台计算机跑出同条仿真曲线。行业金规范将描述物种方程与物理单位的 **`SBML`**、写清算法编号（`KiSAO`）、步长、扫描扰动及出图指令的仿真协议 **`SED-ML`** 连同校准实验数据一并打包成标准容器 **`COMBINE Archive (.omex)`**，实现跨平台一键精确重现。

## 关联概念与延伸阅读

* [动力建模生态Tellurium与Antimony_libRoadRunner](动力建模生态Tellurium与Antimony_libRoadRunner.md)
* [确定性常微分ODE与随机SSA模拟边界](确定性常微分ODE与随机SSA模拟边界.md)
* 正文详解：[动态生化网络：`SBML / Antimony` 建模与 `Tellurium` 仿真](../../18-系统生物学与代谢通量建模/05-动态生化网络SBML_Antimony建模与Tellurium仿真.md)