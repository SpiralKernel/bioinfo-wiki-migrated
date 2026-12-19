---
title: "AlphaFold2 演化矩阵 Evoformer 与 AF3 扩散"
category: "结构与设计"
aliases: ["AlphaFold2", "AlphaFold3", "ColabFold", "Evoformer", "IPA", "Pairformer", "Diffusion"]
updated: "2026-12-17"
summary: "AF2 通过 Evoformer 交叉更新共演化 MSA 与残基配对几何表示并借助 SE(3) 等变 IPA 预测单链/多聚体；AF3 缩减 MSA 并用 Pairformer 与全原子 Diffusion 模块直接兼容小分子、核酸与修饰共折叠。"
---

# `AlphaFold2` 演化矩阵 `Evoformer` 与 `AF3` 扩散

## 一句话定义

**`AlphaFold2`** 利用共演化多序列比对（`MSA`）与残基距离图在 **`Evoformer`** 中交叉提纯几何约束并输出刚体坐标；**`AlphaFold3`** 则进化为轻量 **`Pairformer` + 全原子条件扩散（`Diffusion`）**，统一建模蛋白、DNA/RNA、配体与离子共折叠复合物。

## 两代架构跃迁对比

| 维度 | `AlphaFold2 / ColabFold` | `AlphaFold3` |
|---|---|---|
| **信息核心引擎** | `MSA` 轨道 + Pair 轨道重度交织 48 层 `Evoformer` | 简化 `MSA`，强化两两关系 **`Pairformer`** |
| **三维构建模块** | **`IPA`（Invariant Point Attention）** 基于刚体骨架三角架迭代 | **全原子 `Diffusion` 去噪模块**（原生覆盖任意重原子与配体分子） |
| **典型误用警示** | 多聚体同样须核查 `ipTM` 而非 `pTM`；`MSA` 为空时精度下降 | 扩散采样具有随机性须设多 Seed 验证；在极无序 IDR 区域仍可能偶发幻觉出虚假螺旋！ |

## 延伸阅读

* 架构详图与 `ColabFold` 实战命令：[02. AlphaFold 原理与置信度 pLDDT 和 PAE 解构 · 第 1、4 节](../../08-蛋白质结构预测与功能设计/02-AlphaFold原理与置信度pLDDT和PAE解构.md)
* 关联词条：[置信度 pLDDT 区间与 PAE 相对误差矩阵](置信度pLDDT区间与PAE相对误差矩阵.md) · [复合体界面评估 ipTM 与构象异质性](复合体界面评估ipTM与构象异质性.md)
