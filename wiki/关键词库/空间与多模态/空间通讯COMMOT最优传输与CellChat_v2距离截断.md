---
title: "空间通讯 COMMOT 最优传输与 CellChat v2 距离截断"
aliases: ["COMMOT", "CellChat v2", "Unbalanced OT", "Spatial CCC"]
topic: "空间与多模态"
updated: "2026-12-17"
---

# 空间通讯 COMMOT 最优传输与 CellChat v2 距离截断

## 一句话本质

脱离物理距离约束的传统单细胞细胞通讯分析会产生跨组织隔室“隔空连线”；`COMMOT` 将多配受体竞争分配建模为带距离截止的非平衡最优传输，而 `CellChat v2` 在距离核衰减中引入 `interaction.range` 与 `contact.range` 物理截断参数，使互作打分回到真实微米尺度。

## 核心机制与参数边界

1. **`COMMOT`：集体制约竞争性最优传输（Cang 等, *Nat Methods*, 2023）**：
   * 在整个信号通路内同时建模所有竞争配受体，单个细胞分泌的有限配体总量无法同时无限供给无数接收细胞；
   * 距离代价阈值 `dis_thr` 硬性封锁超距连线：例如设置 `dis_thr = 50`（µm）时，相距 `20 µm` 的旁分泌细胞对允许通讯，而相距 `120 µm` 的远隔细胞传输通量严格截断为零；并通过 `heteromeric=True, heteromeric_rule="min"` 受限多聚体受体最稀缺亚基。
2. **`CellChat v2`：显式空间因子与接触模式切换（Jin 等, *Nat Protoc*, 2025）**：
   * `createCellChat(..., datatype="spatial", spatial.factors=...)` 需校准坐标尺度 `ratio` 与点容差 `tol`；源码 `computeCommunProb` 默认参数为 `interaction.range = 250`（µm）、`scale.distance = 0.01`、`k.min = 10` 与 `contact.range = NULL`；
   * 当开启 `contact.dependent = TRUE` 剖析 Notch 等膜接触通讯时，必须切忌沿用默认的 `250 µm` 分泌扩散阈值——高分辨单细胞原位成像设置 `contact.range ~ 10 µm`，而传统 `100 µm` 间隔 Visium 平台只能使用 `~ 100 µm` 代表相邻 Spot 容差而非真实单细胞物理膜接触。

## 实战排雷红线

- **先验单位一致性检查**：运行任何空间通讯工具前核对 `obsm["spatial"]` 的单位（像素 vs 微米），否则 `dis_thr = 50` 在像素坐标（如 `0.25 µm/px`）上实际变成仅 `12.5 µm`，直接截断大量有效旁分泌。
- **与分割溢漏联动排除假接触**：如果 `CellChat v2` 报告紧密相邻的 `T 细胞` 与 `肿瘤细胞` 在膜接触通路上呈极端高分，务必回查该位置是否存在 DAPI 扩核分割溢漏造成的配受体转录本虚假互渗。

## 关联概念与延伸阅读

* [细胞分割 Cellpose_Baysor_Proseg 与边界溢漏污染](细胞分割Cellpose_Baysor_Proseg与边界溢漏污染.md)
* [多视野空间归因 MISTy 局域与远距效应](多视野空间归因MISTy局域与远距效应.md)
* [细胞微生态 NicheCompass 基因程序与结构域界定](细胞微生态NicheCompass基因程序与结构域界定.md)
* 跨章延伸：[空间细胞通讯、配受体推断与细胞微生态（Niche）建模](../../10-空间组学与单细胞多模态整合/05-空间细胞通讯配受体推断与细胞微生态Niche建模.md)
