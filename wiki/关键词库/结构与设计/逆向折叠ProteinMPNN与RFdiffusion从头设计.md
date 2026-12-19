---
title: "逆向折叠 ProteinMPNN 与 RFdiffusion 从头设计"
category: "结构与设计"
aliases: ["RFdiffusion", "ProteinMPNN", "ESM-IF1", "inverse folding", "de novo protein design", "scRMSD"]
updated: "2026-12-17"
summary: "RFdiffusion 从噪声条件生成满足靶点界面的新三维蛋白骨架；ProteinMPNN 固定骨架（锁定催化/热点）逆向设计高度可溶序列；必经 AF2/ESMFold 回折筛选 scRMSD < 2.0 Å、pLDDT > 85、ipTM > 0.8。"
---

# 逆向折叠 `ProteinMPNN` 与 `RFdiffusion` 从头设计

## 一句话定义

现代 AI 从头蛋白设计遵循“**结构与序列解耦**”三步范式：**`RFdiffusion`** 扩散绘出适配靶标界面的三维主链骨架 $\to$ **`ProteinMPNN`** 执行固定骨架逆向折叠填序列 $\to$ **`AF2 / ESMFold`** 回折检查自洽度。

## 各阶段分工与工程护栏

1. **骨架扩散 `RFdiffusion`**：从预训练 `RoseTTAFold` 微调而来，可在 `Hotspot` 旁生成结合子骨架或外延活性模体（**输出常把新 binder 编为 A 链、靶标编为 B 链，须核对 `.pdb/.trb` 映射！**）。
2. **逆向折叠 `ProteinMPNN`**：推演高水溶折叠序列（可选 `--use_soluble_model` 可溶权重）；**批处理 `--jsonl_path` 模式下须同时传 `--chain_id_jsonl` 与 `--fixed_positions_jsonl`（切忌仅传 `--pdb_path_chains`），按解析后链内序号锁死活性中心！**
3. **正交重折叠门控**：例如按项目示例对 `1,000` 骨架每条采 `8` 序列（`8,000` 候选），单链骨架可用 `ESMFold/AF2` 算 `scRMSD < 2.0 Å`、`pLDDT > 85`，而**结合体界面 `ipTM > 0.8` 与跨链 PAE 须交 `AF2-Multimer / AF3` 评估**，最终精选示例 `50–150` 条送基因合成！

## 延伸阅读

* `RFdiffusion + ProteinMPNN` 实战骨架：[06. 理性蛋白功能设计与突变效应评估闭环 · 第 1、4 节](../../08-蛋白质结构预测与功能设计/06-理性蛋白功能设计与突变效应评估闭环.md)
* 关联词条：[自洽筛选 scRMSD 与 DMS 高通量实验验证](自洽筛选scRMSD与DMS高通量实验验证.md) · [复合体界面评估 ipTM 与构象异质性](复合体界面评估ipTM与构象异质性.md)
