---
title: "RNA 语言模型 RiNALMo 与低字母熵共变瓶颈"
aliases: ["RiNALMo", "RNA-FM", "Shannon Entropy", "Wobble Pair", "Secondary Structure"]
topic: "生物大模型"
updated: "2026-12-19"
---

# RNA 语言模型 RiNALMo 与低字母熵共变瓶颈

## 一句话本质

相比 `20` 种氨基酸（香农信息熵 `4.32 bits`），仅有 `4` 种核苷酸的 RNA 理论字母信息熵跌至 `2.00 bits` 且多达 `37.5%` 随机二元组均能形成 `AU / GC / GU` 配对，令传统共变信号充满杂波；`RiNALMo` 通过千万级无监督多数据库预训练突破未见 RNA 家族二级结构跨家族泛化。

## 瓶颈根源与新模型突破

1. **为什么核酸容易“假共变（Spurious Covariation）”？**
   随机两条 `RNA` 序列碰撞凑出 `AU, UA, GC, CG, GU, UG` 六对配对占全部 16 种组合的 **`6 / 16 = 37.5%`**！在浅家族序列比对（MSA）中纯随机噪声也能生成海量伪发夹信号。
2. **`RNA-FM` → `RiNALMo`（Penić 等, *Nat Commun*, 2025）**：
   `RiNALMo` 将模型扩展至数百兆参数（`650M` 级别）并在高度去冗余的大型泛 ncRNA 语料训出普适氢键配对物理规则，在严苛的**跨家族留出（Inter-family split）**二级结构测试上打破早期监督模型仅会“死背训练集 RNA 家族折纸”的局限。

## 关联概念与延伸阅读

* [剪接预测网络 SpliceAI 万碱基窗与 Pangolin 组织特异](剪接预测网络SpliceAI万碱基窗与Pangolin组织特异.md)
* [RNA 结构调控预测与湿实验 rMATS 边界对比](RNA结构调控预测与湿实验rMATS边界对比.md)
* 跨章延伸：[RNA 语言模型、剪接调控与结构预测 SpliceAI 与 RiNALMo](../../11-生物基础模型与Transformer应用/03-RNA语言模型剪接调控与结构预测SpliceAI与RiNALMo.md)
