---
title: "反转录模板切换假剪接（RT-Switching）"
aliases: ["RT-Switching", "Template Switching", "Direct Repeats", "Non-canonical splice"]
topic: "全长异构体与表观转录"
updated: "2026-12-19"
---

# 反转录模板切换假剪接（`RT-Switching`）

## 一句话本质

反转录酶遇 RNA 发卡或相邻 `4–10 bp` 短同向直接重复（`Direct Repeats`）时会跨环抄近路跳过整块外显子内部片段，比对到参考基因组后硬造出毫无规范 `GT-AG` 信号的全新假“内含子”。`SQANTI3` 自动扫描 `RTS` 重复序列配对规范二核苷酸及短读覆盖支持一键清除这类假剪接。

## 关联概念与延伸阅读

* [SQANTI3四类剪接分类FSM_ISM_NIC_NNC](SQANTI3四类剪接分类FSM_ISM_NIC_NNC.md)
* [长读长转录本定量IsoQuant内含子图与Bambu](长读长转录本定量IsoQuant内含子图与Bambu.md)
* 正文详解：[长读长转录本定性与伪影筛查：`SQANTI3`、`IsoQuant` 与 `FLAIR`](../../17-全长异构体与表观转录组/02-长读长转录本定性与剪接伪影SQANTI3_IsoQuant_FLAIR.md)