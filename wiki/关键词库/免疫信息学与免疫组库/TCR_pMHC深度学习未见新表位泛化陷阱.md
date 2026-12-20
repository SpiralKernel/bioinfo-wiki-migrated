---
title: "TCR-pMHC 深度学习：未见新表位泛化陷阱"
aliases: ["TCR-pMHC prediction", "Unseen epitope barrier", "Data leakage", "AUC 0.55"]
topic: "免疫信息学与免疫组库"
updated: "2026-12-20"
---

# `TCR-pMHC` 深度学习：未见新表位泛化陷阱

## 一句话本质

公共数据库 90% 以上正样本堆在几十个热门病毒熟脸肽段。若随意做随机 80/20 划分训练集刷出看似惊艳的 `AUC 0.95`，一旦严格改为 **Unseen-Epitope Split（测试全新癌突变表位）**，所有纯序列 AI 模型性能统统塌缩至 **`AUC ~ 0.50–0.62`** 近随机线——不可代实验验证全新 `TCR` 配对！

## 关联概念与延伸阅读

* [TCR特异性聚簇GLIPH2局部模体与百万级扩展](TCR特异性聚簇GLIPH2局部模体与百万级扩展.md)
* [TCR结构距离TCRdist与CDR123元克隆型](TCR结构距离TCRdist与CDR123元克隆型.md)
* 正文详解：[`TCR` 特异性聚类 `GLIPH2` 与 `TCRdist` 及未见表位墙](../../19-免疫信息学与适应性免疫组库/05-TCR特异性聚类GLIPH2与TCRdist及未见表位墙.md)