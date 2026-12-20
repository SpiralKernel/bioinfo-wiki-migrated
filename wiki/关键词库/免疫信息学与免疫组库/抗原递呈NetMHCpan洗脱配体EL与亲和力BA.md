---
title: "抗原递呈 NetMHCpan 洗脱配体 EL 与亲和力 BA"
aliases: ["NetMHCpan-4.1", "Reynisson 2020", "Eluted Ligand", "EL", "BA", "NNAlign_MA"]
topic: "免疫信息学与免疫组库"
updated: "2026-12-20"
---

# 抗原递呈 `NetMHCpan` 洗脱配体 `EL` 与亲和力 `BA`

## 一句话本质

老派仅看体外多肽结合常数（`BA`, `IC50`）忽略了细胞内源加工限制。`NetMHCpan-4.1`（Reynisson 等, *Nucleic Acids Res* 2020）集成质谱活体细胞膜洗脱天然配体（`EL`）数据并靠 `NNAlign_MA` 反卷积多等位谱，使 **`EL` 得分**同时涵盖蛋白酶体切割、TAP 转运与细胞膜稳态呈现全流程概率。

## 关联概念与延伸阅读

* [MHC结合百分位秩PercentileRank强弱阈值](MHC结合百分位秩PercentileRank强弱阈值.md)
* [新抗原差亲和指数DAI与MHC蛋白酶体加工](新抗原差亲和指数DAI与MHC蛋白酶体加工.md)
* 正文详解：[`pMHC` 递呈预测：`NetMHCpan-4.1` `EL %Rank` 与新抗原排序](../../19-免疫信息学与适应性免疫组库/04-pMHC递呈NetMHCpan41_EL百分位秩与新抗原排序.md)