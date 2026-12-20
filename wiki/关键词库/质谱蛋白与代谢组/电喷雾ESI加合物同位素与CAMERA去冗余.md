---
title: "电喷雾 ESI 加合物、同位素与 CAMERA 去冗余"
aliases: ["ESI Adducts", "CAMERA", "In-source fragmentation", "13C isotope"]
topic: "质谱蛋白与代谢组"
updated: "2026-12-19"
---

# 电喷雾 `ESI` 加合物、同位素与 `CAMERA` 去冗余

## 一句话本质

同一中性小分子在 `ESI` 源内会同时产生 `[M+H]+`、`[M+Na]+`、`[M+K]+`、`[M+NH4]+`、`¹³C` 天然同位素及源内脱水裂解共 `10+` 派生峰，令两万个 `Feature` 虚胖十倍。`CAMERA / RAMClustR` 按严密一致的 `RT` 与样本间峰高线性相关（`r > 0.85`）配对质量差并拢成单一组分，防止对同一分子反复做多重显著检验。

## 关联概念与延伸阅读

* [代谢组XCMS_centWave与MZmine峰提取](代谢组XCMS_centWave与MZmine峰提取.md)
* [代谢组PooledQC漂移校正与RSD过滤](代谢组PooledQC漂移校正与RSD过滤.md)
* 正文详解：[非靶向代谢组：`XCMS / MZmine` 峰提取、加合物去冗余与 `QC` 校正](../../15-质谱蛋白组与非靶向代谢组全流程/05-非靶向代谢组XCMS与MZmine峰提取加合物去冗余.md)