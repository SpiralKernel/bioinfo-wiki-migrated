---
title: "代谢组 Pooled QC 漂移校正与 RSD 过滤"
aliases: ["Pooled QC", "LOESS", "SERRF", "QC-RLSC", "RSD 30%"]
topic: "质谱蛋白与代谢组"
updated: "2026-12-19"
---

# 代谢组 `Pooled QC` 漂移校正与 `RSD` 过滤

## 一句话本质

长序列非靶向进样时离子源污染引发严重信号漂移。上机必随机打乱组别并每隔 `6–10` 针贯序插入全样本混标 `Pooled QC` 与空白 `Blank`，靠 `LOESS / SERRF` 回归拟合时间漂移曲线回调真实样品信号，并强制剔除 `Blank` 倍比不足或 `QC RSD > 20%–30%` 的不稳特征。

## 关联概念与延伸阅读

* [代谢组XCMS_centWave与MZmine峰提取](代谢组XCMS_centWave与MZmine峰提取.md)
* [电喷雾ESI加合物同位素与CAMERA去冗余](电喷雾ESI加合物同位素与CAMERA去冗余.md)
* 正文详解：[非靶向代谢组：`XCMS / MZmine` 峰提取、加合物去冗余与 `QC` 校正](../../15-质谱蛋白组与非靶向代谢组全流程/05-非靶向代谢组XCMS与MZmine峰提取加合物去冗余.md)