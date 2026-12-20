---
title: "代谢组 XCMS centWave 与 MZmine 峰提取"
aliases: ["XCMS", "centWave", "MZmine", "Obiwarp", "fillChromPeaks"]
topic: "质谱蛋白与代谢组"
updated: "2026-12-19"
---

# 代谢组 `XCMS (centWave)` 与 `MZmine` 峰提取

## 一句话本质

将仪器 `.raw` 质心化转入开放 `.mzML` 后，`XCMS (centWave)` 依严格 `ppm` 锁定连续 `ROI` 并用墨西哥帽连续小波适应性检测宽窄不一的洗脱峰（对比可视化集成 `MZmine / ADAP`）；随后经 `Obiwarp` 修正保留时间飘移并用 `fillChromPeaks` 从原始数据积分回填擦边缺失的低强度区域。

## 关联概念与延伸阅读

* [电喷雾ESI加合物同位素与CAMERA去冗余](电喷雾ESI加合物同位素与CAMERA去冗余.md)
* [代谢组PooledQC漂移校正与RSD过滤](代谢组PooledQC漂移校正与RSD过滤.md)
* 正文详解：[非靶向代谢组：`XCMS / MZmine` 峰提取、加合物去冗余与 `QC` 校正](../../15-质谱蛋白组与非靶向代谢组全流程/05-非靶向代谢组XCMS与MZmine峰提取加合物去冗余.md)