---
title: "蛋鸡肝 VTG 转录偏斜与有核红细胞 scRNA 陷阱"
aliases: ["VTG compositional bias", "Nucleated RBC", "HBA1", "HBAD", "SoupX"]
topic: "蛋鸡遗传育种"
updated: "2026-12-19"
---

# 蛋鸡肝 `VTG` 转录偏斜与有核红细胞 `scRNA` 陷阱

## 一句话本质

鸡组学存在两颗“照搬人鼠脚本必炸”的地雷：1）**开产期母鸡肝脏**受雌激素驱动，极少数卵黄基因（`VTG / APOVLDLII`）即吞掉文库过半 reads 引发普通标准化下的“全面假下调”；2）**鸟类成熟红细胞有核且高表达 `HBA1 / HBAD`**，极易淹没 `scRNA-seq / snRNA-seq` 并制造全液滴背景 Soup 污染。

## 标准排雷操作

1. **肝脏偏斜校正**：引入等量 `ERCC` Spike-in 或剥离高表达 `VTG/APOVLDLII` 子集计算稳健 `sizeFactor`，严防误把脂肪肝/高产母鸡代谢看家基因判成全局下调。
2. **有核红细胞剔除**：放弃常规哺乳动物 `ACK` 裂解液（改用禽源 Ficoll 梯度 + 死细胞柱）；数据分析端**联合监控 `pct_counts_hb`（`HBA1/HBAD/HBE1`）**，并用 **`SoupX / DecontX`** 数学洗去破损红细胞释放的游离血红蛋白背景噪音。

## 关联概念与延伸阅读

* [ChickenGTEx顺式调控与直系同源映射](ChickenGTEx顺式调控与直系同源映射.md)
* [蛋鸡肝卵巢VLDLR轴与100周龄RRM模型](蛋鸡肝卵巢VLDLR轴与100周龄RRM模型.md)
* [蛋鸡盲肠输卵管微生物与有核宿主去污染](蛋鸡盲肠输卵管微生物与有核宿主去污染.md)
* 正文详解：[ChickenGTEx调控肝卵黄偏斜与有核红细胞陷阱](../../13-蛋鸡遗传育种与生信实战/04-多组学调控与抗病净化工程/ChickenGTEx调控肝卵黄偏斜与有核红细胞陷阱.md)
