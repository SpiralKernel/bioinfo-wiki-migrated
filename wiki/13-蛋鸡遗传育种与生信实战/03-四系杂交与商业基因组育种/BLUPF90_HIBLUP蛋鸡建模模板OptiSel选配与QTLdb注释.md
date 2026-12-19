---
title: "BLUPF90_HIBLUP蛋鸡建模模板OptiSel选配与QTLdb注释"
topic: "13-蛋鸡遗传育种与生信实战"
subtopic: "03-四系杂交与商业基因组育种"
updated: "2026-12-19"
---

# `BLUPF90 / HIBLUP` 蛋鸡实战建模模板、`OptiSel` 选配与 `QTLdb` 注释

> **本篇定位**：前两篇打通了 `ssGBLUP`、`RRM`、`CCPS/BOA` 与 `OCS` 的数学原理，但真正进驻育种计算服务器敲代码时，蛋鸡特有的 **38 对常染色体（`--chr-set 38`）、`chrZ` 倍性剥离、`Legendre` 多项式随机回归、`APY` 大矩阵与基于 $\mathbf{G}$ 阵的防近交选配清单输出** 常因一个格式标志漏配报错半天。本篇直接给出可复用的标准工程代码范式与公共蛋鸡数据库注释链。

---

## 一、`PLINK + BLUPF90 / RENUMF90` 与 `HIBLUP` 蛋鸡核心参数卡

在 `Linux` 服务器跑蛋鸡大规模商业遗传评估，全链路最稳的双引擎是 **工业级经典套组 `RENUMF90 + BLUPF90+ / THRGIBBS1F90`** 与 **兼顾大群体速度的新一代开源 `R` 引擎 `HIBLUP`**（图 13-14-1）：

![PLINK鸡常染色体预处理到RENUMF90/BLUPF90随机回归及HIBLUP APY核心流](../assets/13-14-blupf90-hiblup-layer-pipeline.svg)

```bash
# 1. PLINK 蛋鸡基因型质控入口（务必声明鸡 38 对常染色体 + 剔除母鸡非PAR Z混淆！）
plink --bfile layer_raw --chr-set 38 --chr 1-38 \
  --geno 0.05 --maf 0.01 --hwe 1e-7 --mind 0.05 \
  --make-bed --out layer_autosomes_qc

# 2. 转制为 BLUPF90 SNP 纯文本编码（0/1/2/5缺失）与映射 ID 索引
# 留意 --chr-set 38 下第 39 号即 chrZ，应单独做公母核对与 Z 阵构建，勿直接混入常染 MAF/HWE
```

在 **`renumf90.par`** 编写蛋鸡 **`ssGBLUP` + 2 阶 Legendre 产蛋持久力 `RRM`** 核心关键字卡片：
```text
DATAFILE
layer_weekly_eggs.dat
TRAITS
5                       # 周龄产蛋率表型列
FIELDS_PASSED TO OUTPUT
1 2                     # 鸡只ID与测定鸡舍批次
WEIGHT(S)

RESIDUAL_VARIANCE
120.0
EFFECT
2 cross alpha           # 固定效应：鸡舍-批次-入舍周次当代组
EFFECT
6 7 8 cov               # 固定回归均值曲线：Legendre phi0, phi1, phi2
EFFECT
1 cross alpha
RANDOM
animal
OPTIONAL
pe                      # 永久环境随机回归项（必须配齐防高估加性遗传力！）
RANDOM_REGRESSION
data
RR_POSITION
6 7 8                   # 让加性与永久环境皆沿 Legendre 多项式 0–2 阶随机回归
SNP_FILE
layer_snps_blupf90.txt
OPTION AlphaBeta 0.95 0.05    # G 与 A22 混合权重，防非正定奇异
OPTION tunedG 2               # 按当前群等位频率尺度调校匹配 A22（ssGBLUP 标准推荐）
OPTION use_yams               # 稀疏并行加速求逆；分型超 3 万启用 APY 核心子集选项
```

> [!TIP]
> **蛋鸡 `BLUPF90 / HIBLUP` 实战最常见三大报错自查**：
> 1. **漏写永久环境项（`pe`）跑产蛋 `RRM`**：纵向周产蛋记录彼此高度共享同一只母鸡自身体况与卵巢生理状态——漏掉随机永久环境斜率将使估算出的 `h²` 虚高翻倍，瞬间把环境假优势选为加性种鸡！
> 2. **忘记 `--chr-set 38` 致 `chr29–38` 全被丢进异常染色体垃圾桶**：人/牛默认值 (`--chr-set 22 / 29`) 运行未指定参数会把 `chr30–38` 的 SNP 报错截断，导致高密度微染色体信息大量归零！
> 3. **`THRGIBBS` 阈值模型评估孵化/死淘（二分类 `0/1`）时注意固定组不能有纯全同值（Extreme Category Problem）**：如某鸡舍整批死淘全 `0`，须合并批次当代组后运行 Gibbs 抽样收敛检验。

---

## 二、`OptiSel` 最优贡献选配落地与 `ChickenQTLdb / OMIA / VEP` 注释链路

评估出精确的 $\hat{u}_{\text{ssGBLUP}}$ 后，下一步必须在计算机里把这组育种值转变为**零近交崩盘风险且避开全同胞的“具体配种公母表”**，同时对所有新挖出的高亮 QTL 区域按标准数据库查重验证（图 13-14-2）：

![OptiSel基于G阵执行OCS限近交分配配种次数及ChickenQTLdb与Ensembl VEP查重流](../assets/13-14-optisel-ocs-and-qtldb-annotation.svg)

1. **`OptiSel` / `AlphaMate` 输出蛋鸡选配清单核心步骤**：
   * 输入每只候选公鸡与母鸡的综合选择指数（如 `Index = 0.45*GEBV_φ₀ + 0.25*GEBV_φ₁ + 0.15*GEBV_ESS - 0.15*GEBV_RFI`）、性别标识及基因型关系阵 $\mathbf{G}$（或混合 $\mathbf{H}$）；
   * 设置纯系约束门槛（例如目标期望共祖增量控制到每代 `0.5%` 以内，即 $\Delta F \le 0.5\%$、指定优秀公鸡最大配母鸡配额上限如 `20` 羽以防人工授精寡头化）；
   * 调用带 **最小近交或避配隐性致死单倍型惩罚项的配偶分配（Minimum-Inbreeding Mating Assignment）** 输出配对名单，实现单代最高进展兼保种安全性。
2. **蛋鸡功能注释与历史文献查重三大官方权威库**：
   * **`Animal QTLdb`（`Chicken QTLdb` 分区）**：检索特定基因组物理窗是否已有前人命中的产蛋/壳质 `QTL`，切记先对准 **版本坐标切换（`Galgal5 / GRCg6a → GRCg7b`）** 再判断到底算“复现验证”还是“全新位点”；
   * **`OMIA`（Online Mendelian Inheritance in Animals · *Gallus gallus*）**：核查所有单基因孟德尔性状、遗传缺陷（如 `FMO3`, `VLDLR ro`, `SLCO1B3`, `K`/`S` 位点等）标准命名与致病/表型等位记录；
   * **`Ensembl VEP`（指定 `GRCg7b` 本地离线缓存库）**：批量输出精确外显子剪接变位（`HIGH/MODERATE` 影响）与 `SIFT` 错义有害性预测。

---

## 关联关键词卡

* [BLUPF90与HIBLUP蛋鸡建模核心参数](../../关键词库/蛋鸡遗传育种/BLUPF90与HIBLUP蛋鸡建模核心参数.md)
* [OptiSel配种选配与ChickenQTLdb注释](../../关键词库/蛋鸡遗传育种/OptiSel配种选配与ChickenQTLdb注释.md)
