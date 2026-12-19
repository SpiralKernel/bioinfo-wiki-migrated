---
title: "样本表审计与 R / Python 同流分析"
topic: "00-公共基座"
subtopic: "生信计算与工程规范"
depth: "元数据契约与跨语言精确核对"
updated: "2026-12-16"
---

# 样本表审计与 `R / Python` 同流分析

> **本篇定位**：多少组学乌龙不是算错公式，而是上游 **`samplesheet` 多了个尾随空格、`0012` 被 Excel 吞成 `12`、计数矩阵列名没按表型表顺序重新索引、或者同一份样本拿 Python `np.std()` 与 R `sd()` 算出来不一样的数字**！本篇给出严谨的样本表审计契约与 `R / Python` 跨语言对照红线。
> **读完你将能**：① 在读取任何组学矩阵前完成样本 ID 集合对齐、缺失语义区分（`NA` vs `0`）与 Excel 基因名变日期排查；② 避免 **`numpy.std(ddof=0)`（`1.1180`）vs R `sd()` / `pandas.std(ddof=1)`（`1.2910`）**、因子默认字母序基准、1 列索引降维等 5 大跨语言静默陷阱；③ 用同一个对齐核验脚本在 `R` 和 `Python` 中跑出完全一致的描述统计与均值差异验证。

---

## 1. 样本元数据审计五条死规矩

在打开 `DESeq2`、`scanpy` 或 `BLUPF90` 前，先把样本清单（`metadata.tsv / samplesheet.csv`）通过五关审计（详参 [样本表审计与 R/Python 差异陷阱](../../关键词库/生信工程与数据库/样本表审计与R_Python差异陷阱.md)）：
1. **显式锁定字符型 ID（禁止纯数字自动去前导零）**：诸如 `"0012"` 的样本编号在 `read_csv()` 或 Excel 中常被悄悄读成整数 `12`，导致和 FASTQ 文件名 `"0012_R1.fq.gz"` 对不上！读取时必须强制 **`dtype={"sample_id": str}`**（R 用 `colClasses` 或 `readr::cols(sample_id = col_character())`）。
2. **拦截 Excel 自动日期化基因名与尾随不可见字符**：经典灾难如 **`MARCH1` / `SEPT2` / `DEC1`** 在 Excel 打开保存一次就会变成 `2026-03-01`（虽新版 HGNC 已改为 `MARCHF1`/`SEPTIN2`，老注释表仍遍地是坑！）；样本名里的首尾空格 `"S01 "`、大小写 `"ctrl"` vs `"Ctrl"` 与全角字符须在导入后立刻 `trimws()` / `.str.strip()` 并检验唯一性。
3. **矩阵–元数据顺序严禁靠“肉眼觉得排好了”**：
   * 常见灾难：计数矩阵第 1–3 列是 `S3, S1, S2`，元数据第 1–3 行却写了 `S1, S2, S3`，直接喂进把两者按位置硬拼的模型——**标签全错位、P 值依然能跑出来，神仙都难从报错里看出来！**
   * **铁律**：`counts <- counts[, rownames(coldata), drop = FALSE]` 后再用 **`stopifnot(identical(colnames(counts), rownames(coldata)))`** 锁死！
4. **`NA`（未测/未知）与 `0`（确实零表达或无拷贝）严格分离**：把 `0` 写成 `NA` 会白白丢样本，把未检测个体填成 `0`（例如单细胞某供体没捕获到某细胞类型）会直接把组均值腰斩制造假阳性！
5. **保留不可变原始主表（Immutable Raw Manifest）**：任何剔除质控失败样本的操作，在主表加一列 `qc_pass` / `exclude_reason` 标注，不直接物理删改原始台账行。

---

## 2. `R` 与 `Python` 同流对照的五大静默分歧

用同一批观测 **`x = [1, 2, 3, 4]`**、或同份带分组矩阵分别在 `R` 和 `Python` 跑统计时，以下五个默认差异会制造“同一份数据两种语言算不一致”的错觉：

| 陷阱点 | `R` 默认行为 | `Python (NumPy / pandas / scipy)` 默认行为 | **精确后果举例与对齐写法** |
|---|---|---|---|
| **样本标准差自由度 `ddof`** | `sd(x)` / `var(x)` 默认 **`n - 1`（`ddof = 1`）** | **`numpy.std(x)` 默认 `n`（`ddof = 0`）**；而 `pandas` `.std()` 与 `scipy` 才各有不同（`pandas` 默认 `ddof = 1`，`scipy.stats.tstd` 默认 `1`）！ | 对 **`[1, 2, 3, 4]`**：R `sd` = **$\sqrt{5/3} \approx 1.2910$**（样本方差 `1.6667`，`ddof=1` 保方差无偏），NumPy 默认 `np.std` = **$\sqrt{5/4} \approx 1.1180$**（总体方差 `1.2500`）！用 NumPy 算样本 SD 必须明写 **`ddof=1`** |
| **坐标索引起点与切片** | **`1-based` 闭区间**（`x[1:3]` 取第 1、2、3 个元素） | **`0-based` 半开**（`x[0:3]` 取前 3 个，**不包含下标 3**） | 循环切基因组或重编号交界最易差 1 个位置 |
| **分类变量参照基线** | `factor()` 按**字母表排序**定参考水平（如 `"Case"` 比 `"Control"` 字母靠前而反被当成对照！） | `statsmodels` / `patsy` `C(...)` 默认按排序或首次出现定基线 | 不显式指定 **`relevel(group, ref = "Control")`**（或 `C(group, Treatment("Control"))`），正负 `log2FC` **整组正反颠倒**！ |
| **数据框/矩阵单列切片降维** | `mat[, idx]` 当 `length(idx)==1` 时会静默退化成无维度向量！ | `DataFrame[["col"]]` 保 2D，`df["col"]` 成 1D `Series`；NumPy 切一列成 1D | R 中取列/子集永远加 **`drop = FALSE`**，防单样品或单 SNP 脚本崩溃 |
| **舍入四舍五入规则** | **`round(2.5) = 2`（IEC 60559 银行家四舍六入五成双）** | Python 内置 **`round(2.5) = 2`** 同属四舍六入五成双（而部分工具或手算常用五入） | 对比检验统计量看满高精度浮点而非过早取整 |

---

## 3. 实战同流校验骨架：同一 CSV 在 `R` 与 `Python` 零误差对账

```r
# --- 模块 A：R 侧样本表强制读取、ID 严格对齐、样本 SD 与 Welch t 对账 ---
meta <- read.csv("samplesheet.csv", colClasses = c(sample_id = "character"), stringsAsFactors = FALSE)
meta$sample_id <- trimws(meta$sample_id)
meta$group     <- trimws(meta$group)
stopifnot(
  !anyNA(meta$sample_id), all(nzchar(meta$sample_id)), !anyDuplicated(meta$sample_id),
  !anyNA(meta$group), all(meta$group %in% c("Control", "Treated"))
)
meta$group <- factor(meta$group, levels = c("Control", "Treated")) # 锁死 Control 为基线！

# 假设 mat 为数值矩阵（列=sample_id）；禁止静默丢弃矩阵中未记录或多余列，必须先验证双向集合全等！
stopifnot(!is.null(colnames(mat)), !anyDuplicated(colnames(mat)), setequal(colnames(mat), meta$sample_id))
mat <- mat[, meta$sample_id, drop = FALSE]
stopifnot(identical(colnames(mat), meta$sample_id))

# 校验 [1, 2, 3, 4] 样本 SD (=1.2910) 及第一特征的分组 Welch t 统计量
x <- c(1, 2, 3, 4)
cat(sprintf("R sample sd(ddof=1)=%.4f, var=%.4f\n", sd(x), var(x)))
wt_r <- t.test(mat[1, ] ~ meta$group, var.equal = FALSE)
cat(sprintf("R Welch t=%.4f, df=%.4f, p=%.6g\n", unname(wt_r$statistic), unname(wt_r$parameter), wt_r$p.value))
```

```python
# --- 模块 B：Python 侧同文件读取、ID 集合对齐与 exact ddof=1 / Welch t 对账 ---
import numpy as np
import pandas as pd
from scipy import stats

meta = pd.read_csv("samplesheet.csv", dtype={"sample_id": str})
meta["sample_id"] = meta["sample_id"].str.strip()
meta["group"] = meta["group"].astype(str).str.strip()
assert (meta["sample_id"].notna() & (meta["sample_id"] != "")).all() and meta["sample_id"].is_unique
assert meta["group"].isin(["Control", "Treated"]).all()
meta["group"] = pd.Categorical(meta["group"], categories=["Control", "Treated"], ordered=True)

# 假设 mat_df 为 Pandas DataFrame，列=sample_id；同样验证双向集合相等且无重名，再按 meta 顺序重排
assert mat_df.columns.is_unique and set(mat_df.columns) == set(meta["sample_id"])
mat_df = mat_df.loc[:, meta["sample_id"].tolist()]
assert list(mat_df.columns) == meta["sample_id"].tolist()

x = np.array([1.0, 2.0, 3.0, 4.0])
print(f"NumPy ddof=1 SD={np.std(x, ddof=1):.4f} (matches R 1.2910) vs ddof=0 SD={np.std(x, ddof=0):.4f}")
g0 = mat_df.iloc[0, (meta["group"] == "Control").to_numpy()].to_numpy(dtype=float)
g1 = mat_df.iloc[0, (meta["group"] == "Treated").to_numpy()].to_numpy(dtype=float)
wt_py = stats.ttest_ind(g0, g1, equal_var=False)
print(f"Python Welch t={wt_py.statistic:.4f}, df={wt_py.df:.4f}, p={wt_py.pvalue:.6g}")
```

---

## 4. 配套关键词与延伸阅读

* **本篇关联词卡**：[样本表审计与 R/Python 差异陷阱](../../关键词库/生信工程与数据库/样本表审计与R_Python差异陷阱.md)
* **跨专题衔接**：[02. 差异表达建模：设计矩阵、效应收缩与通路富集](../../04-转录组与多组学定量/02-差异表达设计矩阵效应收缩与富集分析.md) · [实验设计与生物学重复及统计功效](../实验设计与统计基础/实验设计与生物学重复及统计功效.md)
