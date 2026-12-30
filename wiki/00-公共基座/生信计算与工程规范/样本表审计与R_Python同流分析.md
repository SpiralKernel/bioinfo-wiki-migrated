---
title: "样本表核对与 R、Python 结果复核"
topic: "00-公共基座"
subtopic: "生信计算与工程规范"
depth: "元数据契约与跨语言精确核对"
updated: "2026-12-30"
aliases: ["样本表审计与 R / Python 同流分析"]
---

# 样本表核对与 R、Python 结果复核

> 对同一列 1、2、3、4，R 的 sd 得到约 1.291，NumPy 的 std 默认得到约 1.118。两个程序算出的均值都对，标准差为什么不同？把公式写到最后一步，就能看见一个除以 3，另一个除以 4。

跨语言核对时，先确认两张表选中了同一组样本，再看[标准差](../../关键词库/统计与实验设计/标准差与标准误.md)的分母和缺失值处理方式。如果一边把编号 001 读成了 1，从头对公式也找不到真正的差异。

## 1. 检查样本表的五个问题

在打开 `DESeq2`、`scanpy` 或 `BLUPF90` 前，先把样本清单（`metadata.tsv / samplesheet.csv`）通过五关审计（详参 [样本表审计与 R/Python 差异陷阱](../../关键词库/生信工程与数据库/样本表审计与R_Python差异陷阱.md)）：
1. **编号是否原样保留？** `0012` 一旦当成整数读入，就变成了 `12`。导入时明确把编号读成文本，例如在 pandas 中写 `dtype={"sample_id": str}`，在 R 中指定字符列。
2. **表格软件有没有改写内容？** 旧基因名如 `SEPT2` 可能被识别为日期。核对原始文本、前后空格和不可见字符，保留修改前后的对照。
3. **矩阵列名能否和样本表一一对应？** 矩阵列为 `S3, S1, S2`，样本表行是 `S1, S2, S3`。先查重、核对集合，再按名字重排。R 中可以用 `counts <- counts[, rownames(coldata), drop = FALSE]`，随后检查 `identical(colnames(counts), rownames(coldata))`。
4. **缺失和零分开了吗？** `NA` 表示未知或未测，观测到 0 条读段只表示这次没有计到。两者都不足以证明样本中绝对没有相应分子。
5. **能否查回原始记录？** 原表只读。在工作副本里用 `qc_pass` 和 `exclude_reason` 记录哪些样本被排除以及理由。

---

## 2. `R` 与 `Python` 同流对照的五大静默分歧

用同一批观测 **`x = [1, 2, 3, 4]`**、或同份带分组矩阵分别在 `R` 和 `Python` 跑统计时，以下五个默认差异会制造“同一份数据两种语言算不一致”的错觉：

| 陷阱点 | `R` 默认行为 | `Python (NumPy / pandas / scipy)` 默认行为 | **精确后果举例与对齐写法** |
|---|---|---|---|
| **标准差用什么分母** | [R 的 sd](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/sd.html) 默认除以 `n − 1` 再开方 | [NumPy 的 std](https://numpy.org/doc/stable/reference/generated/numpy.std.html) 默认除以 `n`，pandas 的 Series.std 通常默认除以 `n − 1` | 对 1、2、3、4，分别得到 $\sqrt{5/3}\approx1.2910$（方差 1.6667）和 $\sqrt{5/4}\approx1.1180$（方差 1.2500）。核对 NumPy 的 `ddof` |
| **坐标索引起点与切片** | **`1-based` 闭区间**（`x[1:3]` 取第 1、2、3 个元素） | **`0-based` 半开**（`x[0:3]` 取前 3 个，**不包含下标 3**） | 循环切基因组或重编号交界最易差 1 个位置 |
| **分类变量参照基线** | `factor()` 按**字母表排序**定参考水平（如 `"Case"` 比 `"Control"` 字母靠前而反被当成对照！） | `statsmodels` / `patsy` `C(...)` 默认按排序或首次出现定基线 | 不显式指定 **`relevel(group, ref = "Control")`**（或 `C(group, Treatment("Control"))`），正负 `log2FC` **整组正反颠倒**！ |
| **数据框/矩阵单列切片降维** | `mat[, idx]` 当 `length(idx)==1` 时会静默退化成无维度向量！ | `DataFrame[["col"]]` 保 2D，`df["col"]` 成 1D `Series`；NumPy 切一列成 1D | R 中取列/子集永远加 **`drop = FALSE`**，防单样品或单 SNP 脚本崩溃 |
| **舍入四舍五入规则** | **`round(2.5) = 2`（IEC 60559 银行家四舍六入五成双）** | Python 内置 **`round(2.5) = 2`** 同属四舍六入五成双（而部分工具或手算常用五入） | 对比检验统计量看满高精度浮点而非过早取整 |

![相同四个数用 3 或 4 作分母，得到两种标准差](../assets/reading-00-standard-deviation.svg)

*均值和离均差平方和都一样。差别出在除以 4 还是 3。NumPy 的 std 指定 ddof=1 后，两边都得到约 1.2910。*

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
