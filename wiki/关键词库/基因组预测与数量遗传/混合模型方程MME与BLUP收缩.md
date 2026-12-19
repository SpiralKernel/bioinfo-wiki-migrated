---
title: "混合模型方程 MME 与 BLUP 收缩"
category: "基因组预测与数量遗传"
aliases: ["Henderson MME", "BLUP", "BLUE", "parent average", "genetic base"]
updated: "2026-12-16"
summary: "Henderson MME 在一个稀疏线性系统中同步剥离固定环境效应（BLUE）并借助 λA^-1 对育种值进行信息量依赖收缩（BLUP），使无表型后代与公畜也能经亲缘获得非零预测。"
---

# 混合模型方程 `MME` 与 `BLUP` 收缩

## 一句话定义

**混合模型方程（MME）**是将固定环境效应最优线性无偏估计（**`BLUE`**）与随机遗传育种值最优线性无偏预测（**`BLUP`**）联合在同一线性矩阵系统中求解，既借亲缘网络双向流通信息，又按方差比 $\lambda = \sigma_e^2/\sigma_a^2$ 对弱信息个体作适度向基准收缩。

## 核心方程与 4 个体 MME 手算直观机制

$$
\begin{bmatrix} \mathbf{X}^\top \mathbf{X} & \mathbf{X}^\top \mathbf{Z} \\ \mathbf{Z}^\top \mathbf{X} & \mathbf{Z}^\top \mathbf{Z} + \lambda \mathbf{A}^{-1} \end{bmatrix} \begin{bmatrix} \hat{\mathbf{b}} \\ \hat{\mathbf{u}} \end{bmatrix} = \begin{bmatrix} \mathbf{X}^\top \mathbf{y} \\ \mathbf{Z}^\top \mathbf{y} \end{bmatrix}.
$$

* **4 个体回交例子**（$h^2=0.25 \implies \lambda=3$；表型 `y_1=10, y_2=12, y_3=22`，回交子代 `4` **无表型**）：
  MME 同时解出 $\hat{\mu} = \mathbf{14.30}$（而非直接算术均值 `14.67`），四只个体育种值为 $\hat{\mathbf{u}} = (\mathbf{-0.250,\; +0.250,\; +1.100,\; +0.425})$——无表型的 `4` 严格获得父母平均 $\frac{1}{2}(\hat{u}_1+\hat{u}_3) = \mathbf{+0.425}$！

## 高频误区与坑点

1. **直接把两场单独评估算出的原始 EBV 数值拉到一张排名表硬比高低**：因为每批评估的 $\hat{\mathbf{u}}$ 永远是相对于各自系谱**基础群体（Founders=0）**的偏移（$\mathbf{1}^\top\mathbf{A}^{-1}\hat{\mathbf{u}} = 0$ 条件），换批或扩充世代后需先对齐共同参考群体基因基准才能横向比较。
2. **先拿普通 OLS 扣除固定效应、把残差另喂去算随机预测**：MME 的精髓是在固定效应估计时**同时纳入随机遗传协方差结构**（防止某几个高育种值后代拉偏固定场季水平）；分步硬扣并不等价。

## 延伸阅读

* MME 推导与 R 矩阵秒验代码：[02. 系谱 BLUP、Henderson 混合模型方程与 EBV 准确率 · 第 2、4 节](../../05-基因组预测与数量遗传/02-系谱BLUP混合模型与预测准确率.md)
* 关联词条：[系谱关系矩阵 A 与近交系数](系谱关系矩阵A与近交系数.md) · [育种值可靠度 REL 与 PEV](育种值可靠度REL与PEV.md)
