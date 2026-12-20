# 04｜单细胞基础模型（scFM）解剖与现实基准：`Geneformer` 与 `scGPT`

> **本篇定位**：当单细胞图谱突破数千万颗细胞规模后，领域内涌现出以 `Geneformer`、`scGPT`、`scFoundation` 为代表的单细胞基础大模型（Single-cell Foundation Models, scFMs），试图直接像大语言模型读取句子一样理解“单细胞基因表达词句”。然而在经过 2024–2025 年多篇顶刊独立严格基准检验后，学界迎来了极其清醒的现实校准——**在未做目标数据特定微调（Zero-shot）以及分布外基因扰动预测场景下，重资产预训练大模型往往并未战胜传统的 `scVI`、高度可变基因 `HVG + Harmony` 乃至简单线性加法基线！**
>
> **前置衔接**：单细胞质控、伪批量及 `scVI / Harmony` 正规底座见[专题四第 03–04 篇](../04-转录组与多组学定量/03-单细胞转录组质控降维与聚类边界.md)；多组学 `totalVI / MultiVI` 详见[专题十第 04 篇](../10-空间组学与单细胞多模态整合/04-单细胞多组学联合表征WNN与RNA_ATAC模态桥接.md)。

---

## 一、如何把无序细胞表达矩阵“写进句子”？两类分词编码路线

DNA 与蛋白先天有从 `5'→3'` 或 `N→C` 的唯一一维先后顺序，但一颗单细胞里的两万个基因却是**完全无序的集合（Set）与实数稀疏表达值**！单细胞 Transformer 必须先把每个细胞改写为一串 Token 序列，主流可分为两派（图 11-04-1）：

![Geneformer非参数秩排序编码（2048/4096）vs scGPT表达量51档分箱量化对比](assets/11-04-scfm-encoding-geneformer-rank-vs-scgpt-bins.svg)

| 核心维度 | **`Geneformer`**（Theodoris 等, *Nature*, 2023） | **`scGPT`**（Cui 等, *Nat Methods*, 2024） |
|---|---|---|
| **预训练语料规模** | `Genecorpus-30M`（约 3,000 万颗人类单细胞转录组，后续版本扩展至上亿级别） | 3,300 万颗正常人类单细胞图谱 |
| **核心数值编码机制** | **非参数秩排序编码（Rank-value encoding）**：先将细胞内基因计数按 `Genecorpus-30M` 全局中位表达量归一化（主动压低高表达管家基因权重、抬高细胞身份关键转录因子排位），再按降序排成基因序列 | **连续表达分箱量化（Value Binning）**：先分选高变非零表达值并划为 **`51` 档（默认 `n_bins = 51`）离散整数 Bin Token**，同基因 ID Embedding 相加后配合 `<cls>` 位与自回归生成掩码预训练 |
| **最大输入上下文长度** | V1 为 **`2,048`** 个表达基因；后续 V2 扩展至 **`4,096`** 基因 | 按最大输入基因长度裁剪采样（常截 `1,200–3,000` 个活跃基因） |
| **本质信息损耗风险** | 彻底扔掉精确表达绝对倍数差异（只要秩次相同，飙高 10 倍还是 1.2 倍在序列排位上看不出定量幅值！） | 同一个整数分箱内的细腻定量微调被粗糙合并；随机子采样高度依赖选入的基因窗口 |

---

## 二、零样本现实基准：**Kedzierska 等（*Genome Biol*, 2025）揭示的嵌入盲区**

早年基础模型发布时常声称“无需任务特定训练，零样本提取表征即可跨批次融合与细胞分群”。然而 **Kedzierska 等（*Genome Biology*, 2025）** 面向 `Geneformer` 与 `scGPT` 开展了迄今最严苛的独立零样本（Zero-shot）盲测（图 11-04-2）：

![Kedzierska 2025揭示scFM零样本嵌入经常落后于HVG PCA scVI Harmony轻量基准](assets/11-04-scfm-zeroshot-benchmark-vs-scvi-baselines.svg)

1. **核心实证发现**：
   - 在完全不微调、直接用官方冻住的预训练编码器提取特征跑 **批次整合（Batch Integration）与零样本细胞聚类** 时，`Geneformer` 与 `scGPT` 的聚类 ARI 与批次混合评分**不仅不如专门设计的 `scVI`，甚至屡屡输给只需几十秒跑完的经典简单流程 `HVG + PCA + Harmony`！**
   - 原因在于预训练目标（随机恢复缺失基因名称或分箱序号）逼迫模型记住通用基因共表达背景与平台文库特征，并未针对目标队列特有的技术批次变量构造不变解耦空间，导致零样本向量中**混杂大量测序平台与供体批次残余噪声**。
2. **微调 ≠ 零样本，且评估常见隐性泄漏**：
   只有把基础模型在目标任务上**重新微调（Fine-tuning）**后，预测准确率才能明显提升；但即便微调，在 `scEval` 与 `Boiarsky 等 (2023)` 基准对比中也经常被**带正则化的简单逻辑回归 / 多层感知机（MLP）或 `scANVI`** 打平甚至超越。

---

## 三、扰动响应预测悖论：**Ahlmann-Eltze 等（*Nat Methods*, 2025）线性基线碾压检验**

预测“如果在某类细胞中敲除基因 $X$（或同时双敲除 $X + Y$），全转录组剩下的 2,000 个基因将如何变动？”被视为虚拟细胞（Virtual Cell）的皇冠任务。

但在 ***Nature Methods*** 发表的里程碑式重磅审视中，**Ahlmann-Eltze、Huber 与 Anders（2025）**（*Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines*）构建了极度透明的零基线对照组，给全行业上了一堂震耳欲聋的统计方法课（图 11-04-3）：

![Ahlmann-Eltze 2025基准真相：扰动预测大模型尚未超越简单线性基线与加性模型](assets/11-04-perturbation-prediction-linear-baseline-reality.svg)

1. **被忽略的“强力简单基线”有多强？**
   * **单基因未见扰动预测**：直接拿训练集中所有被敲除实验的**“平均扰动响应偏移向量（Mean shift）”**或基于基因先验共表达的**简单线性模型（`y ≈ X W + b`）**去预测没见过的测试基因敲除效应；
   * **双基因组合扰动预测**：直接假定双敲效果就是单敲 A 与单敲 B 偏移量之和（**Additive linear baseline**）。
2. **实测打脸结论**：
   对比了包括 **`scGPT`、`Geneformer`、`scFoundation` 与 `GEARS`** 在内的各大主流深度基础模型后，作者发现：**在严格跨未见扰动/跨细胞系分布外测试上，没有任何一个经过海量算力预训练的深度网络模型能稳定超越上面这些朴素的简单线性基线！**
3. **为什么看似复杂的深度学习论文原本看似取得了高分？**
   - 许多模型只在全基因相关性（Pearson $r$ over ALL 2,000 genes）上评测，而**95% 的非靶基因在敲除前后几乎根本不变——光靠记住细胞系自身稳态基础表达（Baseline expression），哪怕预测“零变化”，Pearson $r$ 就天然超过 `0.95`！**
   - 一旦改为真正扣除稳态背景、只考查**差异变化方向向量 $\Delta\mathbf{y} = \mathbf{y}_{\text{perturbed}} - \mathbf{y}_{\text{control}}$ 的相关性（Pearson $\Delta$）**与顶层真正响应基因（Top 20 DEGs），所有深层模型的真实泛化能力瞬间原形毕露。

---

## 四、单细胞大模型实战使用防坑原则

- **绝不跳过“简单基准线对照”**：在任何细胞注释、批量融合或药物/基因扰动预测项目中，**强制先跑通 `HVG + PCA + scVI / Harmony`、`LogisticRegression` 与 `Mean-shift / Additive Linear Baseline`**；若大模型耗费 100 倍算力仅换来提升 `< 0.5%` 或零样本打平，果断使用透明轻便基线。
- **评测扰动必须用 `Δ 偏移向量`（Perturbation Delta）评估**，严禁直接对绝对表达量算 Pearson 相关粉饰太平！
- **谨防训练集污染（Pretraining Contamination）**：使用开源 `scFM` 声称实现“跨组织零样本泛化”之前，务必核对自己的测试集（例如某套公开 PBMC / Tabula Sapiens / Replogle Perturb-seq 数据）是否早已包含在该模型 3,000 万颗预训练语料里！

---

## 五、实战基准对比代码：强迫 `scFM` 同台对比 `scVI` 与“线性均值偏移 `Pearson Δ`”

```python
import numpy as np
from scipy.stats import pearsonr
from sklearn.linear_model import Ridge

# 1. 绝不直接对未居中绝对矩阵算 Pearson(y_hat, y_true)！正确评测 Perturbation Delta：
def eval_perturbation_delta(y_pred, y_true, y_ctrl_mean):
    delta_pred = y_pred - y_ctrl_mean
    delta_true = y_true - y_ctrl_mean
    r_all, _ = pearsonr(y_pred, y_true)          # 虚高骗局：仅预测全零波动也能刷到 ~0.95！
    r_delta, _ = pearsonr(delta_pred, delta_true) # 真实指标：衡量纯扰动响应方向是否抓准！
    top20 = np.argsort(np.abs(delta_true))[-20:]
    r_top20, _ = pearsonr(delta_pred[top20], delta_true[top20])
    return dict(misleading_r_all=round(r_all, 3), true_pearson_delta=round(r_delta, 3), top20_deg_r=round(r_top20, 3))

# 2. Ahlmann-Eltze (2025) 最简强基线：训练集全部已见扰动的均值漂移或基因共表达线性岭回归
# 训练阶段：Y_delta ≈ X_gene_embed @ W；预测新未见单敲/双敲直接计算均值偏移或加法叠加！
```

| 单细胞大模型应用误区 | 实际基准结果（Kedzierska & Ahlmann-Eltze 2025） | 实战工程替代准则 |
|---|---|---|
| **冻住 `Geneformer / scGPT` 零样本嵌入直接做多批次整合** | 技术批次依然与生物信号高度耦合，聚类纯度常弱于无监督 `scVI` / `Harmony` | 常规整合分析必先把 **`HVG + PCA + Harmony / scVI`** 设为默认第一基线 |
| **凭测试集全基因 `Pearson r = 0.96` 宣称完美预测单基因扰动** | 只是记住了细胞系高表达稳态均值底数，一旦看 **`Pearson Δ`** 常劣于 `Mean-shift` | 论文与汇报中 **必须强制同时报告 `Pearson Δ` 与 `Top-20 DEG` 相关性** |

---

## 延伸阅读与参考文献

* **本篇新增关键词卡片**：
  * [单细胞编码 Geneformer 秩排序与 scGPT 表达分箱](../关键词库/生物大模型/单细胞编码Geneformer秩排序与scGPT表达分箱.md)
  * [单细胞大模型零样本局限与 scVI 轻基线对比](../关键词库/生物大模型/单细胞大模型零样本局限与scVI轻基线对比.md)
  * [单细胞扰动预测线性基线优势与分布外泛化](../关键词库/生物大模型/单细胞扰动预测线性基线优势与分布外泛化.md)
* **核心文献**：
  1. **Theodoris CV, Xiao L, Chopra A, et al. (2023).** *Transfer learning enables predictions in network biology (Geneformer).* Nature 618:616–624.
  2. **Cui H, Wang C, Maan H, et al. (2024).** *scGPT: toward building a foundation model for single-cell multi-omics using generative AI.* Nature Methods 21:1470–1480.
  3. **Kedzierska KZ, Crawford L, Amini AP, Lu AX (2025).** *Assessing the limits of zero-shot foundation models in single-cell biology.* Genome Biology 26:101.
  4. **Ahlmann-Eltze C, Huber W, Anders S (2025).** *Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines.* Nature Methods 22:1657–1661.
