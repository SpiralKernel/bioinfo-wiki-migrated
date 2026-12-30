---
updated: "2026-12-30"
aliases: ["DNA 基因组语言模型与顺式调控预测：Enformer / Borzoi 与 Evo"]
---

# 基因组预测中的跨基因与跨个体差异

> 模型能判断基因 A 在大多数人中都比基因 B 表达得高，却不一定能判断甲的基因 A 是比乙高还是低。两个问题都能算相关系数，拿来比较的却是不同的对象。

读[个人基因组评测](../关键词库/生物大模型/个人基因组eQTL符号反转与跨基因评估陷阱.md)时，先用手指沿着图的横轴看一遍。每个点代表一个基因、一个人，还是一处变异？这决定了模型的高分能用来回答哪一个问题。

相关阅读　[从关联位点到候选基因、通路与多基因评分](../03-GWAS与Post-GWAS/06-候选靶基因映射通路富集LDSC与多基因风险评分.md) · [从序列模体富集到转录因子结合证据](../07-转录调控网络剪接与因果推断/03-顺式调控模体PWM富集与染色质足迹分析.md) · [表达与性状的关联峰重合，能说明什么？](../03-GWAS与Post-GWAS/05-分子QTL共定位SMR与TWAS机制整合.md)

## 一、监督式调控轨道预测：`Enformer` 与 `Borzoi` 长窗架构演进

早期卷积模型（如 Basenji / DeepSEA）的感受野仅有几千到数万 bp，难以覆盖跨 TAD 的远端增强子。**`Enformer`**（Avsec 等, *Nat Methods*, 2021）首次把长距离 **Transformer 多头自注意力层**引入深层卷积下采样之后，使得远距离调控元件的信息可以“一步跨越十万碱基”直接汇总到目标启动子上（图 11-02-1）：

![Enformer 196kb 128bp轨道 vs Borzoi 524kb 32bp多模态转录预测架构演变](assets/11-02-enformer-and-borzoi-regulatory-windows.svg)

| 代表模型与发表 | 输入序列上下文窗 | 输出预测空间分辨率 | 核心预测目标轨道（Tracks） | 关键架构与科学意义 |
|---|---|---|---|---|
| **`Enformer`**（Avsec 等, *Nat Methods*, 2021） | **`196,608 bp`**（约 `196 kb`） | **`128 bp`** 分箱（裁剪核心 `114,688 bp` 输出 `896` 个 bin） | **`5,313`** 条人类表观/转录轨道（CAGE、DNase-seq、ChIP-seq 组蛋白与 TF 修饰），另配 **`1,643`** 条小鼠轨道双头联合训练 | CNN 提局部模体 $\to$ 11 层相对位置 Transformer 传递 `±100 kb` 远端增强子激活；直接突破局部窗限制 |
| **`Borzoi`**（Linder 等, *Nat Genetics*, 2025） | **`524,288 bp`**（约 `524 kb`） | 更精细的 **`32 bp`** 分箱 | 链特异性（Stranded）全长 RNA-seq 覆盖剖面、组蛋白与染色质轨道 | U-Net 式跨尺度跳跃连接恢复高分辨率信号，同时联合端到端捕获**转录起始、外显子剪接与多聚腺苷酸化（APA）**调控 |

> [!TIP]
> **为什么是“CNN 压缩 + Transformer”混合，而不是直接 52 万个碱基跑标准 Attention？**
> 单个转录因子结合模体（TFBS）通常只有 `6–20 bp`。前期轻量卷积层正是把离散的碱基序列高效提纯成局部特征嵌入，先把长度缩减 **`32×` 或 `128×`**，既精准刻画局部模体语法，又让后段 Transformer 能在可接受的显存内建立全区域长程依赖。

---

## 二、跨基因的高相关为什么不能保证跨个体准确

假设甲的两个基因分别表达 100 和 10，乙的两个基因分别表达 95 和 12。模型给两人都预测 98 和 11。对每个人，它都排对了两个基因的高低。换到同一个基因看两个人，模型却完全没有给出个体差异。

[Huang 等](https://www.nature.com/articles/s41588-023-01574-w)和 [Sasse 等](https://pubmed.ncbi.nlm.nih.gov/38036778/)分别评估了从个人序列预测表达差异的能力。上面的数字是示意，下面讨论的是这些研究中的实际评测任务。

![Sasse & Huang 2023 揭示的 Enformer 跨基因表现优异 vs 个体间 eQTL 符号反转困境](assets/11-02-personal-genome-eqtl-sign-failure.svg)

1. **跨基因比较**时，固定样本或参考背景，比较许多基因的表达水平。模型可能较好地捕捉了这些基因之间本来就很大的差异。
2. **跨个体比较**时，固定同一个基因，观察它在不同人中的变化。研究发现在所评测的数据和模型中，这种预测往往弱得多。一些基因的预测与观测还呈负相关。
3. **负相关要解释到哪一步？** 某个基因的预测在人群中与观测反向，并不意味着这个基因附近每个变异的效应方向都预测反了。若要讨论单个位点，还需要分清等位基因方向、连锁关系和所研究的组织。

这里的差别也解释了为什么基于队列训练的表达预测模型可作为重要的比较对象。同一测试集、同一组织、同一评价单位下的差异，才适合直接比较。

---

## 三、自监督 DNA 基础模型与百万碱基架构：`NT`、`Evo 2` 与 `AlphaGenome`

为了跳出“仅在参考基因组上照本宣科贴有限表观标签”的限制，新一代 DNA 基础模型转向海量多物种自监督预训练与亚二次长程生成（图 11-02-3）：

![DNA语言模型三代演进：Nucleotide Transformer 6-mer vs Evo 2 1M自回归 vs AlphaGenome多模态](assets/11-02-dna-foundation-models-nt-hyena-evo2.svg)

| 前沿基础模型 | 分词与骨架机制 | 最大上下文尺度 | 核心擅长能力与局限边界 |
|---|---|---|---|
| **`Nucleotide Transformer`**（Dalla-Torre 等, *Nat Methods*, 2025） | 非重叠 **`6-mer`** + 掩码语言建模（MLM），参数缩放至 **`2.5B`** | 常规数千 Token（`~6–12 kb`） | 汇集跨数千人类个体与多物种基因组；善于嵌入特征迁移分类（启动子/增强子/组蛋白微调），受限于 `6-mer` 长度与 indels 偏移 |
| **`HyenaDNA` → `Evo / Evo 2`**（Nguyen 2023/2024; Brixi 等 2025） | **单核苷酸（`1-mer` 字节级）** + **`StripedHyena 2`**（多混合卷积/状态空间/局部注意力层） | 高达 **`1,000,000 bp (1 Mb)`** | 自回归全基因组预训练贯穿微生物至真核生命域；实现单碱基零样本有害性评估与从头生成合成 CRISPR 系统/基因组原件（需极高预训练算力与生成结构实测筛选） |
| **`AlphaGenome`**（Google DeepMind, 2025/2026） | 单碱基与序列混合架构预测多模态精细功能轨道 | 扩展至 **`1 Mb`** 上下文单核苷酸输出精度 | 在百万 bp 尺度下同时联合推演表达、染色质可及、剪接与三维接触边界，把 `Enformer/Borzoi` 类轨道预测推进至百万碱基与单碱基分辨率 |

---

## 四、DNA 模型实战避坑与自检原则

- **分辨任务本质再选模型**：若任务是“给出已知 `1 kb` 区域判别启动子/CpG 岛微调分类”，轻量的 `DNABERT-2` 或 `NT` 微调即可高效完成；若研究远端增强子调控与剪接覆盖变化，需用 `Borzoi` 或 `AlphaGenome` 等百万/半百万 bp 长窗轨道模型。
- **验证“等位基因特异敏感性（Allelic Sensitivity）”**：拿模型打分突变效应前，必须在已知真 `fine-mapped eQTL`（`PIP > 0.9`）独立集上核实模型预测符号一致率（Directional Concordance），绝不把“参考基因预测高 R”误当作“个体变异效应高 R”。

---

## 五、数理算例与个人基因组方向一致性代码校验模板

记某人携带 `eQTL` 替代等位基因 $A \to G$（$\beta_{\text{obs}} > 0$ 表示增表达）。**跨基因评价**算的是 $\text{Corr}_g(\hat{y}_g, y_g)$（模型只要记住管家基因比组织特异基因高很多就能拿 `0.85`）；而真正临床/育种关注的是同一基因内部个体间差值 $\Delta \hat{y}_{i,g} = f(\text{seq}_{i,g}^{\text{Alt}}) - f(\text{seq}_{i,g}^{\text{Ref}})$ 的相关系数 $\text{Corr}_i(\Delta \hat{y}_{i,g}, y_{i,g})$ 与方向一致率：

```python
import numpy as np
from scipy.stats import spearmanr, pearsonr

# 规范验证 Enformer / Borzoi 等基因组模型在 fine-mapped eQTL 上的“真等位效应方向校准”
def audit_personal_eqtl_sensitivity(obs_beta, pred_alt_minus_ref):
    r_pearson, _ = pearsonr(obs_beta, pred_alt_minus_ref)
    rho_spearman, _ = spearmanr(obs_beta, pred_alt_minus_ref)
    sign_concordance = np.mean(np.sign(obs_beta) == np.sign(pred_alt_minus_ref))
    print(f"Allelic Pearson r={r_pearson:.3f}, Spearman rho={rho_spearman:.3f}, Sign concordance={sign_concordance:.1%}")
    if sign_concordance < 0.65:
        print("WARNING: 参考基因训练模型常出现符号反转 (Sasse/Huang 2023)! 勿仅凭跨基因 R^2 下因果结论。")
```

| 常见评估失误场景 | 根因排查 | 修正原则 |
|---|---|---|
| **模型预测出某强增强子效应显著，实测患者队列 `eQTL` 刚好反向** | 在单参考基因组上练出的模型靠捕获邻近顺式共变关联，未能学习真正等位基因剂量斜率 | 对个人表达预测务必与 **`PrediXcan / SuSiE`** 等群体线性基线同台比拼符号一致率 |
| **短窗裁剪（`2 kb` 启动子）遗漏远端 `50 kb` 增强子重排影响** | 接收域过窄无法看见拓扑域 `TAD` 内远程调控激活子 | 切用 **`Enformer (196 kb)` / `Borzoi (524 kb)` / `AlphaGenome (1 Mb)`** 长窗架构 |

---

## 延伸阅读与参考文献

* **本篇新增关键词卡片**：
  * [基因组调控模型 Enformer 与 Borzoi 长窗预测](../关键词库/生物大模型/基因组调控模型Enformer与Borzoi长窗预测.md)
  * [个人基因组 eQTL 符号反转与跨基因评估陷阱](../关键词库/生物大模型/个人基因组eQTL符号反转与跨基因评估陷阱.md)
  * [DNA 长程大模型 Nucleotide Transformer 与 Evo 2 架构](../关键词库/生物大模型/DNA长程大模型NucleotideTransformer与Evo2架构.md)
* **核心文献**：
  1. **Avsec Ž, Agarwal V, Visentin D, et al. (2021).** *Effective gene expression prediction from sequence by integrating long-range interactions (Enformer).* Nature Methods 18:1196–1203.
  2. **Sasse A, Ng B, Spiro AE, et al. (2023).** *Benchmarking of deep neural networks for predicting personal gene expression from DNA sequence highlights shortcomings.* Nature Genetics 55:2060–2064.
  3. **Huang C, Shuai RW, Baokar P, et al. (2023).** *Personal transcriptome variation is poorly explained by current genomic deep learning models.* Nature Genetics 55:2056–2059.
  4. **Linder J, Srivastava D, Yuan H, et al. (2025).** *Predicting RNA-seq coverage from DNA sequence as a unifying model of gene regulation (Borzoi).* Nature Genetics 57:949–961.
