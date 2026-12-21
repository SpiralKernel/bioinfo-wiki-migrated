# 02｜DNA 基因组语言模型与顺式调控预测：`Enformer / Borzoi` 与 `Evo`

> **本篇定位**：人类基因组中超过 **98% 为非编码区**，大量 GWAS 风险位点落在距离靶基因数万甚至数十万 bp 之外的远端增强子上（详见[专题三第 06 篇](../03-GWAS与Post-GWAS/06-候选靶基因映射通路富集LDSC与多基因风险评分.md)）。以 `Enformer` 与 `Borzoi` 为代表的表观/转录轨道预测模型与以 `Nucleotide Transformer / Evo 2 / AlphaGenome` 为代表的基因大模型开启了“直接从原始碱基读取顺式调控语法”的新纪元；然而 ***Nature Genetics* 2023 两篇独立重磅评述却敲响了当头一棒：它们能完美解释不同基因之间的表达差异，却经常把同一个人基因组里的 `eQTL` 调控方向预测反了！**
>
> **前置衔接**：经典序列足迹模体与染色质可及性分析见[专题七第 03 篇](../07-转录调控网络剪接与因果推断/03-顺式调控模体PWM富集与染色质足迹分析.md)；多组学 eQTL 共定位详见[专题三第 05 篇](../03-GWAS与Post-GWAS/05-分子QTL共定位SMR与TWAS机制整合.md)。

---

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

## 二、重磅科学警钟：为什么“跨基因很高，个人基因组 `eQTL` 却倒转方向”？

`Enformer` 在论文测试集上预测参考基因组不同位点/不同基因间表达水平时相关性极高，令人满怀期待地直接拿它计算“参考等位 vs 突变等位”差值，用于零样本裁定 GWAS 罕见非编码突变的功能效应。

2023 年底，***Nature Genetics*** 背靠背发表了 **Sasse 等（2023）** 与 **Huang 等（2023）** 两项基于真实队列（如 ROSMAP 脑队列与 Geuvadis 配对全基因组+RNA-seq）的独立评测，揭露了一个极易被科研界误用的本质缺陷（图 11-02-2）：

![Sasse & Huang 2023 揭示的 Enformer 跨基因表现优异 vs 个体间 eQTL 符号反转困境](assets/11-02-personal-genome-eqtl-sign-failure.svg)

1. **混淆的两类完全不同的测试轴线**：
   * **跨基因预测（Across-gene prediction，基因 A vs 基因 B）**：看同一副参考基因组上，看懂“带强 TATA-box 与开放染色质的管家基因比沉默异染色质基因表达更高”，模型轻松刷出漂亮的高相关；
   * **跨个体差异预测（Across-individual / Personal Genome variation，同一基因上的 Ref vs Alt 携带者）**：这才是临床致病突变评估与 `eQTL` 任务真正关心的问题——改变这单个 SNP，究竟把基因表达**推高（正向 $+$）还是压低（负向 $-$）**？
2. **个人基因组 `eQTL` 的符号反转失效（Sign Failure）**：
   评测结果显示：面对队列人群中的真实 `eQTL` 位点，直接输入个人单倍型序列去问 `Enformer`，其预测个体间表达变异的相关性不仅极其微弱，甚至在不少位点上**完全搞反了正负方向（Sign flip）**——**还不如直接用基于人群统计回归拟合的简单线性 `PrediXcan` 规则基线！**
3. **根本成因剖析**：
   - 训练集本质上仅仅盯着“一套人类+小鼠参考基因组”的百万级基因组位置反反复复看，缺少“同一位点经历成千上万次微弱多态性自然扰动后的真实群体转录后果”监督信号；
   - 面对 `196 kb` 宽大窗内的多个弱连锁变异（LD）与深层远端抑制，梯度和预测差很容易被参考背景噪声掩盖。**因此严禁在未经人群实验或 `eQTL` 校准的前提下，单凭序列大模型的一次 `in silico` 打分就直接宣称某非编码变异是激活还是抑制增强子！**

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
