---
updated: "2026-12-30"
aliases: ["生物序列的 Transformer 核心机理、Tokenizer 与长上下文尺度律"]
---

# Transformer 如何表示序列和位置

> 同一段文字，按字拆和按词拆，会得到不同长度的输入。模型标称能处理一万个 token，能否读完一万个碱基？这取决于它如何把原始序列切成输入单位。

这些单位叫 token。[分词](../关键词库/生物大模型/生物序列分词1mer_kmer与BPE移码突变敏感性.md)决定一个单位包含什么，位置编码提供顺序信息，[自注意力](../关键词库/生物大模型/Transformer自注意力与FlashAttention亚二次复杂度.md)让每个位置结合其他位置的信息形成新的表示。

相关阅读　[基因组坐标与注释，为什么会差一个碱基？](../00-公共基座/格式与数据资源/基因组坐标体系与注释解析.md) · [蛋白语言模型与结构相似性](../08-蛋白质结构预测与功能设计/03-蛋白语言模型ESM与百万级结构检索Foldseek.md)

## 一、自注意力（Self-Attention）的 $O(L^2)$ 复杂度爆炸与亚二次突围

标准 `Transformer`（Vaswani 等, 2017）的核心在于让序列中第 $i$ 个位置直接与全序列任意第 $j$ 个位置计算两两关联权重：

$$\operatorname{Attention}(Q, K, V) = \operatorname{softmax}\!\left(\frac{Q K^\top}{\sqrt{d_k}}\right) V$$

其中的关键矩阵 $S = Q K^\top$ 维度严格为 **$L \times L$**（$L$ 为输入 Token 长度）。这意味着计算量与显存占用均随着序列长度呈**严格二次方 $O(L^2)$** 膨胀（图 11-01-1）：

![自注意力二次复杂度爆炸（256倍膨胀）与FlashAttention/Hyena突破对比](assets/11-01-transformer-attention-and-quadratic-scaling.svg)

* **精确算例对照**：当输入窗从普通启动子长度 **`L = 1,024` bp**（$1024^2 \approx \mathbf{1.05 \times 10^6}$ 项）扩大 `16` 倍至 **`L = 16,384` bp**（$16384^2 \approx \mathbf{2.68 \times 10^8}$ 项）时，单层单个注意力头的矩阵元素量瞬间暴涨 **`16² = 256` 倍**！若直接扩展到百万碱基（$10^6$ bp），单头矩阵需占用数万亿元素，任何硬件均无法承受。

| 突围技术路线 | 核心硬件或数学机制 | 复杂度 / 适用范围 | 代表生物大模型 |
|---|---|---|---|
| **`FlashAttention`** | 精确计算（非近似！）——借 GPU SRAM 分块平铺避免把庞大 $L \times L$ 矩阵物化写回慢速 HBM 显存 | 依然保留 $O(L^2)$ 计算浮点量，但显存降至线性 $O(L)$，提速 2–4× | `ESM-2`、`scGPT`、长上下文微调主力底座 |
| **CNN 预下采样 + Attention** | 前段利用多级卷积与池化把单碱基压缩为 `128 bp` 或 `32 bp` Token 后，再送入 Transformer | 缩短 $L$ 为 `1,536–16,384` 块 | `Enformer`（`196,608 bp`）、`Borzoi`（`524,288 bp`） |
| **状态空间 / 长卷积算子 (`Hyena`)** | 用快速傅里叶变换（FFT）隐式长卷积 + 数据依赖门控替代显式 $Q K^\top$ 矩阵乘法 | 复杂度压降至 **$O(L \log L)$ 或线性 $O(L)$** | `HyenaDNA`、`Evo / Evo 2`（`StripedHyena 2` `1M` bp） |

---

## 二、生物序列 Tokenizer 的三种流派与“单碱基移码灾难”

把连续的字母切成模型输入单位，叫作分词。举一个不含特殊符号的例子，`ABCDEFGHI` 可以拆成 9 个单字母，也可以拆成 `ABC / DEF / GHI` 三个不重叠的片段。若每次只向前移一个字母，得到 `ABC / BCD / CDE / DEF / EFG / FGH / GHI` 七个片段。相同长度的原文，经过三种切法，输入长度分别是 9、3 和 7。

因此比较上下文长度时，既要问最大 token 数，也要问这些 token 通常覆盖多少原始位置。

![1-mer单碱基 vs 6-mer固定网格 vs BPE子词对1bp缺失与SNP敏感性对比](assets/11-01-bio-tokenization-1mer-kmer-bpe-frameshift.svg)

1. **流派 A：单碱基分辨率（`1-mer`，如 `HyenaDNA`, `Evo`, `AlphaGenome`）**
   - 词表极小（仅 `A/C/G/T/N`），单碱基即 1 个 Token。
   - **最大优势**：序列坐标 `1:1` 精准映射，做 *in silico* 单碱基饱和诱变时绝无切分偏移；代价是序列长度 $L$ 最长，必须靠卷积降采样或 `Hyena` 算子支撑长上下文。
2. **流派 B：无重叠固定 $k$-mer（如 `Nucleotide Transformer`, 2025 默认 `6-mer`）**
   - 每连续 6 个碱基打包为一个词（如 `ATGCCC | TGACGT`），序列长度瞬间压缩为原来的 $1/6$（注意力矩阵计算骤减 **$36\times$**）。
   - **致命边界**：对 **1 bp 插入/缺失（Indel）极度脆弱**！设原始参考序列切分为 `[ATGCCC] [TGACGT] [GGAATT]`；如果在第 2 位点发生 1 bp 缺失，紧随其后的所有固定 6-mer 网格全部错移 1 位，重排为 `[AGCCC T] [GACGTG] [GAATT...]`——**只改 1 个碱基，下游 `100%` Token 编码全部替换为陌生词汇**（类似读框移码，却发生在非编码区本不该移码的位置！）。
3. **流派 C：BPE 子词压缩分词（如 `DNABERT-2`, Zhou 等, *ICLR*, 2024）**
   - 借用 NLP 数据压缩算法 Byte Pair Encoding，将高频共现序列动态合并为不等长词汇（`117M` 参数就能匹敌大得多模型）。
   - **优势与代价**：彻底消除了固定步长重叠冗余并缩减序列长；但单个 `SNP` 点突变如果恰好击中某个高频 `8-mer` 词，会迫使 BPE 把这一个词突然拆裂成两个短 Token，导致变异序列与参考序列**总 Token 数不等、位置坐标系对齐丢失**，下游做碱基级追踪需格外小心解码对齐。

---

## 三、位置编码（`RoPE / ALiBi`）外推与低秩微调（`LoRA`）数学

自注意力本身是**位置置换不变（Permutation-invariant）**的：如果不喂给位置编码，打乱基因或氨基酸顺序算出的结果完全相同！因此位置表示决定了“学在短序列，能否看懂长增强子”（图 11-01-3）：

![位置编码RoPE相对旋转内积与LoRA低秩微调256倍降参数学原理](assets/11-01-positional-encoding-rope-and-lora-math.svg)

### 1. 绝对位置编码 vs `RoPE`（旋转位置编码）与 `ALiBi`

- **绝对位置嵌入（Absolute PE）**：像为 `pos = 0..511` 各自查一张独立向量表。一旦微调或推理遇到第 `513` 号核苷酸，未训练过的位置索引直接崩溃，彻底锁死模型长度；
- **`RoPE`（Su 等, 2021）**：将位置信息乘以二维旋转矩阵 $R(\theta, m)$ 注入 Query 与 Key 向量。两个位置 $m$ 与 $n$ 做点积时满足精确三角恒等式：
  $$(R_m q)^\top (R_n k) = q^\top R_{n-m} k$$
  点积**严格只依赖于相对距离 $(n - m)$**！这种平移对称性天然贴合增强子-启动子相互作用仅取决于相对碱基距离的物理直觉（若要长距离外推至百万 bp，配合 NTK-aware 或 YaRN 调整基底频率 $\theta$）；
- **`ALiBi`（Press 等, 2022）**：不改特征向量，直接在注意力分数矩阵减去惩罚偏置 $m \cdot |i - j|$，实现平滑长度外推（`DNABERT-2` 等采用）。

### 2. 低秩微调 `LoRA`（Hu 等, *ICLR*, 2022）：如何让实验室单卡微调十亿大模型？

全量微调一个 10B 参数大模型需要保存多倍于模型体积的梯度与 Adam 优化器状态（往往超过百 GB 显存）。`LoRA` 假设针对特定生物下游任务（如分类致病突变、适应特定组织细胞）的权重更新量 $\Delta W$ 本身处于一个**极低维内在秩（Intrinsic Rank $r$）子空间**：

$$W = W_0 + \Delta W = W_0 + \frac{\alpha}{r}\, B A, \qquad W_0 \in \mathbb{R}^{d \times d},\; B \in \mathbb{R}^{d \times r},\; A \in \mathbb{R}^{r \times d}$$

- **精准降参算例**：冻结原大模型矩阵 $W_0$（例如维度 **`4,096 × 4,096 = 16,777,216`（约 `16.78M`）** 个参数），引入小秩 **`r = 8`** 的旁路低秩矩阵 $A$（`8 × 4,096 = 32,768`）与 $B$（`4,096 × 8 = 32,768`）：
  - 可训练参数合计仅 $32{,}768 + 32{,}768 = \mathbf{65{,}536}$ 个；
  - 仅是原本单矩阵参数量的 $\frac{65{,}536}{16{,}777{,}216} = \frac{1}{256}$（实现 **`256×`** 参数压缩；在大模型整体微调中总降参比例甚至可达 **`10,000×`** 级别），且推理部署时可直接合并回 $W_0 + \frac{\alpha}{r}BA$ 实现零额外延迟！

---

## 四、实战代码：`PEFT LoRA` 微调 DNA/蛋白基础模型 + `FlashAttention-2` 加载

```python
import torch
from transformers import AutoTokenizer, AutoModelForSequenceClassification
from peft import LoraConfig, get_peft_model, TaskType

# 1. 以 FlashAttention-2 + bf16 加载生物序列 Transformer 骨干，避开 O(L^2) 显存爆炸
model_id = "InstaDeepAI/nucleotide-transformer-v2-500m-multi-species"
tokenizer = AutoTokenizer.from_pretrained(model_id, trust_remote_code=True)
base_model = AutoModelForSequenceClassification.from_pretrained(
    model_id, num_labels=2, torch_dtype=torch.bfloat16,
    attn_implementation="flash_attention_2", trust_remote_code=True
)

# 2. 注入 r=8 低秩 LoRA 旁路：仅训练 ~0.2% 参数（例如 4096x4096 降至 65,536 参数）
lora_cfg = LoraConfig(
    task_type=TaskType.SEQ_CLS, r=8, lora_alpha=16, lora_dropout=0.05,
    target_modules=["query", "value"]
)
model = get_peft_model(base_model, lora_cfg)
model.print_trainable_parameters()

# 3. 验证 6-mer 分词在遇到 1 bp 移码插入后的 Token 破坏现象
seq_ref = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"
seq_ins = "ATGGCCAATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG" # 仅插入 1 个 A
print("Ref tokens:", tokenizer.tokenize(seq_ref)[:6])
print("Ins tokens:", tokenizer.tokenize(seq_ins)[:6]) # 观察非重叠 6-mer 全局右移重划
```

---

## 五、序列基础模型工程踩坑排障表

| 报错或训练异常 | 根本原因排查 | 处理对策 |
|---|---|---|
| **微调长序列（`> 8 kb`）瞬时报错 `CUDA OutOfMemoryError`** | 未开启 `flash_attention_2` 或注意力评分矩阵按 FP32 $O(L^2)$ 完整落盘显存 | 切换 `bf16 + flash_attention_2` 或选用亚二次骨架（`HyenaDNA / StripedHyena`）、开启 `gradient_checkpointing_enable()` |
| **验证集 `Loss` 突然归零过拟合，测试新位点完全盲猜** | 训练集含大量同源家族相似副本或微调学习率/Epoch 过大破坏了预训练 `RoPE` 权重 | 先按 **`MMseqs2` 或染色体留出切分**；降低 `LoRA` 学习率至 `1e-4` 并添加权重衰减与早停 |
| **携带 1 bp Indel 的致病突变打分毫无变动或异常波动** | 非重叠固定 `6-mer` / `BPE` 将下游所有词元框全部重组 | 对单碱基移码与剪接边界预测任务强制切用 **`1-mer` 单碱基分辨率模型**（如 `Evo 2 / AlphaGenome / SpliceAI`） |

---

## 延伸阅读与参考文献

* **本篇新增关键词卡片**：
  * [Transformer 自注意力与 FlashAttention 亚二次复杂度](../关键词库/生物大模型/Transformer自注意力与FlashAttention亚二次复杂度.md)
  * [生物序列分词 1-mer_k-mer 与 BPE 移码突变敏感性](../关键词库/生物大模型/生物序列分词1mer_kmer与BPE移码突变敏感性.md)
  * [位置编码 RoPE 外推与低秩微调 LoRA 原理](../关键词库/生物大模型/位置编码RoPE外推与低秩微调LoRA原理.md)
* **核心文献**：
  1. **Zhou Z, Ji Y, Li W, et al. (2024).** *DNABERT-2: Efficient Foundation Model and Benchmark For Multi-Species Genome.* ICLR 2024.
  2. **Dalla-Torre H, Gonzalez L, Mendoza-Revilla J, et al. (2025).** *Nucleotide Transformer: building and evaluating robust foundation models for human genomics.* Nature Methods 22:287–297.
  3. **Nguyen E, Poli M, Faizi M, et al. (2023).** *HyenaDNA: Long-Range Genomic Sequence Modeling at Single Nucleotide Resolution.* NeurIPS 2023.
  4. **Hu EJ, Shen Y, Wallis P, et al. (2022).** *LoRA: Low-Rank Adaptation of Large Language Models.* ICLR 2022.
