---
title: "03. 蛋白语言模型 ESM 与百万级结构检索 Foldseek"
topic: "08-蛋白质结构预测与功能设计"
order: 3
depth: "掩码语言模型 LLR、ESMFold 无 MSA 折叠与 3Di 结构字母表"
prerequisites: ["01. 蛋白质序列结构基础与同源建模原则", "02. AlphaFold 原理与置信度 pLDDT 和 PAE 解构"]
updated: "2026-12-17"
---

# 03. 蛋白语言模型 `ESM` 与百万级结构检索 `Foldseek`

> **本篇定位**：`AlphaFold` 虽然精准，却有两道物理脖子卡死了海量组学数据：① 它强依赖高质量深度同源比对（`MSA`），面对病毒、环境宏基因组里完全没有近亲序列的**孤儿基因（Orphan genes）**时往往瞬间抓瞎且耗时极高；② 拿预测出来的 2 亿个 `AFDB` 三维结构互相搜一遍远缘结构亲缘关系，传统三维刚体比对（`TM-align`）跑全库要算几百年！**蛋白语言模型（`ESM-2 / ESMFold / ESMC`）** 与 **离散结构字母表检索器（`Foldseek`）** 分别从“零 MSA 单序列折叠”与“三维变一维百万倍极速搜索”彻底重构了结构生物信息学基础设施。
> **读完你将能**：① 理解 `ESM-2` 掩码语言模型如何跳过显式 `MSA` 直接学会进化约束，并手算 **零样本突变效应对数似然比 `LLR = -2.7726` vs `+0.6931`**；② 分清 **`ESMFold`（无 MSA 单序列秒级出结构）vs `AF2`（深 MSA 精度上限高）** 的生态位分工；③ 吃透 **`Foldseek 3Di`** 如何把三维局部残基几何压缩为 `20` 个离散结构字母、以 `MMseqs2` 引擎在序列暮光区（`< 15%` 一致性）毫秒级挖出结构同源祖先。

---

## 1. 蛋白语言模型 `ESM-2` 与零样本突变致病性打分（`LLR`）

如果把数亿条天然蛋白序列看作一部演化了 38 亿年的生物语料库，“天然保留在群体中的序列”必须严格遵守热力学折叠与功能语法，任何破坏疏水核心或催化三联体的错义突变都已经被自然选择抹除。**蛋白语言模型（Protein Language Model, pLM，如 Meta **`ESM-2` / `ESMC` / `ESM3`**）** 在完全不构建 `MSA`、甚至完全不输入三维坐标的前提下，用海量蛋白序列做自监督**掩码预测（Masked Language Modeling, MLM）**：遮盖住序列第 $i$ 位的真实氨基酸，训练上亿参数的 Transformer 注意力层仅凭上下游整条序列语义，预测该位置上 20 种氨基酸的物理合理概率分布 $P(aa_i \mid S_{\setminus i})$（详参 [蛋白语言模型 ESM2 与零样本 LLR 预测](../关键词库/结构与设计/蛋白语言模型ESM2与零样本LLR预测.md)）！

### 1.1 零样本突变打分：`Log-Likelihood Ratio (LLR)` 手算演示

由于模型直接学到了序列上下文中的残基分布规律，无须拿湿实验标签重新微调（**Zero-shot**），即可量化模型在当前上下文中对替换残基相对于野生型的概率偏好（Brandes et al., 2023）：

$$
\mathrm{LLR} = \ln P(\mathrm{mut}_i \mid S_{\setminus i}) - \ln P(\mathrm{wt}_i \mid S_{\setminus i}) = \ln \frac{P(\mathrm{mut}_i \mid S_{\setminus i})}{P(\mathrm{wt}_i \mid S_{\setminus i})}.
$$

* **高度保守受约束位点示例**：模型根据上下文强烈偏好野生型 $P(\mathrm{wt}) = 0.80$，而替换残基在该语境下概率仅 $P(\mathrm{mut}) = 0.05$：
  $$\mathrm{LLR} = \ln\left(\frac{0.05}{0.80}\right) = \ln(0.0625) = \mathbf{-2.7726}$$
  （显著负值，表明模型认为该替换高度偏离其序列语境预期，提示可能损害结构或功能约束，是否真实致病或失活仍需实验/临床与结构证据确认！）；
* **上下文相容/模型偏好度较高替换示例**：野生型概率仅 $P(\mathrm{wt}) = 0.20$，而替代氨基酸在同类上下文语境概率为 $P(\mathrm{mut}) = 0.40$：
  $$\mathrm{LLR} = \ln\left(\frac{0.40}{0.20}\right) = \ln(2) = \mathbf{+0.6931}$$
  （正值，仅反映模型在该序列语境下对替代残基相对更偏好或容忍度高，**绝不能凭正号直接等价于热稳定性升高或功能增强！**）。

![ESM-2 掩码语言建模架构及示意位点 LLR = -2.7726 vs +0.6931 相对上下文偏好图（图注：第4位仅作概念示意，与下方第10位代码独立）](assets/08-03-esm-plm-and-zero-shot-llr.svg)

---

## 2. 单序列折叠 **`ESMFold` vs `AlphaFold2`**：深比对精度 vs 孤儿基因破局

从 `ESM-2` 内部提取出来的注意力图（Attention maps）天然高度对应三维残基接触矩阵，因此在其顶部直接挂上轻量 Folding Trunk 与结构模块就形成了 **`ESMFold`**（Lin et al., 2023）：完全抛弃 `HHblits / MMseqs2` 找 `MSA` 的漫长阶段，**只吃一条单序列即可端到端推理出原子级 3D 结构；在常规短中等长度蛋白上计入完整 `MSA` 检索时间对比，端到端吞吐可比标准 `AF2` 流水线快 1–2 个数量级（实际倍速取决于序列长度 $L$、GPU 显存硬件及 `MSA` 数据库是否预建内存索引）**！（详参 [单序列折叠 ESMFold 与孤儿基因建模](../关键词库/结构与设计/单序列折叠ESMFold与孤儿基因建模.md)）

| 评价维度 | `AlphaFold2 / ColabFold`（MSA 驱动） | `ESMFold`（单序列语言模型驱动） | **协同实战选择策略** |
|---|---|---|---|
| **深度同源 `MSA` 充足（如常见哺乳/植物保守基因）** | **在标准多同源基准中通常取得更高骨架与侧链精度**（共演化直接锁死远距接触） | 略微逊色于深 `MSA` 版 `AF2`（差约数个 GDT 点，取决于具体靶标复杂度） | 精细定点机制/对接基准优先跑 `AF2 / AF3` |
| **孤儿基因、快速演化病毒蛋白、宏基因组暗物质（`仅查询序列 / 无额外同源`）** | `MSA` 极浅甚至仅剩查询序列自身，进化轨道约束大幅削弱、精度明显下滑 | **公开基准观测到其在浅/单序列区间凭借语料隐式规则保持更稳健骨架，常优于裸序列 `AF2`** | 新基因组/宏基因组病毒蛋白初步结构建模首选 `ESMFold` 先出骨架 |
| **高通量批量初筛 / 设计漏斗重折叠** | 大规模 `MSA` 搜索磁盘与 CPU/IO 开销极为庞大 | 跳过 `MSA` 搜索步骤，单卡 GPU 前向推理适合先筛单链骨架 `scRMSD`（第 06 篇） | `ESMFold` 批量初筛 $\to$ `AF2/AF3` 精修复核 |

![MSA 深度与预测精度曲线对比：AF2 依赖深比对 vs ESMFold 破局宏基因组孤儿基因](assets/08-03-orphan-genes-esmfold-vs-af2.svg)

---

## 3. 结构检索革命 **`Foldseek`**：把三维骨架翻译成 20 字母 `3Di` 极速序列检索

当基因水平转移、远古分化或序列高速漂变把两条蛋白的一级序列一致性洗刷到 **`< 15%`** 以下时（甚至 `HMMER` 也回天乏术），只要双方三维骨架折叠依然相似，结构检索就能认出它们是失散亿年的亲戚。为什么过去 `DALI / TM-align` 没法全库检索 `2 亿+` 个 `AFDB` 结构，而 **`Foldseek`**（van Kempen et al., 2024）只用几秒就做到了？（详参 [结构快速检索 Foldseek 与 3Di 结构字母表](../关键词库/结构与设计/结构快速检索Foldseek与3Di结构字母表.md)）

* **神来之笔——`3Di` 结构字母表（20 个离散状态）**：
  * 与传统拿一维骨架二面角 $\phi/\psi$ 离散化（只看局部螺旋/折叠，丢光长程空间配合）不同，**`3Di` 为每个残基 $i$ 定义三维虚拟中心（Virtual center）并据此找出空间最近邻接触残基 $j$（Tertiary interaction neighbor），再用 10 维局部相对几何特征通过 VQ-VAE 量化映射到 `20` 个离散 `3Di` 字母**！
  * 这样一来，一条 3D 蛋白结构被**有损离散化压缩**成两行并行字母串：**常规氨基酸序列（AA）+ 等长结构字母序列（3Di）**（用信息受控压缩换取超高速检索）；
  * 随后 **`Foldseek` 直接复用极速的 `MMseqs2` $k$-mer 预过滤 + 带仿射空位的组合替换矩阵打分（`3Di` 矩阵 + 权重化 `AA` 矩阵）**，再用 LDDT / `TM-score` 重排——在 `Foldseek` 原论文（van Kempen et al., 2024）的 PDB / AFDB 基准测试中，在保持高远缘结构灵敏度的同时，**相对传统 `TM-align / DALI` 实现了 `4–5` 个数量级的检索加速**（实际总耗时受数据库规模、预索引驻留内存及 CPU 线程数影响）！
* **避坑提醒**：使用 `Foldseek` 做宏基因组或新物种功能注释时，默认按 `3Di+AA`（`--alignment-type 2`）打分；输出中的 `fident` 为 **`0–1` 比例值**，`qtmscore / ttmscore` 分别按查询或目标长度归一化，而 `alntmscore` 仅属局部比对段。筛选结构同源候选时须检查 **`E-value < 1e-3`**、`TM-score`（注意 `max(qtmscore, ttmscore) >= 0.50` 只要求单向归一化达标；若需约束整体对称相似，须同时核查 **`qtmscore`、`ttmscore` 与双向覆盖度 `qcov, tcov` (`-c 0.7 --cov-mode 0`)**），避免 40 aa 常见短模体拼出假同源。**切记：相似折叠与低 E 值只支撑保留“候选同源关系”，演化真同源与功能注释转移仍需系统发育或催化关键残基等独立证据！**（此外若改用 `--alignment-type 1` 纯 TM-align 模式，输出中的 `evalue` 字段语义会改变，不可直接套用 `3Di+AA` 模式的 `1e-3` 阈值！）

![Foldseek 3Di 离散局部空间相互作用编码成 20 字母序列并实现极速 Twilight 远缘检索图](assets/08-03-foldseek-3di-alphabet-and-speed.svg)

---

## 4. 实战工作流模板：`Foldseek easy-search` 破界注释与 `ESM-2` 零样本突变评分

```bash
# --- 模块 A：用 Foldseek 将孤儿蛋白预测结构比对到 AFDB/PDB/ESMAtlas（挖掘序列 <15% 的极远缘同源！） ---
# 1. 下载或构建目标结构数据库（例：pdb 或 afdb50 索引库）
# foldseek databases PDB pdb_db tmp_dir
# foldseek databases Alphafold/UniProt50 afdb50_db tmp_dir

# 2. 运行 3Di+AA 本地快速结构检索，输出含 qtmscore / ttmscore / alntmscore / lddt / evalue 的全字段表（注意 fident 为 0-1 比例）
foldseek easy-search \
  orphan_predictions/*.pdb \
  afdb50_db \
  orphan_struct_hits.tsv \
  tmp_dir \
  --alignment-type 2 \
  -e 1e-3 -c 0.7 --cov-mode 0 \
  --format-output "query,target,fident,alnlen,evalue,bits,qtmscore,ttmscore,alntmscore,lddt,qcov,tcov" \
  --threads 16
# 严格筛选候选：检查 evalue < 1e-3 且 qtmscore/ttmscore 达标（若仅取 max>=0.50 属单向归一化；对称整体相似须同时卡 qtmscore>=0.50 & ttmscore>=0.50 & qcov,tcov>=0.7！）
# 注意：若切换 --alignment-type 1，输出 evalue 含义变化，不可再沿用本条 1e-3 筛法！

# --- 模块 B：用 HuggingFace Transformers + ESM-2 (650M) 零样本计算掩码边际突变评分 LLR ---
python3 - <<'PY'
import torch
from transformers import AutoTokenizer, EsmForMaskedLM

model_id = "facebook/esm2_t33_650M_UR50D"
tok = AutoTokenizer.from_pretrained(model_id)
model = EsmForMaskedLM.from_pretrained(model_id).eval()

seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALEHHHHHH"
inputs = tok(seq, return_tensors="pt")
# 示例：对第 10 位 (1-based; EsmTokenizer 索引0为<cls>，故token索引10对应seq[9]) 计算单点 masked-marginals LLR
# 注意：全序列 masked-marginals 须为每个位点构造各自掩码上下文分别前向，算力开销显著高于单次野生型 wt-marginals 前向！
pos = 10  # 1-based residue index == EsmTokenizer token index (1..L)
masked_ids = inputs["input_ids"].clone()
masked_ids[0, pos] = tok.mask_token_id
with torch.no_grad():
    logits = model(masked_ids).logits[0, pos]
    log_probs = torch.log_softmax(logits, dim=-1)
wt_aa = seq[pos - 1]
wt_lp = log_probs[tok.convert_tokens_to_ids(wt_aa)].item()
for mut_aa in ["A", "D", "K", "W"]:
    llr = log_probs[tok.convert_tokens_to_ids(mut_aa)].item() - wt_lp
    print(f"{wt_aa}{pos}{mut_aa}: LLR = {llr:.4f}")
PY
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **蛋白语言模型与结构检索（本篇新增）**：[蛋白语言模型 ESM2 与零样本 LLR 预测](../关键词库/结构与设计/蛋白语言模型ESM2与零样本LLR预测.md) · [单序列折叠 ESMFold 与孤儿基因建模](../关键词库/结构与设计/单序列折叠ESMFold与孤儿基因建模.md) · [结构快速检索 Foldseek 与 3Di 结构字母表](../关键词库/结构与设计/结构快速检索Foldseek与3Di结构字母表.md)
* **前序衔接**：[BLAST 的 E 值与 BLOSUM 和 HMMER 检索](../关键词库/序列与演化/BLAST的E值与BLOSUM和HMMER检索.md) · [结构相似性度量 RMSD 与 TM-score](../关键词库/结构与设计/结构相似性度量RMSD与TM_score.md)

### 参考文献
1. **Lin Z, Akin H, Rao R, et al. (2023).** *Evolutionary-scale prediction of atomic-level protein structure with a language model (ESMFold / ESM-2).* Science 379(6637):1123–1130.
2. **van Kempen M, Kim SS, Tumescheit C, et al. (2024).** *Fast and accurate protein structure search with Foldseek.* Nature Biotechnology 42:243–246.
3. **Brandes N, Goldman G, Wang CH, Ye CJ, Ntranos V (2023).** *Genome-wide prediction of disease variant effects with a deep protein language model (ESM-1b).* Nature Genetics 55:1512–1522.
4. **Meier J, Rao R, Verkuil R, et al. (2021).** *Language models enable zero-shot prediction of the effects of mutations on protein function.* NeurIPS 2021.
