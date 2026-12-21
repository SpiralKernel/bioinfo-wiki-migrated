---
title: "07. 病毒组噬菌体挖掘：VirSorter2、CheckV 与宿主预测"
topic: "09-宏基因组与微生物组全流程"
order: 7
depth: "geNomad/VirSorter2 噬菌体识别、CheckV MIUViG/DTR 边界修剪、95% ANI vOTU 与 iPHoP 宿主预测"
prerequisites: ["03. 宏基因组组装、分箱 MAGs 与 CheckM2 质量评估", "04. 功能谱定量 HUMAnN3、基因目录与耐药毒力挖掘"]
updated: "2026-12-21"
---

# 07. 病毒组噬菌体挖掘：VirSorter2、CheckV 与宿主预测

> **本篇定位**：前 6 篇完成了细菌与古菌的定量、分箱与因果质控，但在肠道、海洋和土壤宏基因组中，数量往往比细菌高一个量级的**病毒组（Virome，主体为噬菌体 Phages）**却因缺乏像 `16S rRNA` 那样的通用保守标记基因而沦为“暗物质”。实际挖掘中最易犯的三类致命错：**直接把未修剪的前噬菌体（Prophage）侧翼细菌基因当成“病毒携带耐药基因/辅助代谢基因 AMG”发论文、拿全长组装不做 95% ANI 去冗余导致丰度定量严重双重计数、以及单靠一两条偶然匹配的 CRISPR 间隔区或 k-mer 就武断宣告新宿主！**
> **读完你将能**：① 区分 `geNomad` 与 `VirSorter2` 在短读/长读宏基因组中识别游离噬菌体与前噬菌体的算法优势；② 掌握 **`CheckV`** 的 `MIUViG` 完整度分级、`DTR` 环化确认与宿主侧翼边界修剪；③ 执行 **`95% ANI / 85% AF`** 的 `vOTU` 聚类并运行 **`iPHoP`** 完成多证据综合宿主推断。

---

## 1. 游离噬菌体与前噬菌体识别：`geNomad` vs `VirSorter2`

从宏基因组拼接得到的 Contigs（衔接 [专题九第 03 篇](03-宏基因组组装分箱MAGs与CheckM2质量评估.md)）中筛出病毒序列，既要捕获独立存在的**游离噬菌体（Free Phages）**，也要定位整合进细菌染色体内部的**前噬菌体（Prophages）**。两大现代主流引擎原理互补：

| 识别引擎 | 核心特征与算法架构 | 前噬菌体边界能力 | 速度与工程选型建议 |
|---|---|---|---|
| **`geNomad`** (Camargo et al., 2024) | 双分支融合：**标志蛋白隐马尔可夫轮廓（`>27万` 病毒/质粒/染色体标记）** + **核苷酸序列神经网络编码器**，联合区分病毒、质粒与染色体 | 内置条件随机场（`CRF`）直接定位并切出宿主染色体内的前噬菌体区段 | **极快、假阳性率更低**，尤其擅长把**质粒（Plasmids）**与噬菌体清晰剥离，推荐作为现代大队列默认首选 |
| **`VirSorter2`** (Guo et al., 2021) | 针对 `dsDNAphage / NCLDV / RNA / ssDNA / lavidaviridae` 五类病毒分别训练随机森林，综合病毒标志基因、基因密度、链切换率（Strand switch）与短基因占比 | 能检测前噬菌体，但官方强烈建议串联 `CheckV` 做宿主侧翼精准修剪 | 灵敏度高，对已知参考库外的新奇远缘短片段捕获较好，但运行耗时较长且质粒误报需额外质控 |

> [!TIP]
> **短读 vs 长读（HiFi/ONT）策略差异**：短读组装（`MEGAHIT / metaSPAdes`）常把高变噬菌体尾部纤维切碎，建议对 `< 5 kb` 的无环化碎片段保守过滤（仅在检测到完整病毒标志基因或 DTR 时放行）；长读组装能直接跨过重复区拿到单条完整的游离噬菌体与整段前噬菌体（含两侧细菌基因组上下文），极大降低假嵌合率。

---

## 2. `CheckV` 完整度分级、环化验证与宿主边界修剪

细菌分箱用 `CheckM2` 评估单拷贝基因（见[基因组完整度 CheckM2_MIMAG 标准与 dRep 去冗余](../关键词库/宏基因组/基因组完整度CheckM2_MIMAG标准与dRep去冗余.md)），但病毒没有通用单拷贝基因集！**`CheckV`**（Nayfach et al., 2021）通过两条途径估算病毒基因组完整度——优先基于与参考库病毒基因组的 `AAI` 长度比（`AAI-based`），无近缘参考时回退到病毒特异性 `HMM` 长度分布估计，并按 **`MIUViG`** 标准分级：

| `CheckV` 质量等级 | 核心判定标准（MIUViG 规范） | 工程准入建议 |
|---|---|---|
| **Complete（完整）** | 检测到**末端直接重复（`DTR`）**、末端反向重复（`ITR`）或完整前噬菌体附着位点，证明基因组物理闭环或全长 | 最高置信核心集，适合精细比较基因组与生命周期推断 |
| **High-quality（高质量）** | 估计完整度 **$\ge 90\%$** 且无显著宿主污染 | 推荐用于病毒多样性、辅助代谢基因（`AMG`）与演化树分析 |
| **Medium-quality（中质量）** | 估计完整度 **$50\% \text{--} 90\%$** | 可纳入物种级 `vOTU` 丰度定量与群落结构比较 |
| **Low-quality / Not-determined** | 完整度 **$< 50\%$** 或无法估计 | 易含组装碎片与假阳性，做功能基因挖掘时应剔除 |

> [!CAUTION]
> **致命红线——必须执行 `CheckV` 宿主侧翼边界修剪（Host Contamination Trimming）！**
> 整合态前噬菌体所在的细菌 Contig 往往两侧拖着数万碱基的宿主 DNA。若跳过 `CheckV` 直接拿原始 `VirSorter2` 预测 Contig 去跑 `CARD RGI`（见 [专题九第 04 篇](04-功能谱定量HUMAnN3基因目录与耐药毒力挖掘.md)）或 `DRAM-v`，**细菌染色体自带的抗生素耐药基因（`ARGs`）和核心代谢酶会被错算成“噬菌体携带的新型耐药/代谢基因”**！必须使用 `CheckV` 输出的 `proviruses.fna`（已按病毒/宿主基因转移概率突变点切净侧翼）+ `viruses.fna` 合并进入下游，并对任何疑似病毒 `AMG/ARG` 复核其上下游均被经典病毒标志基因夹持。

---

## 3. 物种级去冗余：`95% ANI / 85% AF` 聚类 `vOTU`

参照 **`MIUViG`** 社区标准（Roux et al., 2019），病毒物种操作分类单元（**`vOTU`**）定义为：**平均核苷酸一致性 `ANI ≥ 95%` 且覆盖较短基因组（Target）比例 `AF (Aligned Fraction) ≥ 85%`**。
* **手算直觉（为何必须同时卡 `ANI` 与 `AF`？）**：设病毒 A 长 `40 kb`，病毒 B 长 `45 kb`，二者共享一段 `10 kb` 高度保守的头部结构模块（局部 `ANI = 98.5%`），其余区域完全同源无关。若只看 `ANI ≥ 95%`，两条完全不同的噬菌体会被误合并进同一个 `vOTU`！计算覆盖率 $\text{AF} = 10\,\text{kb} / 40\,\text{kb} = \mathbf{25\%} \ll 85\%$，立刻正确拆分为两个独立 `vOTU`。
* **定量原则**：先将所有样本质控后的病毒 Contigs 合并聚类得到非冗余 `vOTU` 代表序列集，再把各样本质控读段比对到 `vOTU` 代表库，要求水平覆盖度（Breadth of coverage，如 **$\ge 75\%$** 基因组长度被读段覆盖，防止单段共享重复区制造假存在）达标后，再计算 `RPKM / TPM` 相对丰度。

---

## 4. 综合噬菌体–细菌宿主预测：`iPHoP` 多证据融合框架

单靠某一种信号预测噬菌体宿主极易顾此失彼（例如 `CRISPR` 间隔区特异性极高但仅覆盖不到 10% 的病毒；纯 `k-mer` 覆盖广但种属分辨率粗糙）。**`iPHoP`**（Roux et al., 2023）通过机器学习框架整合 **6 类独立信号**，并在 `GTDB` 标准化分类体系上输出校准后的置信分（**Confidence Score**）：
1. **直接序列相似信号（高特异、近缘敏感）**：① 宿主基因组中的 **CRISPR 间隔区（Spacers）**匹配；② 宿主染色体上的同源 **前噬菌体 `BLASTn`** 片段；③ 共享同源 `tRNA` 基因；
2. **宿主–病毒共演化无对齐信号（广覆盖、远缘敏感）**：④ `WIsH`（马尔可夫链寡核苷酸模型）；⑤ `PHP`（高斯 `k-mer` 模型）；⑥ `RaFAH`（基于蛋白同源的随机森林宿主框架）及 `VHMatcher` 距离特征。
* **阈值准则**：`iPHoP` 默认以 **Confidence Score $\ge 90$**（对应属水平经验 **FDR $< 10\%$**）作为高置信宿主输出；若追求极高特异度（如筛选候选临床噬菌体疗法靶向株），应优先采纳 **Score $\ge 95$** 且同时获得 CRISPR/前噬菌体直接匹配与同样本 MAG 共存支持的配对。

---

## 5. 完整可审计流水线：`geNomad + CheckV + vOTU + iPHoP`

```bash
# 1. geNomad 识别游离噬菌体与整合前噬菌体（自动剥离质粒污染）
genomad end-to-end --cleanup --splits 8 contigs_ge5kb.fasta genomad_out/ genomad_db/

# 2. CheckV 质量评估、DTR 环化检测与前噬菌体宿主侧翼修剪
checkv end_to_end genomad_out/contigs_ge5kb_summary/contigs_ge5kb_virus.fna \
  checkv_out/ -d checkv-db-v1.5 -t 16
cat checkv_out/viruses.fna checkv_out/proviruses.fna > checkv_trimmed_viruses.fna

# 3. 按 MIUViG 标准 (95% ANI, 85% AF) 聚类非冗余 vOTU 代表集（使用 CheckV 官方辅助脚本）
makeblastdb -in checkv_trimmed_viruses.fna -dbtype nucl -out votu_db
blastn -query checkv_trimmed_viruses.fna -db votu_db \
  -outfmt '6 std qlen slen' -max_target_seqs 10000 -out viral_blast.tsv -num_threads 16
python anicalc.py -i viral_blast.tsv -o viral_ani.tsv
python aniclust.py --fna checkv_trimmed_viruses.fna --ani viral_ani.tsv \
  --out votu_clusters.tsv --min_ani 95 --min_tcov 85 --min_qcov 0

# 4. 提取 Medium-quality 及以上 vOTU 代表序列后，运行 iPHoP 预测细菌宿主
iphop predict --fa_file hq_mq_votu_reps.fna --db_dir iphop_db/ --out_dir iphop_out/ --num_threads 16
```

```python
import pandas as pd

# 5. Python 审计脚本：按 MIUViG 过滤 CheckV 质量表，并合并高置信 iPHoP 宿主预测 (Score >= 90)
qc = pd.read_csv("checkv_out/quality_summary.tsv", sep="\t")
valid_viruses = qc[
    qc["checkv_quality"].isin(["Complete", "High-quality", "Medium-quality"])
    & (qc["contamination"] < 10.0)
]
hosts = pd.read_csv("iphop_out/Host_prediction_to_genus_m90.csv")
merged = valid_viruses.merge(hosts, left_on="contig_id", right_on="Virus", how="left")
print(f"保留 >=Medium 质量病毒: {len(valid_viruses)} 条; 获高置信属级宿主预测: {merged['Host genus'].notna().sum()} 条")
```

---

## 6. 病毒组挖掘常见排障自查表 & 参考文献

| 异常信号 / 常见坑点 | 根因排查 | 修正对策 |
|---|---|---|
| 检出大量“病毒携带 `ARGs` 或核糖体蛋白基因” | 直接对未修剪前噬菌体做注释，把侧翼细菌基因算进了病毒体内 | 强制改用 `CheckV` 修剪后的 `proviruses.fna`，核查目标基因两侧均有病毒标志基因 |
| 某 `vOTU` 在全队列中普遍存在但只覆盖了极窄片段 | 读段比对未设覆盖广度门槛，跨噬菌体保守尾纤/整合酶区域引发假阳性映射 | 定量时要求单个 `vOTU` 至少 **`≥ 75%` 基因组长度被 ≥ 1× 覆盖**，未达标置零 |
| `VirSorter2` 报出成百上千条极短片段且 `CheckV` 全标 `Not-determined` | 未滤除质粒、真核/宿主低复杂度片段或 `< 5 kb` 组装残片 | 联合 `geNomad` 过滤质粒；对 `< 5 kb` 片段仅保留含 `DTR` 或明确病毒 hallmark 基因者 |
| `iPHoP` 报出的预测宿主在该样本细菌谱中完全不存在 | 参考库未包含该生境特有菌，或纯 `k-mer` 模型匹配到远缘近亲属 | 使用 `iphop add_to_db` 把同样本高质 `MAGs` 扩充进自定义宿主库再重新预测 |

### 参考文献
1. **Camargo AP, Roux S, Schulz F, et al. (2024).** *Identification of mobile genetic elements with geNomad.* Nature Biotechnology 42:1303–1312.
2. **Guo J, Bolduc B, Zayed AA, et al. (2021).** *VirSorter2: a multi-classifier, expert-guided approach to detect diverse DNA and RNA viruses.* Microbiome 9:37.
3. **Nayfach S, Camargo AP, Schulz F, et al. (2021).** *CheckV assesses the quality and completeness of metagenome-assembled viral genomes.* Nature Biotechnology 39:578–585.
4. **Roux S, Adriaenssens EM, Dutilh BE, et al. (2019).** *Minimum Information about an Uncultivated Virus Genome (MIUViG).* Nature Biotechnology 37:29–37.
5. **Roux S, Camargo AP, Coutinho FH, et al. (2023).** *iPHoP: An integrated machine learning framework to maximize host prediction for metagenome-derived viruses of archaea and bacteria.* PLOS Biology 21(4):e3002083.
