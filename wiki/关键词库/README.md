---
title: "关键词库 · 总目录"
updated: "2026-12-17"
---

# 关键词库

关键词库是主干长文的**随查随用词卡系统**，收录高频测序原理、仪器厂商与平台参数、数据格式、变异概念及核心软件。

每张词卡坚持 **“精炼、说人话、直击坑点”** 四段式体例（约 450～1,000 字）：
1. **一句话定义**：不兜圈子，用日常可懂的话讲清本质。
2. **核心机制 / 关键参数表**：用最紧凑的结构呈现关键事实或对比。
3. **高频误区与坑点**：点出分析或阅读文献时最容易混淆的边界。
4. **延伸阅读**：直接链回对应的主干长文深入学习。

---

## 一、测序原理

| 词条 | 一句话摘要 |
|---|---|
| [Sanger 链终止测序](测序原理/Sanger链终止测序.md) | 用缺 3′-OH 的 ddNTP 制造长度梯度，经毛细管电泳按长度还原序列 |
| [边合成边测序（SBS）](测序原理/边合成边测序-SBS.md) | 借助 3′-可逆终止阻断实现“每轮只加一个碱基、拍照后解除阻断”的高通量读出 |
| [桥式扩增与 ExAmp](测序原理/桥式扩增与ExAmp.md) | 在流动槽表面将单条模板指数复制成空间独立的克隆簇，以跨越光学信噪比门槛 |
| [Phasing 与 Pre-phasing](测序原理/Phasing与Pre-phasing.md) | 簇内模板在循环测序中出现滞后或提前，导致信号串扰和读段尾端质量衰减 |
| [滚环扩增 RCA 与 DNB](测序原理/滚环扩增RCA与DNB.md) | 聚合酶绕原始单链圆环线性复制出数百份串联拷贝并折叠成 DNA 纳米球，阻断扩增误差跨代传播 |
| [cPAS 与 Avidity 亲合力测序](测序原理/cPAS与Avidity亲合力测序.md) | 两种区别于传统 SBS 的高通量光学读出化学：DNBSEQ 阵列锚定聚合与 Element 解耦识别/延伸的亲合力测序 |
| [同聚物与 Flowgram](测序原理/同聚物与Flowgram.md) | 连续相同碱基（如 AAAAA）在非终止流式测序中的信号累加表示，是 Indel 长度误判的核心来源 |
| [Phred 质量值](测序原理/Phred质量值.md) | 用对数刻度 $Q = -10\log_{10}p$ 表示碱基识别错误概率；算术平均 Q 值不等价于平均错误率 |
| [ZMW 零模波导孔与 SMRTbell](测序原理/ZMW零模波导孔与SMRTbell.md) | 仄升尺度光学观察孔与发夹闭合环形文库，支持单个聚合酶连续绕圈合成与动力学修饰检测 |
| [HiFi 与 CCS 同分子共识](测序原理/HiFi与CCS同分子共识.md) | 对同一 SMRTbell 分子多圈 subreads 对齐纠错，在 15–20 kb 长度上实现 Q30+ 高精度 |
| [纳米孔 Squiggle 与碱基识别](测序原理/纳米孔Squiggle与碱基识别.md) | 4–6 nt $k$-mer 连续穿过纳米孔产生的时序电流轨迹，需用神经网络联合解码序列与时间对齐 |
| [直接 RNA 与表观修饰测序](测序原理/直接RNA与表观修饰测序.md) | 绕过 PCR 与化学转化，直接从原生 DNA/RNA 分子的动力学或电流信号同步检出 `5mC`/`m6A` 修饰 |

---

## 二、测序仪器与厂商

> **说明**：测序仪通量、读长和化学版本更新极快，厂商卡片仅作技术路线与机型谱系概览，具体采购与实验设计请以厂商最新官方规格书为准。

| 厂商 | 核心技术路线 | 典型代表机型 |
|---|---|---|
| [Illumina](仪器与厂商/Illumina.md) | 桥式/ExAmp 簇 + 可逆终止 SBS（含 XLEAP-SBS 双色化学） | NovaSeq X / X Plus、NextSeq 1000/2000、MiSeq i100 |
| [华大智造（MGI）](仪器与厂商/华大智造-MGI.md) | 单链环化 + 滚环扩增 DNB + 规则阵列 cPAS / CoolMPS | DNBSEQ-T20×2、DNBSEQ-T7、DNBSEQ-G400、DNBSEQ-G99 |
| [Thermo Fisher（ABI / Ion Torrent）](仪器与厂商/ThermoFisher-ABI与IonTorrent.md) | 一代 Sanger 毛细管电泳；二代半导体 ISFET 离子 pH 测序 | Applied Biosystems 3730xl / SeqStudio；Ion Genexus / GeneStudio S5 |
| [Element Biosciences](仪器与厂商/Element-Biosciences.md) | 滚环放大 + Avidity 亲合力测序（解耦碱基识别与链延伸） | AVITI、AVITI24 |
| [PacBio](仪器与厂商/PacBio.md) | 三代 SMRT 零模波导孔 HiFi 长读长；二代 SBB 边结合边测序 | Revio、Vega、Sequel IIe；Onso |
| [Oxford Nanopore Technologies](仪器与厂商/Oxford-Nanopore.md) | 蛋白纳米孔单分子实时离子电流读出、直接甲基化与 Direct RNA | MinION、GridION、PromethION |

---

## 三、格式与质控

| 词条 | 一句话摘要 |
|---|---|
| [FASTA 与 FASTQ](格式与质控/FASTA与FASTQ.md) | FASTA 只存序列与标题，FASTQ 额外逐碱基保存 Phred 质量字符；注意双端同步与加号陷阱 |
| [文库接头与 Index Hopping](格式与质控/文库接头与IndexHopping.md) | 接头负责文库固定与引物定位，样本索引用于混测拆分；UDI 是拦截标签跳跃的关键 |
| [插入片段与双端测序](格式与质控/插入片段与双端测序.md) | 区分读长、插入片段与接头读穿；PE150 在长插入留空隙，在短片段下则两端重叠或读穿 |
| [UMI 与细胞条形码](格式与质控/UMI与细胞条形码.md) | 细胞条形码标记捕获单元，UMI 标记同一单元内的原始分子；标签过短会引发碰撞丢失 |
| [测序深度与覆盖广度](格式与质控/测序深度与覆盖广度.md) | 按泊松分布，10× 均值下仍有近 46% 位点低于 10×；30× 才让 ≥10× 覆盖逼近 100% |
| [FastQC 与 fastp](格式与质控/FastQC与fastp.md) | FastQC 体检、fastp 清洗、MultiQC 汇总、NanoPlot/Chopper 处理长读长；须结合设计解读 |
| [基因组坐标与 GFF3/GTF](格式与质控/基因组坐标与GFF3_GTF.md) | 0-based BED vs 1-based GFF3/VCF；负链逆序反向互补拼接与跨外显子 CDS `phase` |
| [命令行文本流 AWK 与 Sort 区域排序陷阱](格式与质控/命令行文本流AWK与Sort区域排序陷阱.md) | `awk -F'\t'` 锁制表符防 GTF 属性列炸裂；`grep` 精确防 `chr10`；`LC_ALL=C sort` 与版本核型序对齐 |
| [区间交集 Bedtools 与染色体核型排序](格式与质控/区间交集Bedtools与染色体核型排序.md) | 精准区分 `-f 0.5`、`-F 0.5` 与双向 `-f 0.5 -r`；`-sorted -g` 以常数 $O(1)$ 内存流式扫描避免 OOM |
| [跨物种直系同源映射与 1 对多富集稀释](格式与质控/跨物种直系同源映射与1对多富集稀释.md) | 非模式 `1-to-many` 展开致富集命中膨胀与分母偏差，应先按原基因归并或借助 `eggNOG-mapper` 原生注释 |
| [泛基因组图格式 GFA 与 rGFA 及 GAF 规范](格式与质控/泛基因组图格式GFA与rGFA及GAF规范.md) | `GFA` 用 `S/L/W` 表达图拓扑、`rGFA` 用 `SN/SO/SR=0` 锚定主参考、`GAF` 作为标准长/短读段图比对通用输出 |

---

## 四、变异与比对

| 词条 | 一句话摘要 |
|---|---|
| [SAM 与 BAM 及 CRAM](变异与比对/SAM与BAM及CRAM.md) | 存储序列比对记录；区分主/次级/补充比对、`MAPQ=255` 不可用含义与 `@RG` 读组硬约束 |
| [SNV 与 Indel 与 MNV](变异与比对/SNV与Indel与MNV.md) | 锚定碱基保证非空表示；顺式 MNV 相位会彻底改变蛋白密码子后果，切忌盲目拆分 |
| [基因型似然与 PL/GQ](变异与比对/基因型似然与PL_GQ.md) | `PL` 衡量相对似然，`GQ` 衡量最佳基因型信心；低深度下杂合等位平衡波动极大 |
| [GVCF 与联合分型](变异与比对/GVCF与联合分型.md) | 用参考块与 `<NON_REF>` 区分高置信 `0/0` 与无覆盖 `./.`，避免简单拼接合并扭曲频率 |
| [小变异检测工具选型](变异与比对/小变异检测工具选型.md) | 沿测序平台（短读长 / HiFi / ONT）× 遗传模型（生殖系 / 体细胞 / 多倍体）精准选型 |
| [结构变异 SV 信号与类型](变异与比对/结构变异SV信号与类型.md) | ≥50 bp 片段增减、倒位与易位在异常读对、分裂读段、深度和长读长中的证据指纹 |
| [VCF 中的 SVTYPE 与 BND](变异与比对/VCF中的SVTYPE与BND.md) | 符号区间与 Breakend 四种方括号方向、VCF 4.3/4.5 `SVLEN` 差异与 1 连接占 2 行 |
| [CNV 与 Log2Ratio 及 LOH](变异与比对/CNV与Log2Ratio及LOH.md) | 深度校正与分段反映剂量，拷贝中性 LOH 必须联合 BAF 才能从正常深度中揪出 |
| [PAV 与泛基因组比较](变异与比对/PAV与泛基因组比较.md) | 将预设对象折叠为存在/缺失；严谨群体 PAV 矩阵须保留 `NA` 状态而非强行填 `0` |
| [串联重复 STR 与 VNTR](变异与比对/串联重复STR与VNTR.md) | 首尾相接的串联重复阵列；内部中断与锚定碱基使总长 ÷ 单元长经常失效 |
| [转座子插入 TE 与 TSD](变异与比对/转座子插入TE与TSD.md) | 伴随靶位点重复 TSD 的移动元件插入；切忌把 `RepeatMasker` 参考注释当成样本变异 |
| [重复区检测工具选型](变异与比对/重复区检测工具选型.md) | `ExpansionHunter`（短读长 `CN`）、`TRGT`（HiFi `AL/MC`）与 `xTea/ngs_te_mapper2` 选型 |
| [VCF 标准化与 bcftools 表达式](变异与比对/VCF标准化与bcftools表达式.md) | `bcftools norm` 左对齐拆分；`FMT` 与 `INFO` 层级及 `&`（同一样本）vs `&&`（跨样本）区别 |
| [变异基准评估与 GIAB](变异与比对/变异基准评估与GIAB.md) | 固定真值集、高置信 BED 与单倍型等价匹配；避开只取交集制造的 100% 评估假象 |
| [变异注释 SnpEff 与 VEP](变异与比对/变异注释SnpEff与VEP.md) | `ANN/CSQ` 为“等位×转录本×后果”映射；忌整行 `grep HIGH` 误伤同位点良性 ALT |

---

## 五、群体遗传与选择

| 词条 | 一句话摘要 |
|---|---|
| [等位基因频率与 MAF/MAC](群体遗传与选择/等位基因频率与MAF_MAC.md) | 频率以有效拷贝为分母；切忌直接用两群体 MAF 相减，小样本还须核查 MAC 计数 |
| [Hardy-Weinberg 平衡与 Wahlund 效应](群体遗传与选择/Hardy-Weinberg平衡与Wahlund效应.md) | 单点随机配对预期；亚群混合不拆分会制造 $2\mathrm{Var}(p)$ 表观杂合不足 |
| [有效群体大小与遗传漂变](群体遗传与选择/有效群体大小与遗传漂变.md) | 有限配子抽样带来的随机游走；$N_e$ 决定漂变噪声强弱，往往远小于普查头数 $N_c$ |
| [核苷酸多样性 $\pi$ 与 Watterson $\theta_W$](群体遗传与选择/核苷酸多样性pi与Watterson_theta.md) | 成对差异与归一化分离位点数；算多样性必须保留不变参考位点与动态缺失分母（`pixy`） |
| [连锁不平衡 D、r² 与 D′](群体遗传与选择/连锁不平衡D_r2与D撇.md) | D 衡量单倍型共现偏差，D′ 衡量是否触及频率极限，r² 衡量线性预测力；频率悬殊时 D′=1 仍可低至 r²=0.111 |
| [LD 衰减与遗传图距 cM](群体遗传与选择/LD衰减与遗传图距cM.md) | 重组率决定衰减速度而非固定碱基长度；混合独立群体会凭空制造假性 LD，跨群衰减须先等样本量下采样 |
| [LD 剪枝与 Clumping](群体遗传与选择/LD剪枝与Clumping.md) | Pruning 无表型去冗余供 PCA/ADMIXTURE；Clumping 围绕 P 值聚合 Lead SNP；选择扫描严禁提前剪枝 |
| [主成分分析 PCA 与参考投影](群体遗传与选择/主成分分析PCA与参考投影.md) | 标准化矩阵 SVD 分解；符号可任意翻转，极易被局部倒位高 LD 块、近亲家系与不平衡采样劫持 |
| [ADMIXTURE 混合模型与 K 值陷阱](群体遗传与选择/ADMIXTURE混合模型与K值陷阱.md) | Q×F 混合模型拟合基因型；最低 CV 误差不等于自然界真实祖先数，高漂变小群易先呈现 100% 纯色条带 |
| [低深度似然 ANGSD 与 NGSadmix](群体遗传与选择/低深度似然ANGSD与NGSadmix.md) | 2× 深度硬分型漏检 50% 杂合子；ANGSD/PCAngsd/NGSadmix 直接跨基因型似然概率积分免硬判决 |
| [群体分化指数 FST 与 dXY](群体遗传与选择/群体分化指数FST与dXY.md) | FST 受群内 π 调制、dXY 仅看绝对分歧；窗口合须用 Ratio of sums 且严禁将负 FST 归零，联合排雷 BGS 假岛 |
| [亲缘关系 IBS、IBD 与 GRM](群体遗传与选择/亲缘关系IBS_IBD与GRM.md) | IBS 仅状态一致、IBD 追踪同祖同源片段；中心化 GRM 出现负协方差正常，混合结构用 KING 鉴近亲 |
| [连续纯合片段 ROH 与 FROH](群体遗传与选择/连续纯合片段ROH与FROH.md) | 长 ROH 指向近期近交（100/(2g) cM）、短片反映古瓶颈；计算 FROH 须先合并重叠区间且只除常染色体可评估长 |
| [Tajima's D 与位点频率谱 SFS](群体遗传与选择/Tajima_D与位点频率谱SFS.md) | 对比 π 与 θW 差值检测稀疏单例或中频过剩，极易受种群扩张与瓶颈全局偏移干扰 |
| [CLR 与 XP-CLR 扫荡检测](群体遗传与选择/CLR与XP-CLR扫荡检测.md) | CLR 用全基因组经验 SFS 当中性基准吸收历史波动；XP-CLR 加权检验跨群体衍生频谱变化 |
| [群体分支统计量 PBS](群体遗传与选择/群体分支统计量PBS.md) | 借三群体与对数变换 T=-ln(1-FST) 把无方向成对分化精确分解到唯一加速进化的目标枝 |
| [EHH、iHS 与 XP-EHH 单倍型扫描](群体遗传与选择/EHH_iHS与XP-EHH单倍型扫描.md) | iHS 比较未固定前衍生/祖先延伸积分，XP-EHH 跨群体接力已固定硬扫荡；需严格分相、cM 图谱与极化 AA |
| [H12 与 H2/H1 软扫荡检验](群体遗传与选择/H12与H2_H1软扫荡检验.md) | 先借合并前两大单倍型的 H12 捕出扫荡区，再用 H2/H1 区分一家独大（硬扫荡）与多背景并驾（软扫荡） |
| [共祖理论与 PSMC / MSMC2 / SMC++](群体遗传与选择/共祖理论与PSMC_MSMC2_SMC++.md) | Kingman 共祖定年高度依赖 μ 与世代时间 g；区分 PSMC（远古盲区多）到 GONE（近百代）各工具时间窗 |

---

## 六、GWAS 与 Post-GWAS

| 词条 | 一句话摘要 |
|---|---|
| [遗传剂量与 RINT 表型转换](GWAS与Post-GWAS/遗传剂量与RINT表型转换.md) | 填充期望剂量 `P(1)+2P(2)` 压缩不确定性；RINT 秩正态转换后效应量严禁再乘原表型 SD 还原物理单位 |
| [群体混杂与膨胀因子 λGC](GWAS与Post-GWAS/群体混杂与膨胀因子lambdaGC.md) | 未控群体背景使假斜率经 Cov(g,z)/Var(g) 泄漏；λGC > 1 可来自真多基因结构而非全是分层失控 |
| [有效检验数 simpleM 与多重校正](GWAS与Post-GWAS/有效检验数simpleM与多重校正.md) | simpleM 按基因型相关矩阵 99.5% 累计特征值估算 Meff；人类 5e-8 阈值绝不可无脑硬套非人或芯片设计 |
| [线性混合模型 LMM 与 REML](GWAS与Post-GWAS/线性混合模型LMM与REML.md) | 随机效应 GRM 控制近亲与重复测量相关性（DE=1+(m-1)ICC）；REML 扣除固定自由度且遗传力随环境变动 |
| [LOCO 与近端污染](GWAS与Post-GWAS/LOCO与近端污染.md) | 目标位点及其高 LD 邻居进入 GRM 会自吸信号导致近端污染；LOCO 留出染色体标记列而非留出样本 CV |
| [FarmCPU 与 BLINK 多位点模型](GWAS与Post-GWAS/FarmCPU与BLINK多位点模型.md) | 迭代挑出 pseudo-QTN 吸收强峰后再重扫；BLINK 用 LD 与固定 BIC 取代 FarmCPU 物理分箱与随机模型 |
| [二分类 OR 与 Firth 和 SPA 校正](GWAS与Post-GWAS/二分类OR与Firth和SPA校正.md) | OR 具非可折叠性且不同于风险比；Firth 修正系数分离发散，SPA 鞍点近似校准极不平衡尾部 P 值 |
| [罕见变异 Burden 与 SKAT 检验](GWAS与Post-GWAS/罕见变异Burden与SKAT检验.md) | Burden 直接加总剂量遇相反效应会抵消归零；SKAT 先平方再累加保双向证据；SKAT-O 在两者间自适应权衡 |
| [GWAS 结果 Harmonization 与 Meta 分析](GWAS与Post-GWAS/GWAS结果Harmonization与Meta分析.md) | 翻转效应等位须同步反号 BETA 与 1-EAF；严防频率近 0.5 的 A/T、C/G 回文 SNP 链方向歧义 |
| [条件分析 COJO 与边际联合效应](GWAS与Post-GWAS/条件分析COJO与边际联合效应.md) | 单标记边际效应等于 LD 矩阵乘真联合效应；COJO 用参考 LD 逐步拆分多独立信号但对极高共线/失配敏感 |
| [精细定位 PIP 与可信集合 CS](GWAS与Post-GWAS/精细定位PIP与可信集合CS.md) | 95% 可信集合指该最小集合以 95% 概率囊括该独立信号，绝非每个成员各占 95%；多信号 PIP 总和为因果数期望 |
| [SuSiE 模型与 LD 匹配诊断](GWAS与Post-GWAS/SuSiE模型与LD匹配诊断.md) | SuSiE 将效应分解为 L 个单效应之和；跑汇总 SuSiE-RSS 前必用 kriging_rss 排查参考 LD 失配幽灵峰 |
| [分子 QTL 与组织细胞混杂](GWAS与Post-GWAS/分子QTL与组织细胞混杂.md) | 总表达不变时 sQTL 仍可由剪接比例驱动；Bulk 组织 eQTL 需分辨细胞内调控与细胞比例 c 中介混杂 |
| [共定位 coloc H0 至 H4 与多信号模型](GWAS与Post-GWAS/共定位coloc_H0至H4与多信号模型.md) | 区分共享因果（H4）与不同变异连锁撞车（H3）；防条件比例 H4/(H3+H4) 假高自信，多信号须用 coloc.susie |
| [SMR、HEIDI 与 TWAS 统计边界](GWAS与Post-GWAS/SMR_HEIDI与TWAS统计边界.md) | SMR 估计强顺式工具比值、HEIDI 检异质（未拒绝≠证因果）；TWAS 易受共调控连坐；三者均不独排水平多效 |
| [靶基因映射与坐标区间重叠](GWAS与Post-GWAS/靶基因映射与坐标区间重叠.md) | 区分 0-based/1-based、正负链 TSS 与基因体距离差异，整合 3D 接触/eQTL 排序并用 MAGMA 校正长度与 LD |
| [LDSC 截距遗传力与遗传相关](GWAS与Post-GWAS/LDSC截距遗传力与遗传相关.md) | 斜率估 SNP 遗传力、截距识别真实分层膨胀；双性状 rg 天然穿透样本重叠偏倚且须区分观测表型相关 rP |
| [多基因风险评分 PRS 与跨祖源衰减](GWAS与Post-GWAS/多基因风险评分PRS与跨祖源衰减.md) | PRS-CS/LDpred2 连续收缩优于 C+T；严禁 Base/Target 样本重叠泄漏，跨祖源预测力因 LD/MAF 差异大幅跌落 |

---

## 七、转录组与多组学

| 词条 | 一句话摘要 |
|---|---|
| [计数丰度、TPM 与 CPM 区分](转录组与多组学/计数丰度TPM与CPM区分.md) | CPM 只按深度缩放、TPM 含长度归一且总和恒为 10^6；两者皆丢深度或锁封闭，严禁喂给 DESeq2 |
| [文库大小因子与组成偏差](转录组与多组学/文库大小因子与组成偏差.md) | 总计数相同（800 vs 800）仍受少数高表达暴涨挤压；median-of-ratios 因子 1.414/0.707 救回真倍数 |
| [负二项离散度与 VST 变换](转录组与多组学/负二项离散度与VST变换.md) | 负二项方差 μ+αμ² 决定深度仅压缩 1/μ 而非离散度 α 下限；探索 PCA/聚类须用 VST 且慎解 blind 参数 |
| [RNA 设计矩阵与交互对比](转录组与多组学/RNA设计矩阵与交互对比.md) | 配对设计吸收供体基线降方差；交互主效应仅归属参考水平，复合对比标准误必须计入协方差 |
| [LFC 效应收缩与阈值检验](转录组与多组学/LFC效应收缩与阈值检验.md) | apeglm 重尾收缩压平小计数毛刺而不挫伤高支撑大效应；证明超 2 倍差异须设 lfcThreshold 改变零假设 |
| [富集分析 ORA 背景与 GSEA](转录组与多组学/富集分析ORA背景与GSEA.md) | ORA 必传实际可检测基因作背景 universe；GSEA 沿带符号排序行走并以 NES 与 leadingEdge 评估 |
| [单细胞质控、双胞体与环境 RNA](转录组与多组学/单细胞质控双胞体与环境RNA.md) | scRNA 与 snRNA 内含子/线粒体比例迥异；须用每样本动态 MAD、去 Soup 背景并按独立通道检双胞体 |
| [单细胞高变基因、PCA 与邻居图](转录组与多组学/单细胞高变基因PCA与邻居图.md) | 严禁混用原始 UMI、log1p、Z-score 与潜空间五层级；kNN/SNN 边权与邻近数 k 改写群落桥接拓扑 |
| [Leiden 聚类分辨率与 UMAP 边界](转录组与多组学/Leiden聚类分辨率与UMAP边界.md) | Leiden 调高分辨率总能切出多簇（含连续轨迹幻觉）；2D UMAP 间距与大小非高维保真度，勿过度整合 |
| [单细胞伪重复与 Pseudobulk 汇总](转录组与多组学/单细胞伪重复与Pseudobulk汇总.md) | 同供体细胞相关非独立重复（伪重复）；按供体×类型累加原始 UMI 进 DESeq2 才保供体级自由度 |
| [单细胞差异丰度与 Milo 邻域](转录组与多组学/单细胞差异丰度与Milo邻域.md) | 相对细胞占比受总和=1约束（邻群萎缩推高其余比例）；Milo 跨无边界局部图邻域做 SpatialFDR 丰度检验 |
| [拟时序轨迹与 RNA 速度边界](转录组与多组学/拟时序轨迹与RNA速度边界.md) | 拟时序排序依赖人为指定根；RNA Velocity 在转录爆发、低内含子覆盖与 UMAP 核平滑中易出假反向箭头 |
| [表观差异峰与甲基化 Beta 二项](转录组与多组学/表观差异峰与甲基化Beta二项.md) | ATAC/ChIP 先构全队列共同峰计数进负二项；甲基化带覆盖度 n 建 Beta-binomial 模型（2/4 vs 50/100 精度差 5 倍） |
| [蛋白组 FDR 缺失值与代谢特征](转录组与多组学/蛋白组FDR缺失值与代谢特征.md) | 蛋白层 FDR 独立于 PSM 且含 MNAR 缺失陷阱；代谢 1 分子拆出多加合特征，p>>n 下 PLS-DA 必防过拟合 |
| [微生物组组成封闭与 CLR 距离](转录组与多组学/微生物组组成封闭与CLR距离.md) | 测序份额封闭下增一菌令旁菌占比假跌；CLR 向量配欧氏构成 Aitchison，差异推荐 ANCOM-BC2 |
| [跨组学配对粒度与动力学滞后](转录组与多组学/跨组学配对粒度与动力学滞后.md) | 转录-翻译稳态与降解速率、可靠度衰减使跨层相关天然偏弱；严守同细胞/同组织块/跨器官配对粒度边界 |
| [潜变量模型 MOFA2 与 CCA 原理](转录组与多组学/潜变量模型MOFA2与CCA原理.md) | MOFA2 借共享与块特异低秩因子提取协同变化并需均衡视图规模；符号全局可翻转且共同因子可造负相关 |
| [监督多组学 DIABLO 与过拟合泄漏](转录组与多组学/监督多组学DIABLO与过拟合泄漏.md) | 在高维小样本有监督整合中，所有特征筛选、填补、缩放与调参必须死锁在分组嵌套交叉验证的训练折内部 |

---

## 八、基因组预测与数量遗传

| 词条 | 一句话摘要 |
|---|---|
| [育种值、平均效应与方差分解](基因组预测与数量遗传/育种值与方差分解.md) | Fisher 线性回归斜率 $\alpha$ 定加性育种值 $A$，显性偏差 $D$ 仅伴随特定杂合配对而不能跨代直传 |
| [广义/狭义遗传力、重复力与永久环境](基因组预测与数量遗传/遗传力与重复力及永久环境.md) | $h^2 = V_A/V_P$ 决定选择响应；多测次必须拆出永久环境 $V_{PE}$，由多次均值只压缩临时环境误差 |
| [REML 限制最大似然估计](基因组预测与数量遗传/REML限制最大似然估计.md) | 在固定效应残差对比正交空间上极大化似然（例：`ML 1.25` vs `REML 1.67`），避免自由度下偏方差 |
| [系谱关系矩阵 A 与近交系数](基因组预测与数量遗传/系谱关系矩阵A与近交系数.md) | 长辈先行的递推法算出 $A_{ii}=1+F_i$，借助孟德尔抽样方差比例 $d_i$ 逐行直接拼出稀疏 $\mathbf{A}^{-1}$ |
| [混合模型方程 MME 与 BLUP 收缩](基因组预测与数量遗传/混合模型方程MME与BLUP收缩.md) | Henderson 方程同步解算固定 `BLUE` 与亲缘收缩 `BLUP`，无记录子代严格继承双亲均值 `PA` |
| [育种值可靠度 REL 与 PEV](基因组预测与数量遗传/育种值可靠度REL与PEV.md) | 近交群体分母必含 $(1+F_i)\sigma_a^2$；`REL` 是模型内理论误差降幅，非简单交叉验证表型相关 |
| [VanRaden 基因组关系矩阵 GRM](基因组预测与数量遗传/VanRaden基因组关系矩阵GRM.md) | Method 1 按总体杂合度 $s=\sum 2p(1-p)$ 统一缩放；Method 2 逐位点标准化易放大稀有分型噪点 |
| [GBLUP 与 RR-BLUP 代数等价](基因组预测与数量遗传/GBLUP与RR-BLUP代数等价.md) | 满足 $\sigma_a^2=\sigma_u^2/s$ 且中心化基准完全一致时，二者在机器精度容差下数值等价 |
| [基因组关系矩阵正定性与基准调校](基因组预测与数量遗传/基因组关系矩阵正定性与基准调校.md) | 列居中强制导致 $\mathbf{G}$ 存在零特征值奇异；严禁候选集独立居中，常用混合 $\mathbf{A}_{22}$ 或加小对角调校 |
| [单步法 ssGBLUP 与 H 逆矩阵](基因组预测与数量遗传/单步法ssGBLUP与H逆矩阵.md) | 在 $\mathbf{A}^{-1}$ 右下角块直接叠入 $\mathbf{G}^{-1}-\mathbf{A}_{22}^{-1}$（切忌错用 $(\mathbf{A}^{-1})_{22}$），消除预筛选偏倚 |
| [G 与 A22 尺度冲突与混合调校](基因组预测与数量遗传/GA22尺度冲突与混合调校.md) | 历史系谱与当代芯片参考群基准错位需 `a+bG` 对齐、5% 混合 $\mathbf{A}_{22}$ 并通过 $\tau/\omega$ 抑制膨胀 |
| [未知亲本组 UPG 与 APY 大群体求解](基因组预测与数量遗传/未知亲本组UPG与APY大群体求解.md) | `UPG / Metafounders` 解决跨源缺失祖先偏倚；`APY` 仅求逆核心群而把海量年轻个体变为线性 $O(n_2)$ |
| [贝叶斯字母表先验与 BGLR](基因组预测与数量遗传/贝叶斯字母表先验与BGLR.md) | `BRR/BayesA/B/Cπ/R` 通过点质量与重尾先验保留主效 QTL；留意 `BGLR` `probIn` 代表非零比例 $1-\pi$ |
| [贝叶斯 MCMC 稀疏性与收敛边界](基因组预测与数量遗传/贝叶斯MCMC稀疏性边界.md) | 强 LD 共线 SNP 间变量纳入互抢导致零概率假象，需靠 `ESS` 与多链一致性诊断并区别预测 vs 定位 |
| [核方法 RKHS 与非加性预测](基因组预测与数量遗传/核方法RKHS与非加性预测.md) | 高斯核按带宽平滑吸收显性与上位非线性模式；育种留种必须拆分出仅加性核 $\hat{\mathbf{u}}_A$ |
| [多性状育种与选择指数](基因组预测与数量遗传/多性状育种与选择指数.md) | 联合协方差借易测高遗传力性状挽救难测性状，藉综合选择指数 $\mathbf{b}=\mathbf{P}^{-1}\mathbf{G}\mathbf{a}$ 控制拮抗响应 |
| [G×E 反应规范与杂种优势](基因组预测与数量遗传/GxE反应规范与杂种优势.md) | 斜率差异触发跨环境排名交叉反转（Crossover）；借 $r_{pc}$ 与中亲/超亲杂种优势桥接纯系与商品代 |
| [GS 防泄漏验证与 OCS 配种优化](基因组预测与数量遗传/GS防泄漏验证与OCS配种优化.md) | 用整家系留出与前瞻 `LR` 斜率诊断 $b_{w,p}$ 杜绝虚拟高相关，并以 `OCS` 优化 $\Delta G$ vs $\Delta F$ 前沿 |

---

## 九、统计与实验设计

| 词条 | 一句话摘要 |
|---|---|
| [生物学重复与统计功效及批次混杂](统计与实验设计/生物学重复与统计功效及批次混杂.md) | 只有独立实验单元贡献自由度；配对将供体例 `t=0.30` 救至 `8.66`；完全混杂任何算法皆不可拆 |
| [多重检验校正 FWER 与 BH-FDR](统计与实验设计/多重检验校正FWER与BH_FDR.md) | Bonferroni 严防任一错报而 BH 控假发现比例（5 检验例过 1 vs 3）；独立过滤禁止偷看分组标签 |
| [重采样 Permutation 与 Bootstrap 边界](统计与实验设计/重采样Permutation与Bootstrap边界.md) | Permutation 用 `(1+k)/(B+1)` 造零分布防 `P=0`；Bootstrap 有放回重抽须保供体/区组完整不拆散 |
| [分类评估 ROC 与 PR 及过拟合防线](统计与实验设计/分类评估ROC与PR及过拟合防线.md) | `1:99` 不平衡下 `Spec=95.9%` 仍可致精确率跌至 `18%`，必看 PR-AUC；预处理与选特征全锁进嵌套 CV |
| [成分数据 CLR 变换与 Aitchison 伪相关](统计与实验设计/成分数据CLR变换与Aitchison伪相关.md) | 总和受限于常数的相对丰度位于单纯形上；`CLR` 对数比算例保持比例 $\ln(2)=0.6931$ 严格尺度不变，须防零伪计数敏感性 |
| [生存分析 KM_Cox 比例风险与不朽时间偏倚](统计与实验设计/生存分析KM_Cox比例风险与不朽时间偏倚.md) | 正确处置右删失；用 `cox.zph` 核查比例风险交叉失效；通过 Landmark 或时变协变量消除暴露前“不朽时间”幻觉 |
| [混合效应模型 LMM 与组内相关 ICC 设计效应](统计与实验设计/混合效应模型LMM与组内相关ICC设计效应.md) | Kish 设计效应 `DEFF=1+(m-1)ICC`（`6` 患者×`100` 细胞 `ICC=0.20` $\implies N_{\text{eff}} \approx 28.8$）；`lme4` 嵌套随机截距防伪重复 |
| [降维几何 PCA_UMAP 与距离失真陷阱](统计与实验设计/降维几何PCA_UMAP与距离失真陷阱.md) | 未缩放 `PCA` 易被大方差维度吞噬 `99.99%`；禁止解读 `t-SNE/UMAP` 簇间距或在其二维坐标上再做聚类 |
| [纵向随机回归 RRM 与反应规范斜率](统计与实验设计/纵向随机回归RRM与反应规范斜率.md) | 将纵向时间/环境正则化进 $[-1,1]$ 配 `2–3` 阶 Legendre 多项式随机回归并加永久环境 `pe` 防高估 $h^2$ |
| [转录组极端偏斜与 SpikeIn 背景校正](统计与实验设计/转录组极端偏斜与SpikeIn背景校正.md) | 高分泌巨头吞噬 `>40–60%` 深度引发 `0.444×` 全局假下调，须靠 `ERCC` Spike-in 或剔除极值重算 `sizeFactors` |

---

## 十、生信工程与数据库

| 词条 | 一句话摘要 |
|---|---|
| [参考版本与代表性转录本选择](生信工程与数据库/参考版本与代表性转录本选择.md) | 统一 `chr1/1/NC_` 命名与 `primary assembly`；代表本优先 `MANE Select` / `Ensembl Canonical` 而非最长 UTR |
| [FLAG 位运算与 CIGAR 和索引压缩](生信工程与数据库/FLAG位运算与CIGAR和索引压缩.md) | 拆解 `99/147/256/2048` 开关与 `S/H` 软硬裁剪；`tabix` 必用 `bgzip` 压缩，超 512 Mb 染色体须建 `.csi` |
| [公共数据库 SRA/GEO 与功能证据等级](生信工程与数据库/公共数据库SRA_GEO与功能证据等级.md) | 按 `BioSample/SRX` 合并多条 `SRR` 防伪重复；区分 `Swiss-Prot` 人工审校与 `GO` `IEA` 纯自动预测 |
| [样本表审计与 R/Python 差异陷阱](生信工程与数据库/样本表审计与R_Python差异陷阱.md) | ID 强锁定防前导零与 Excel 日期坑；对齐矩阵列序，分清 `np.std(ddof=0)` 与 R `sd(ddof=1)` 及因子基线 |
| [环境隔离与 Snakemake 断点续跑](生信工程与数据库/环境隔离与Snakemake断点续跑.md) | `data_raw` 只读与分包 `envs/*.yaml`；Shell 加 `set -euo pipefail`，`Snakemake --rerun-incomplete` 清理半截产物 |
| [生信可视化诚实编码与配色红线](生信工程与数据库/生信可视化诚实编码与配色红线.md) | 散点+箱线取代遮蔽分布的 `Dynamite` 柱图；弃用彩虹 `jet`，采 `Viridis/Okabe-Ito` 并导出矢量 `SVG/PDF` |
| [稀疏矩阵 CSR_CSC 切片与 HDF5 分块瓶颈](生信工程与数据库/稀疏矩阵CSR_CSC切片与HDF5分块瓶颈.md) | 百万细胞 `CSR` 行切片 vs `CSC` 列切片百倍不对称；平衡 `(1024,1024)` 二维分块防 `(1,20000)` 读单基因解压全盘 |
| [列式存储 Parquet 与 DuckDB_Polars 零拷贝查询](生信工程与数据库/列式存储Parquet与DuckDB_Polars零拷贝查询.md) | 千万行 GWAS/元数据表告别 CSV；`Parquet` 列投影与页级极值谓词下推，配合 `Polars / DuckDB` 零爆内存查询 |
| [容器化 Docker_Apptainer 与 HPC 存储边界](生信工程与数据库/容器化Docker_Apptainer与HPC存储边界.md) | 集群无 root 运行 `.sif` 避开 `Docker` 安全与 `GLIBC` 冲突；加 `--containall` 隔绝 `$HOME` 渗漏并用 `$TMPDIR` 保 Lustre |
| [SLURM 资源调度线程超订与 Exit137 排查](生信工程与数据库/SLURM资源调度线程超订与Exit137排查.md) | 分清 `-c` 多线程 vs `-n` 多任务，必锁 `OMP_NUM_THREADS=1`；按 `sacct MaxRSS` 调校 `Exit 137 (OOM)` 与 `Exit 140` 超时 |
| [Nextflow_DSL2 通道哈希缓存与 PublishDir](生信工程与数据库/Nextflow_DSL2通道哈希缓存与PublishDir.md) | `Channel + Process` 借 `work/` 哈希实现 `-resume` 秒级恢复；交付产出务必设 `mode:'copy'` 防清缓存变死链 |
| [生信代码 Git 边界与黄金集回归测试](生信工程与数据库/生信代码Git边界与黄金集回归测试.md) | `.gitignore` 严禁将测序大数据与 `.sif` 塞入仓库；`pytest` 秒级黄金小算例守卫坐标换算与统计不变性 |
| [GPU 混合精度 BF16 显存与零拷贝喂数](生信工程与数据库/GPU混合精度BF16显存与零拷贝喂数.md) | 全参训练静态约达推理 `8–9×`；弃 `FP16` 选 `BF16`、开 `FlashAttention`、用 `WebDataset/Zarr` 消除 `GPU-Util` 饥饿 |
| [生物机器学习防泄漏同源切分与染色体留出](生信工程与数据库/生物机器学习防泄漏同源切分与染色体留出.md) | 蛋白必经 `MMseqs2 ≤30%` 聚类、DNA 必按整染色体留出、家系/患者整块 `GroupKFold` 与世代时间前瞻检验 |

---

## 十一、序列比对、组装与分子演化

| 词条 | 一句话摘要 |
|---|---|
| [动态规划比对 NW 与 SW 及仿射空位](序列与演化/动态规划比对NW与SW及仿射空位.md) | `NW` 允许负分全长拉齐，`SW` 置零截断专抓局部高相似域；仿射空位重开轻延贴合真实插缺事件 |
| [BLAST 的 E 值与 BLOSUM 和 HMMER 检索](序列与演化/BLAST的E值与BLOSUM和HMMER检索.md) | 计分体系和同一比对固定时 `Bit-score` 跨库更稳定，而 `E-value` 随有效搜索空间缩放；`BLOSUM` 数字越小越搜远亲 |
| [直系同源 Ortholog 与旁系同源 Paralog](序列与演化/直系同源Ortholog与旁系同源Paralog.md) | 差异丢失让 `RBH` 抓错古旁系同源（Hidden Paralogy）；进化分析必先蛋白对齐再 `PAL2NAL` 回映 |
| [BWT 压缩索引与 FM-index 反向检索](序列与演化/BWT压缩索引与FM_index反向检索.md) | 排序首末列保持 `LF` 秩守恒，仅用查询长度步数反向定位几十亿碱基参考子串 |
| [de Bruijn 图与 OLC 及三代单倍型分相](序列与演化/deBruijn图与OLC及三代单倍型分相.md) | `DBG` 切 $k$-mer 难跨大转座子；`HiFi + Hi-C` `OLC` 原生拆相，严防没去重单倍型假放大组装和基因数 |
| [组装评估 N50 与 BUSCO 和 Merqury QV](序列与演化/组装评估N50与BUSCO和Merqury_QV.md) | `[40,30,20,10]` 的 `N50=30` 会被假嵌合硬推至 `70`；必须联合 `BUSCO`、`Merqury QV` 与 `Hi-C` 热图 |
| [重复序列屏蔽软屏蔽与硬屏蔽](序列与演化/重复序列屏蔽软屏蔽与硬屏蔽.md) | 裸跑会拿转座酶当真基因，硬屏蔽 `NNNN` 截断真基因；唯有 `-xsmall` 软屏蔽允许种子过滤且保延伸 |
| [基因结构注释 BRAKER3 三路证据融合](序列与演化/基因结构注释BRAKER3三路证据融合.md) | 转录组 + 同源蛋白 + 本地自训 HMM 协同预测；紧凑基因组需链特异性建库防邻基因粘连假融合 |
| [基因注释质控 BUSCO 蛋白模式与 AED](序列与演化/基因注释质控BUSCO蛋白模式与AED.md) | 必按基因取最长蛋白再测 `BUSCO -m proteins`（防剪切本虚高复制），联合 `AED <= 0.5` 与单外显子比排查 |
| [基因组共线性 MCScanX 与 AnchorWave](序列与演化/基因组共线性MCScanX与AnchorWave.md) | `AnchorWave` 破高重复 `TE` 多倍体核酸比对盲区；Dotplot 反斜示倒位，`1:2` 平行斜线提示物种特有 **`WGD` 候选** |
| [全基因组复制 WGD 与 Ks 饱和失真](序列与演化/全基因组复制WGD与Ks饱和失真.md) | 仅用共线锚点算 $T=K_s/(2r)$ 估 `WGD` 年代；经验警戒区 `Ks > 1.5–2.0` 常见多重命中饱和失真 |
| [基因复制命运 Ohnolog 与串联重复](序列与演化/基因复制命运Ohnolog与串联重复.md) | `WGD` 副本靠剂量平衡强保转录与复合体核心；串联重复则聚焦 `NLR/P450` 快速抗逆扩增 |
| [系统发育 UPGMA 与 NJ 及长枝吸引 LBA](序列与演化/系统发育UPGMA与NJ及长枝吸引LBA.md) | 速率不均时 `UPGMA` 聚错 `(B,C)` 而 `NJ` $Q$ 矩阵还原真分支；简约法极易把独立快枝拉成假单系 |
| [最大似然树 IQTREE 模型与 UFBoot 支持率](序列与演化/最大似然树IQTREE模型与UFBoot支持率.md) | `UFBoot` 强支持门限是 `>= 95%` 而非传统 `70%`；定年须比对 `usedata=0` 有效先验 vs 后验 |
| [不完全谱系分选 ILS 与 ASTRAL 物种树](序列与演化/不完全谱系分选ILS与ASTRAL物种树.md) | 短内枝异常区让串联树也能给错拓扑 `100%` 满分；应由 `ASTRAL` 溯祖并透明披露 `gCF/sCF` |
| [选择压力 dN/dS 与 Nei–Gojobori 路径](序列与演化/选择压力dNdS与Nei_Gojobori路径.md) | `TTT` $S=1/3, N=8/3$，`CTG` $S=4/3, N=5/3$；群内多态 SNP 严禁直套种间 `dN/dS > 1` |
| [PAML codeml 枝位点检验与 MSA 假阳性](序列与演化/PAML_codeml枝位点检验与MSA假阳性.md) | Branch-site Model A 需加 `#1` 前景并经全组 `BH-FDR`；区分正选择 vs 松弛选择（`HyPhy RELAX`）与对齐 gap |
| [基因家族扩张收缩 CAFE5 生灭模型](序列与演化/基因家族扩张收缩CAFE5生灭模型.md) | 基于定年超度量树推断家族扩张收缩；估 $\lambda$ 前必须筛除极端大拷贝家族并开启 `-e` 误差校正 |

---

## 十二、转录调控、剪接与因果推断

| 词条 | 一句话摘要 |
|---|---|
| [共表达网络 WGCNA 与软阈值无尺度](调控与因果/共表达网络WGCNA与软阈值无尺度.md) | `VST` 输入且 $N \ge 15$；$\beta=6$ 下 `signed` 将 $r=-0.9$ 压至 $1.56\times 10^{-8}$，严禁仅拿 DEG 或裸 TPM 构网 |
| [拓扑重叠矩阵 TOM 与模块特征基因 ME](调控与因果/拓扑重叠矩阵TOM与模块特征基因ME.md) | `TOM` 融合直连与共同邻居贡献（4 节点例 `0.7409`）；`ME` 为模块 PC1 须对齐方向并排除 `MEgrey` |
| [HUB 基因 kME 筛选与共表达假因果陷阱](调控与因果/HUB基因kME筛选与共表达假因果陷阱.md) | 兼顾高 `\lvert kME \rvert` 与高 `\lvert GS \rvert`，外部验证看 `Zsummary > 10`；无向共表达线绝非直接调控 |
| [可变剪接 PSI 计算与有效长度归一化](调控与因果/可变剪接PSI计算与有效长度归一化.md) | 按有效长度归一化算 $(I/l_I)/(I/l_I+S/l_S)$（$l_I=200,l_S=100$ 得 `0.50` 而非朴素 `0.667`） |
| [剪接定量工具 rMATS 与 MAJIQ 及 DEXSeq](调控与因果/剪接定量工具rMATS与MAJIQ及DEXSeq.md) | `rMATS` 精于经典二元事件、`MAJIQ/LeafCutter` 抓隐匿多路 `LSV`、`DEXSeq` 检外显子相对基因交互 |
| [等位特异表达 ASE 与 WASP 比对偏倚](调控与因果/等位特异表达ASE与WASP比对偏倚.md) | `STAR --waspOutputMode` 检外显子匹配块（留 `vW:i:1`）；用 Beta-二项拟合过离散零分布 |
| [位置权重矩阵 PWM 与信息含量 Bits](调控与因果/位置权重矩阵PWM与信息含量Bits.md) | $IC=2+\sum p\log_2 p$ 给出 `2.0/1.0/0.0 bits`；对数优势分随参考/CpG 区域背景分布显著改变 |
| [顺式模体富集 HOMER 与 GC 背景匹配](调控与因果/顺式模体富集HOMER与GC背景匹配.md) | 高 `GC` 启动子峰碰全基因组背景易生假富集；必用真实 summit 等宽窗口配 `-bg` 或 `SEA --order 1` |
| [ATAC 足迹分析 TOBIAS 与 Tn5 偏倚校正](调控与因果/ATAC足迹分析TOBIAS与Tn5偏倚校正.md) | `Tn5` 自带强烈切割序列偏好，高深度 Bulk 用 `TOBIAS` 纠正；稀疏单细胞 `scATAC` 改用 `chromVAR` |
| [miRNA 定量建库偏倚与 MirGeneDB 规范](调控与因果/miRNA定量建库偏倚与MirGeneDB规范.md) | `4N` 随机末端平抑连接偏差，切接头后长度过滤前先查 `21–24 nt` 峰；整数计数进 `DESeq2` 并用 `MirGeneDB` |
| [miRNA 种子区匹配与降解组 PARE 验证](调控与因果/miRNA种子区匹配与降解组PARE验证.md) | 种子效能按 `8mer > 7mer-m8 > 7mer-A1 > 6mer` 排序；高信靶标须依赖 `AGO-CLIP / PARE` 降解组实测 |
| [ceRNA 海绵网络计量比门槛与假阳性](调控与因果/ceRNA海绵网络计量比门槛与假阳性.md) | 假设算例中低丰度 `lncRNA` 增幅仅占总靶池 `0.3%`；Denzler 实测揭示显著去抑制须同量级竞争位点 |
| [基因调控网络 GRNBoost2 与 GENIE3](调控与因果/基因调控网络GRNBoost2与GENIE3.md) | 决策树提取非线性 TF→靶权重仍多间接连边，须经 `cisTarget` 剪枝并以 `AUPRC/EPR` 评测稀疏网络 |
| [SCENIC 调控子 Regulon 与 AUCell 活性](调控与因果/SCENIC调控子Regulon与AUCell活性.md) | `cisTarget` 富集构建候选 `Regulon`；对比 `AUCell` 教学求和 `11/15` 与 `pySCENIC 0.12` 口径 `8/15` |
| [单细胞多组学 SCENIC+ 与 enhancer 调控](调控与因果/单细胞多组学SCENIC+与enhancer调控.md) | 联合 `scATAC+scRNA` 推断增强子三元候选 `eRegulon`，可结合自有或 `CellOracle` 模拟推演 |
| [孟德尔随机化 MR 三大工具变量假设](调控与因果/孟德尔随机化MR三大工具变量假设.md) | 严守相关性 (经验 $F>10$)、独立性（防分层/家系混杂）与排他性（零水平多效），明确区分 `SMR/coloc` |
| [Wald 比值 IVW 与 Egger 多效性检验](调控与因果/Wald比值IVW与Egger多效性检验.md) | 过原点 `IVW` 易被离群与偏移拖拽；合用 `Weighted Median`（`>50%` 有效）与 `MR-Egger` 截距剥离偏移 |
| [双样本 MR 数据统一 Steiger 与 MVMR](调控与因果/双样本MR数据统一Steiger与MVMR.md) | `Harmonisation` 必删 `EAF∈(0.42,0.58)` 模糊回文；二元 `Steiger` 传 `ncase/ncontrol/prevalence` |

---

## 十三、蛋白质结构预测与功能设计

| 词条 | 一句话摘要 |
|---|---|
| [拉氏构象图 Ramachandran 与结构暮光区](结构与设计/拉氏构象图Ramachandran与结构暮光区.md) | 骨架 $\phi/\psi$ 受范德华碰撞限制；序列一致 `<20–35%` 暮光区序列比对失灵而空间骨架常仍高度保守 |
| [结构相似性度量 RMSD 与 TM-score](结构与设计/结构相似性度量RMSD与TM_score.md) | `RMSD` 被 `10 Å` 尾巴炸至 `4.4944 Å`；固定叠合 `TM-score (d0=2 Å)` 为 `0.7606`，标准长度归一化 `>0.50` 常示同一折叠 |
| [同源建模 MODELLER 与 MolProbity 质检](结构与设计/同源建模MODELLER与MolProbity质检.md) | 近缘含共晶配体 `Holo` 构象优先参考模板建模；所有 3D 结构必过 `MolProbity` (`favored > 98%`, `<0.2%` outliers) |
| [AlphaFold2 演化矩阵 Evoformer 与 AF3 扩散](结构与设计/AlphaFold2演化矩阵Evoformer与AF3扩散.md) | `AF2` 靠 `Evoformer+IPA` 融合共演化；`AF3` 借 `Pairformer+Diffusion` 共折叠蛋白、配体与核酸 |
| [置信度 pLDDT 区间与 PAE 相对误差矩阵](结构与设计/置信度pLDDT区间与PAE相对误差矩阵.md) | `<50 pLDDT` 橙色飘带常提示无序 IDR 或缺上下文；`PAE` 跨对角块 `>25 Å` 时严禁测量结构域间绝对距离 |
| [复合体界面评估 ipTM 与构象异质性](结构与设计/复合体界面评估ipTM与构象异质性.md) | `AF2-Multimer 0.8*ipTM+0.2*pTM` 拆穿 `pTM=0.85, ipTM=0.25 => 0.370` 低界面置信；可用 `MSA` 子采样提备择构象 |
| [蛋白语言模型 ESM2 与零样本 LLR 预测](结构与设计/蛋白语言模型ESM2与零样本LLR预测.md) | 掩码模型无需 `MSA` 学上下文概率；`LLR = ln(P_mut/P_wt)`（`-2.7726` 显著不偏好 vs `+0.6931` 语境相容） |
| [单序列折叠 ESMFold 与孤儿基因建模](结构与设计/单序列折叠ESMFold与孤儿基因建模.md) | 无 `MSA` 单序列跳过检索前向出结构，在浅同源孤儿蛋白/病毒及单链骨架 `scRMSD` 初筛具显著吞吐与精度表现 |
| [结构快速检索 Foldseek 与 3Di 结构字母表](结构与设计/结构快速检索Foldseek与3Di结构字母表.md) | `3Di` 20 字母按虚拟中心最近邻对三级几何有损离散化，套用 `MMseqs2` 检索在基准较传统提速 `4–5` 数量级 |
| [分子对接 AutoDock Vina 与 DiffDock 扩散](结构与设计/分子对接AutoDock_Vina与DiffDock扩散.md) | `Vina/Smina` 局部搜索受困刚性受体；`DiffDock Confidence` 仅表位姿置信度而非亲和力，易受 `Apo` 阻塞 |
| [结合自由能转换 Kd 与打分函数失灵陷阱](结构与设计/结合自由能转换Kd与打分函数失灵陷阱.md) | `298.15 K` 标态下 `1 μM (-8.1855)` 与 `1 nM (-12.2782 kcal/mol)` 仅差 `4.0927`，双候选 `±2–3 kcal` 误差易反转排位 |
| [虚拟筛选富集因子 EF 与 PoseBusters 质检](结构与设计/虚拟筛选富集因子EF与PoseBusters质检.md) | 以 `EF1% (40.0x)` 评富集，对 `PAINS` 打标加正交对照并由 `PoseBusters` 区分 `-l/-p` 审计键长、平面与穿模 |
| [分子动力学力场 AMBER 与 NVT_NPT 系综](结构与设计/分子动力学力场AMBER与NVT_NPT系综.md) | `O-H` 振动 `~10 fs` 开 `LINCS/SHAKE` 约束常设 `2 fs` 步长（`100 ns = 5e7` 步），`NVT/NPT` 均先保位置约束 |
| [MD 轨迹质控 PBC 去周期与 RMSD_RMSF](结构与设计/MD轨迹质控PBC去周期与RMSD_RMSF.md) | 先核查键连与参考受体居中防跨盒壁 `45 Å` 假跳峰与多链错位；骨架叠合后算配体自身 `RMSD` 并跑独立重复 |
| [结合能计算 MMGBSA 与自由能微扰 FEP](结构与设计/结合能计算MMGBSA与自由能微扰FEP.md) | 单轨迹 `MM/GBSA` 绝对值负偏禁转 $K_d$；高精度定量改造用闭合循环 `FEP/TI`（审采样收敛与净电荷校正） |
| [逆向折叠 ProteinMPNN 与 RFdiffusion 从头设计](结构与设计/逆向折叠ProteinMPNN与RFdiffusion从头设计.md) | `RFdiffusion` (`RoseTTAFold` 微调) 生骨架 $\to$ `ProteinMPNN` 锁核心填高溶序列 $\to$ 正交验 `scRMSD < 2 Å` 与 `ipTM > 0.8` |
| [突变稳定性 ddG 符号规范与活性稳定性权衡](结构与设计/突变稳定性ddG符号规范与活性稳定性权衡.md) | `ΔΔG_fold = ΔG_mut - ΔG_wt`（`-2.5` 稳定 vs `+3.5` 失稳，谨防与 `ΔΔG_unfold` 反号）；保护催化中心示例 `5–8 Å` |
| [自洽筛选 scRMSD 与 DMS 高通量实验验证](结构与设计/自洽筛选scRMSD与DMS高通量实验验证.md) | 融合 `FoldX` 热力学与 `ESM LLR` 比对 `DMS`（统一方向算 Spearman $\rho$），并过可溶、`SEC` 均一、`nanoDSF`、`SPR`、`kcat/Km` |

---

## 十四、宏基因组与微生物组全流程

| 词条 | 一句话摘要 |
|---|---|
| [扩增子 ASV 降噪 DADA2 与 OTU 对比](宏基因组/扩增子ASV降噪DADA2与OTU对比.md) | `97% OTU` 混合近缘真变体且跨批次不可复现；`DADA2` 依质量错配与泊松模型推断精确单碱基 `ASV`，支持可比边界下跨研究合并 |
| [双端重叠合并与 ITS 变长引物切除](宏基因组/双端重叠合并与ITS变长引物切除.md) | `PE250` 切 V3–V4 引物后设 `truncLen=(230,220)` 在 `420 bp` 保 `30 bp` 重叠；真菌 `ITS` 禁设固定截断长度 |
| [核糖体 16S 拷贝数偏差与试剂盒污染 Decontam](宏基因组/核糖体16S拷贝数偏差与试剂盒污染Decontam.md) | `1–15` 拷贝差令 `1:1` 细胞中 `2 vs 10` 拷贝偏斜为 `16.7% vs 83.3%`；低生物量配阴性对照用 `decontam` 清除试剂盒菌 |
| [宏基因组去宿主 Bowtie2 与有效微生物深度](宏基因组/宏基因组去宿主Bowtie2与有效微生物深度.md) | 活检/拭子高宿主占比（`≥95%`）令 `10 Gb` 非宿主理论仅余 `≤0.50 Gb`；`Bowtie2` 双端严格过滤须用屏蔽宿主参考库 |
| [物种分类 Kraken2 的 LCA 与 Bracken 贝叶斯重分配](宏基因组/物种分类Kraken2的LCA与Bracken贝叶斯重分配.md) | `Kraken2` 从 `35-mer` 窗口抽 `31-mer` minimizer 查 `LCA` 并设 `--confidence C/Q`；`Bracken` 依同库条件分类分布重估至种 |
| [标记基因 MetaPhlAn4 与序列丰度 vs 细胞丰度](宏基因组/标记基因MetaPhlAn4与序列丰度vs细胞丰度.md) | `6 Mb` vs `2 Mb` 菌等细胞序列占比 `75% vs 25%`；`MetaPhlAn4`（`26,970` SGB / `4,992` uSGB）按有效单拷贝标记还原细胞比 |
| [宏基因组共组装 MEGAHIT 与 DeBruijn 图菌株冒泡](宏基因组/宏基因组共组装MEGAHIT与DeBruijn图菌株冒泡.md) | 多样本共组装汇聚弱覆盖却易在近缘株图分岔处引发冒泡切断（`Bubble`），须权衡单样本、长读长与深度策略 |
| [分箱原理 TNF 与跨样本共丰度 SemiBin2](宏基因组/分箱原理TNF与跨样本共丰度SemiBin2.md) | 联合 `4-mer`（`136` 去重维）指纹与多样本共丰度，以**自监督对比学习（`SemiBin2`）** 配合 `DAS Tool` 集成精修 |
| [基因组完整度 CheckM2_MIMAG 标准与 dRep 去冗余](宏基因组/基因组完整度CheckM2_MIMAG标准与dRep去冗余.md) | `MIMAG` 高质量需 `>90%` 完整、`<5%` 污染及全套 `rRNA`/`≥18` 氨基酸 `tRNA`；`dRep` 传 `--genomeInfo` 按 `Mash→FastANI 95%` 择优 |
| [功能通路定量 HUMAnN3 分层贡献与 MinPath](宏基因组/功能通路定量HUMAnN3分层贡献与MinPath.md) | 锁定兼容 `MPA` 库经核酸+翻译层（分清 `unclassified` 与 `UNMAPPED`）与 `MinPath` 重建简约通路并按 `CPM` 标准化 |
| [非冗余基因目录 TPM 定量与 RNA_DNA 活性比](宏基因组/非冗余基因目录TPM定量与RNA_DNA活性比.md) | `Prodigal + 95%/90%` 聚类建非冗余基因集再抽取蛋白注释；配对测定 `RNA/DNA` 指标比值揭示静态 DNA 掩盖的 `20×` 差异 |
| [耐药基因 CARD_RGI 质控与可移动元件共定位](宏基因组/耐药基因CARD_RGI质控与可移动元件共定位.md) | 省略 `--include_loose` 保留 `Perfect/Strict`（变异模型查 SNP）；`ARG ±10 kb` 邻近质粒（`geNomad`）/整合子支持潜在移动性 |
| [菌株追踪 StrainPhlAn4 与 inStrain 的 popANI 区别](宏基因组/菌株追踪StrainPhlAn4与inStrain的popANI区别.md) | `inStrain popANI`（`>99.999%` 示例判据）容忍主次等位频率翻转追踪同株共享，并算单样本内基因 `pNpS_variants` |
| [菌群共现网络 SparCC_SpiecEasi 与组成伪相关](宏基因组/菌群共现网络SparCC_SpiecEasi与组成伪相关.md) | 相对比例总和为 `1` 可诱发 Pearson 虚假正负边；`SpiecEasi`（`CLR + glasso/mb`）与 `SparCC` 仅提统计学伴生边 |
| [纵向队列混合效应 MaAsLin2 防伪重复设计](宏基因组/纵向队列混合效应MaAsLin2防伪重复设计.md) | 重复采样同批供体必防伪重复；用 `MaAsLin2`（`random_effects`）或 `LinDA` 混合公式 `(1|Subject_ID)` 控制个体基线自相关 |
| [绝对定量 QMP 流式细胞与 SpikeIn 内参校准](宏基因组/绝对定量QMP流式细胞与SpikeIn内参校准.md) | 总菌负荷掉 `5×` 时 `40%→60%` 实为净载量暴跌 `70%`；须保证流式 `QMP` 或 `Spike-in` 组成口径匹配且注意回收假设 |
| [低生物量污染 RIDE 规范与 Mock 群落质控](宏基因组/低生物量污染RIDE规范与Mock群落质控.md) | 严格履行 `RIDE` 三类物理空白 + 跨批 `UDI` 防串扰；以 `ZymoBIOMICS D6300` 核查革兰氏阳性菌珠磨破壁偏差 |
| [批次矫正 MMUPHin 与 16S 功能推断 PICRUSt2 边界](宏基因组/批次矫正MMUPHin与16S功能推断PICRUSt2边界.md) | 多中心用 `MMUPHin` 纠批并做无泄漏 `LODO` 验证；`PICRUSt2` 经树放置/`HSP`/`GCN` 推算，无法替代鸟枪法捕获 `HGT` |

### 十五、空间组学与单细胞多模态整合

| 关键词卡 | 核心机制与实战避坑 |
|---|---|
| [空间捕获平台 Visium HD 与原位成像 Xenium_MERSCOPE](空间与多模态/空间捕获平台VisiumHD与原位成像Xenium_MERSCOPE.md) | 测序捕获看单位点半径与 `umi_diffusion`，`Visium HD` 从 `2 µm` 到 `8 µm / 16 µm` 分箱权衡；`Xenium / MERSCOPE` 面板受目标基因集预偏倚制约 |
| [空间解卷积 RCTD 泊松与 cell2location 层级模型](空间与多模态/空间解卷积RCTD泊松与cell2location层级模型.md) | `RCTD` 泊松加性混合与平台效应归一化、`cell2location` 负二项层级先验依赖参考图谱谱系完整度；警惕缺失细胞态被强行分摊 |
| [单细胞空间映射 Tangram 与测序分辨率混淆](空间与多模态/单细胞空间映射Tangram与测序分辨率混淆.md) | `Tangram` 对齐单细胞转录组到空间矩阵须校验参考/空间基因重叠；勿将多细胞 Spot 直接当作单细胞分辨率或忽视捕获面积与点距差距 |
| [细胞分割 Cellpose_Baysor_Proseg 与边界溢漏污染](空间与多模态/细胞分割Cellpose_Baysor_Proseg与边界溢漏污染.md) | 核膜染色膨胀易把相邻细胞转录本划入邻核造成虚假共表达；`Baysor / Proseg` 基于转录本密度边界重划并须保留细胞外转录本占比审计 |
| [空间自相关 Moran's I_Geary's C 与置换检验边界](空间与多模态/空间自相关MoranI_GearyC与置换检验边界.md) | `Moran's I` 测全局空间聚集、`Geary's C` 对局部阶跃敏感；置换检验 $p$ 值高度依赖空间权重矩阵 $W$ 的连通阶数与组织边界裁剪 |
| [空间点模式 Ripley's L 与邻域富集 Z 分数陷阱](空间与多模态/空间点模式RipleyL与邻域富集Z分数陷阱.md) | 必须以组织 Mask 与细胞密度非平稳零模型校准空洞伪聚集；`nhood_enrichment` 的 $Z$ 分数放大样本量，不能脱离真实共现计数单独解读 |
| [空间可变基因 SPARK-X 投影与 SpatialDE 长度尺度](空间与多模态/空间可变基因SPARKX投影与SpatialDE长度尺度.md) | `SPARK-X` 无参协方差投影适配十万级细胞高通量；`SpatialDE` 高斯过程特征长度 $l$ 反映克隆团 vs 条带尺度，但须剔除组织区域先验混淆 |
| [空间域识别 BayesSpace_STAGATE 与 BANKSY 平滑](空间与多模态/空间域识别BayesSpace_STAGATE与BANKSY平滑.md) | `BayesSpace` 隐马尔可夫网格增强与 `STAGATE` 图注意力、`BANKSY` 邻域特征拼接各有偏置；须避免过度平滑抹除边界过渡态细胞 |
| [切片对齐 PASTE 融合传输与 STitch3D 重建](空间与多模态/切片对齐PASTE融合传输与STitch3D重建.md) | `PASTE` 用 Fused Gromov-Wasserstein 同时对齐坐标与表达，`STitch3D` 支持跨切片立体重建；但非刚性形变切片须做先验解剖地标锚定 |
| [加权最近邻 Seurat WNN 模态权重与拼接陷阱](空间与多模态/加权最近邻Seurat_WNN模态权重与拼接陷阱.md) | 朴素特征拼接被基因维数与方差淹没；`WNN` 基于跨模态近邻预测亲和度比率自动赋予每细胞模态权重，直观揭示表型与转录脱偶联 |
| [联合潜变量 totalVI 蛋白背景与 MultiVI_GLUE](空间与多模态/联合潜变量totalVI蛋白背景与MultiVI_GLUE.md) | `totalVI` 双成分混合模型剥离环境游离抗体背景；`MultiVI` 支持成对与单模态混合，`GLUE` 以调控先验指导图突破无配对跨模态对齐 |
| [峰基因关联 Signac_ArchR 与启动子泄漏风险](空间与多模态/峰基因关联Signac_ArchR与启动子泄漏风险.md) | `10x fragments.tsv.gz` 须区分片段去重计数与 `Tn5` 切口；`Peak2Gene / LinkPeaks` 受单细胞稀疏度与启动子泄漏误连偏倚，需置换校准 |
| [空间通讯 COMMOT 最优传输与 CellChat v2 距离截断](空间与多模态/空间通讯COMMOT最优传输与CellChat_v2距离截断.md) | 脱离空间约束的 `CellPhoneDB` 会产生跨解剖隔室伪通讯；`COMMOT` 集体制约竞争性最优传输与 `CellChat v2` 物理截断须匹配配体扩散尺 |
| [多视野空间归因 MISTy 局域与远距效应](空间与多模态/多视野空间归因MISTy局域与远距效应.md) | `MISTy` 将胞内、旁近、远距三视野通过岭回归元模型分解方差增益；共线性信号归属可互换，方差解释增量不等价于配受体因果验证 |
| [细胞微生态 NicheCompass 基因程序与结构域界定](空间与多模态/细胞微生态NicheCompass基因程序与结构域界定.md) | `NicheCompass` 通过先验基因程序图神经网络联合编码跨患者一致的微生态程序，但必须通过留出样本重复性与多尺度对比检验泛化性 |
| [空间蛋白成像 CODEX 循环与 IMC 溢漏补偿](空间与多模态/空间蛋白成像CODEX循环与IMC溢漏补偿.md) | `CODEX` 多轮荧光须排查轮间漂移与自发荧光；`IMC` 必须用单金属对照矩阵 `compCytof(nnls)` 对线性原始信号做同位素溢漏补偿，而非边界溢漏 |
| [空间质谱成像 MALDI_SpaceM 与离子抑制伪影](空间与多模态/空间质谱成像MALDI_SpaceM与离子抑制伪影.md) | `MALDI` 与 `SpaceM` 面临微区基质喷涂不均、盐度离子抑制及同分异构体无法仅靠一级质谱鉴定的风险；须遵循 `MSI` 四级注释置信边界 |
| [空间多模态架构 SpatialData Zarr 与患者级队列检验](空间与多模态/空间多模态架构SpatialData_Zarr与患者级队列检验.md) | `SpatialData` 以 `OME-NGFF Zarr` 统一多尺度坐标变换；临床转化必须以患者为独立统计单位聚合检验，杜绝切片或万级 Spot 伪重复夸大显著性 |

### 十六、生物基础模型与 Transformer 应用

| 关键词卡 | 核心机制与实战避坑 |
|---|---|
| [Transformer 自注意力与 FlashAttention 亚二次复杂度](生物大模型/Transformer自注意力与FlashAttention亚二次复杂度.md) | 自注意力呈 $O(L^2)$ 膨胀（`1,024→16,384` `256×`）；借无损分块 `FlashAttention`、CNN 下采样与亚二次 `Hyena` 算子破局百万 bp 上下文 |
| [生物序列分词 1-mer_k-mer 与 BPE 移码突变敏感性](生物大模型/生物序列分词1mer_kmer与BPE移码突变敏感性.md) | `1-mer` 保留单碱基坐标却增长 $L$；固定 `6-mer` 遇 1 bp Indel 令下游全盘移位；`BPE` 随 SNP 拆分拉改序列对齐位置 |
| [位置编码 RoPE 外推与低秩微调 LoRA 原理](生物大模型/位置编码RoPE外推与低秩微调LoRA原理.md) | `RoPE` 通过旋转内积自然保留相对碱基距离 $(n-m)$；`LoRA` 分解 $\Delta W=BA$（`r=8` 令 `4096²` 单层降参 `256×` 至 `65,536`） |
| [基因组调控模型 Enformer 与 Borzoi 长窗预测](生物大模型/基因组调控模型Enformer与Borzoi长窗预测.md) | CNN+Transformer 提取 TF 模体并传递远端效应：`Enformer`（`196,608 bp → 128 bp, 5,313` 轨道）与 `Borzoi`（`524,288 bp → 32 bp` RNA-seq） |
| [个人基因组 eQTL 符号反转与跨基因评估陷阱](生物大模型/个人基因组eQTL符号反转与跨基因评估陷阱.md) | **Sasse/Huang (2023)** 证实仅在参考基因训出的模型虽擅长跨基因比较，但评估个体间 `eQTL` 调控方向常发符号倒转，逊于线性 `PrediXcan` |
| [DNA 长程大模型 Nucleotide Transformer 与 Evo 2 架构](生物大模型/DNA长程大模型NucleotideTransformer与Evo2架构.md) | `NT` 以 `6-mer` 扩展至 `2.5B` 擅长迁移微调；`Evo 2`（`StripedHyena 2`）与 `AlphaGenome` 以单碱基分辨率冲上 `1 Mb` 百万碱基生成预测 |
| [剪接预测网络 SpliceAI 万碱基窗与 Pangolin 组织特异](生物大模型/剪接预测网络SpliceAI万碱基窗与Pangolin组织特异.md) | `SpliceAI` 用空洞卷积覆盖 `±5,000 nt`（共 `10,000 nt`）寻获深内含子隐匿剪接突变；`Pangolin` 拓展跨物种及脑/心/肝/睾丸四组织特异预测 |
| [RNA 语言模型 RiNALMo 与低字母熵共变瓶颈](生物大模型/RNA语言模型RiNALMo与低字母熵共变瓶颈.md) | `4` 碱基单字母理论熵仅 `2.00 bits`（对比蛋白 `4.32 bits`）且 `37.5%` 随机组合能成对，易生伪发夹；`RiNALMo` 凭泛 ncRNA 预训练跨家族泛化 |
| [RNA 结构调控预测与湿实验 rMATS 边界对比](生物大模型/RNA结构调控预测与湿实验rMATS边界对比.md) | 纯序列模型看不到体内组织基因表达开关、反式 RBP 蛋白背景及 NMD 降解清零，需结合 `rMATS` / `WASP ASE` 与实验复核 |
| [单细胞编码 Geneformer 秩排序与 scGPT 表达分箱](生物大模型/单细胞编码Geneformer秩排序与scGPT表达分箱.md) | `Geneformer`（`2,048/4,096`, `Genecorpus-30M`）以秩排压抑管家基因却失绝对倍数；`scGPT`（`51` 分箱）量化表达而抹平分箱内细微幅值 |
| [单细胞大模型零样本局限与 scVI 轻基线对比](生物大模型/单细胞大模型零样本局限与scVI轻基线对比.md) | **Kedzierska (2025)** 证实零样本冻住嵌入未去耦技术批次，批次融合与聚类性能常落后 `scVI` 与轻量 `HVG + PCA + Harmony` |
| [单细胞扰动预测线性基线优势与分布外泛化](生物大模型/单细胞扰动预测线性基线优势与分布外泛化.md) | **Ahlmann-Eltze (2025)** 指出深度模型尚未稳定击败线性与均值加法基线；严禁拿未扰动对照稳态凑 Pearson `0.98`，须报 `Pearson Δ` |
| [多模态蛋白生成模型 ESM3 序列结构功能对齐](生物大模型/多模态蛋白生成模型ESM3序列结构功能对齐.md) | `ESM3` 通过 VQ-VAE 把序列、三维骨干离散结构词与功能注释统一输入单一 Transformer 联合推理生成，远跨进化距离并仍需折叠筛选 |
| [化学语言模型 ChemBERTa 与 SMILES_SELFIES 表征](生物大模型/化学语言模型ChemBERTa与SMILES_SELFIES表征.md) | `SMILES` 遇括号丢失即报废；`SELFIES` 状态机文法 `100%` 保障有效分子生成；配体–蛋白交叉注意力必做骨架切分防背诵假高分 |
| [计算病理基础模型 UNI_CONCH 与 BLEEP 空间基因推断](生物大模型/计算病理基础模型UNI_CONCH与BLEEP空间基因推断.md) | 视觉 `UNI` 与图文 `CONCH` 可提取宏观微环境特征并经 `BLEEP` 估计基因表达，但 H&E 光学图片物理上无法替代原位单分子测序 |
| [生物大模型防泄漏切分 MMseqs30 与染色体留出](生物大模型/生物大模型防泄漏切分MMseqs30与染色体留出.md) | 蛋白必经 `MMseqs2 ≤30%` 聚簇切分，DNA 必用整条染色体留出，单细胞必按患者与未见扰动留出并排查上游预训练语料污染 |
| [注意力权重非解释性与梯度归因校准边界](生物大模型/注意力权重非解释性与梯度归因校准边界.md) | **Jain & Wallace (2019)** 证伪 Attention 等价解释；须以 `Integrated Gradients / ISM` 饱和诱变、`TF-MoDISco` 与 `CRISPRi/DMS` 坐实因果 |
| [微调不确定性校准与生物主动学习实验闭环](生物大模型/微调不确定性校准与生物主动学习实验闭环.md) | 用集成方差或保形预测识别 OOD 未知高风险区，配合 `UCB / EI` 主动学习挑候送检湿实验并回流微调 **`LoRA`** 权重形成闭环 |

### 十七、T2T 基因组与图泛基因组

| 关键词卡 | 核心机制与实战避坑 |
|---|---|
| [T2T 混合组装 Verkko 与 hifiasm_UL 策略](T2T与泛基因组/T2T混合组装Verkko与hifiasm_UL策略.md) | `HiFi (15–20 kb, Q30)` 构精图 + `ONT Ultra-Long (≥100 kb)` 解串联重复环；对比 `Verkko` 自动穿图与 `hifiasm --ul` 高效分相 |
| [单倍型分相 Trio_HiC 与开关错汉明错](T2T与泛基因组/单倍型分相Trio_HiC与开关错汉明错.md) | `Switch Error`（`0.01%` 局部单点错）可引发 `50% Hamming Error` 全局嵌合倒反；`yak Trio` 靠双亲、`Hi-C` 靠单染色体三维 `cis` 互动定相 |
| [端粒基序检测 tidk 与无间隙 CHM13 指标](T2T与泛基因组/端粒基序检测tidk与无间隙CHM13指标.md) | 核实单条序列 `Ns = 0` 且依托 `tidk` 在双端物理边缘检出规范端粒基序（`TTAGGG` / `TTTAGGG`）；`CHM13v2.0` 新增 `~200 Mb` 暗区 |
| [短读长抛光反致错与 rDNA_HOR 假共识](T2T与泛基因组/短读长抛光反致错与rDNA_HOR假共识.md) | **McCartney (2022)** 发现短读抛光在 `rDNA/HOR` 跨拷贝错配，将精确 `HiFi` 篡改出移码错误（如 `FAM156B`）；必经 `k-mer` 过滤抛光 |
| [组装质控 Merqury_QV 公式与 Flagger 折叠识别](T2T与泛基因组/组装质控Merqury_QV公式与Flagger折叠识别.md) | 无参考评估 `Merqury QV = -10 log10(P)`（`QV 50` = 99.999%）；`Flagger` 依深度波峰分辨 `1×` 单拷贝 vs `≥2×` 折叠 vs `0.5×` 假重复 |
| [着丝粒高阶重复 HOR 与 StainedGlass 热图](T2T与泛基因组/着丝粒高阶重复HOR与StainedGlass热图.md) | ~`171 bp` α-卫星单体按序构筑 `HOR`；借 `StainedGlass` 一致性热图与 `HumAS-HMMER` 解析兆碱基阵列演化层序与塌陷断点 |
| [长读长原生修饰 5mCG 与 Dorado_MM_ML 标签](T2T与泛基因组/长读长原生修饰5mCG与Dorado_MM_ML标签.md) | 无亚硫酸盐降解由 `Dorado / HiFi IPD` 直接读取修饰，封装于 BAM `MM/ML (0–255)` 标签；格式重比对务必加 `samtools -T "*"` 与 `minimap2 -y` |
| [碱基修饰堆积 modkit 阈值与单倍型 ASM](T2T与泛基因组/碱基修饰堆积modkit阈值与单倍型ASM.md) | `modkit pileup` 配 `HP=1/2` 深入传统不可比对区直读印记 `ASM` 与着丝粒低甲基化 `CDR` 谷；必按 `0.80 (ML≥204)` 等严格分拆 `5mC / 5hmC` |
| [染色质纤维 Fiber_seq 的 6mA 足迹与暗区可及](T2T与泛基因组/染色质纤维Fiber_seq的6mA足迹与暗区可及.md) | 体外 `Hia5` 盖章开放 `6mA`，令单条几十 kb 分子同时共测 `5mC` 与 `6mA` 核小体足迹；极低丰度信号必须挂 `WGA` PCR 阴性对照去噪 |
| [泛基因组图拓扑 GFA 格式与 rGFA 坐标系](T2T与泛基因组/泛基因组图拓扑GFA格式与rGFA坐标系.md) | `GFA` 用 `S`（节点）、`L +/-`（带向连边）与 `W/P`（单倍型路径）编码变异图；`rGFA` 附加 `SN/SO/SR` 实现向参考坐标系回溯锚定 |
| [建图流程 Minigraph_Cactus 与 PGGB 无参对比](T2T与泛基因组/建图流程Minigraph_Cactus与PGGB无参对比.md) | `Minigraph-Cactus` 参考锚定产出无环 DAG 极佳兼容人群比对；`PGGB` 全对全无偏构建保留复杂倒位有环且消除参考偏向 |
| [参考偏倚消除与单倍型路径压缩边界](T2T与泛基因组/参考偏倚消除与单倍型路径压缩边界.md) | HPRC `47` 组装揭示 `~119 Mb` 非参考序列；但全着丝粒无剪裁缩成高入度自环“毛球”将拖瘫比对，须依染色体分区与 `odgi` 拓扑清理 |
| [图比对器 vg_giraffe 与 GraphAligner 长读长映射](T2T与泛基因组/图比对器vg_giraffe与GraphAligner长读长映射.md) | `vg giraffe` 凭 `GBWT` 剪除假路径令短读图比对媲美 `BWA-MEM`；`GraphAligner` 锚定长读长穿越大结构气泡输出通用 `GAF` |
| [非比对分型 PanGenie 与多态复杂 SV 解码](T2T与泛基因组/非比对分型PanGenie与多态复杂SV解码.md) | `PanGenie` 统计短读长针对三代已分相气泡的特异 `k-mer` 频数并经隐马尔可夫模型精准推算复杂 SV/VNTR 基因型，限定于面板已知多态 |
| [泛基因 PAV 统计 Heaps 定律与 Liftoff 防假缺失](T2T与泛基因组/泛基因PAV统计Heaps定律与Liftoff防假缺失.md) | `Heaps` 定律区分开放（`γ>0`）与闭合泛基因；严禁把从头预测漏标当作真基因缺失，须经 **`Liftoff`** 同源映射与原始读段深度排除假 `PAV` |
| [参考迁移 GRCh38 与 CHM13 的 LiftOver 分裂陷阱](T2T与泛基因组/参考迁移GRCh38与CHM13的LiftOver分裂陷阱.md) | 跨版本 `UCSC liftOver` 遇纠偏倒位/多拷贝易分裂丢弃；迁注释用 `Liftoff`，迁 GWAS 统计量必校验 `REF/ALT` 翻转与重新估算局部 `LD` |
| [结构变异 SV_eQTL 与泛基因组图 GWAS 关联](T2T与泛基因组/结构变异SV_eQTL与泛基因组图GWAS关联.md) ｜ 多等位 CNV 与年轻 TE 插入与两态 SNP 呈低 LD，借助 `PanGenie SV-eQTL` 与图节点/$k$-mer GWAS 捕回传统阵列盲区的缺失遗传力 |
| [T2T 泛基因组工程闭环与跨版本复现审计](T2T与泛基因组/T2T泛基因组工程闭环与跨版本复现审计.md) | 全程锁定 `tidk` → `QV ≥ 50` → `Flagger` → 禁短读硬抛光 → `MM/ML + WGA` → `Liftoff` 去假 PAV → 参考版本及等位链向核查五重关口 |

### 十八、附属专题 · 蛋鸡遗传育种与生信实战

| 关键词卡 | 核心机制与实战避坑 |
|---|---|
| [鸡微染色体与高重组 GC 结构特性](蛋鸡遗传育种/鸡微染色体与高重组GC结构特性.md) | 鸡 `2n=78` 中 `chr11–38` 微染色体 `GC 50–65%+`、重组 `5–15+ cM/Mb` 且 `LD` 极快崩塌，芯片密度与滑窗必须按 `cM` 分级 |
| [鸡 GGswu1 T2T 与 GRCg7w 白来航参考](蛋鸡遗传育种/鸡GGswu1_T2T与GRCg7w白来航参考.md) | 胡须鸡 T2T `GGswu1` 补全 `6` 条点染色体找回“鸟类失踪基因”；`GRCg7w` 白来航父本原生缺 `chrW`，测母鸡须补配完整 `ZW` |
| [鸟类 ZW 性染色体与不完全剂量补偿](蛋鸡遗传育种/鸟类ZW性染色体与不完全剂量补偿.md) | 鸟类无全染色体 Z 失活，`M:F ≈ 1.2–1.5×`、`Z:A ♀ ≈ 0.5–0.7`；`MHM` 呈斑块式局部平衡，`W` 携带多拷贝 `HINTW` |
| [鸡 chrZ 半倍体过滤与混性别定量偏倚](蛋鸡遗传育种/鸡chrZ半倍体过滤与混性别定量偏倚.md) | 母鸡 `chrZ` 物理 `0.5×` 单拷贝：VCF 用 `-ploidy 1` 防 `HWE` 删光，混性别 DE 必控 `~ sex + group` 且按 `Z/A` 深度秒核样本登记性别 |
| [家鸡红原鸡驯化与 BCDO2 黄皮渗入](蛋鸡遗传育种/家鸡红原鸡驯化与BCDO2黄皮渗入.md) | `863` 基因组定锚云南–泰北 *G. g. spadiceus* 主起源及灰原鸡 `BCDO2` 黄皮渗入；对比白来航、褐壳系与地方蛋鸡分化 |
| [蛋鸡 600K / 55K 芯片与 1x 低深度填补](蛋鸡遗传育种/蛋鸡600K_55K芯片与1x低深度填补.md) | `Affymetrix 600K`、国产 `55K` 与 `1× lcWGS + STITCH/GLIMPSE2`（`>98%` 精度）；闭锁纯系低 $N_e$（`40–100`）放宽 `HWE` 并分长短 `ROH` |
| [蛋鸡肝卵巢 VLDLR 轴与 100 周龄 RRM 模型](蛋鸡遗传育种/蛋鸡肝卵巢VLDLR轴与100周龄RRM模型.md) | 雌激素促肝 `VTG/APOVLDLII` 经 `chrZ` 连锁 `VLDLR` 入卵黄（`ro` 突变阻断致停产高血脂）；`100` 周龄需分离死淘截尾，勿补 `0` |
| [蛋鸡产蛋持久力与 Legendre 随机回归](蛋鸡遗传育种/蛋鸡产蛋持久力与Legendre随机回归.md) | 借 `2–4` 阶正交 Legendre 随机回归模型拆分高产总基线（$\phi_0$）与 `70–100` 周产蛋持久力斜率（$\phi_1$），防边缘振荡 |
| [蓝壳蛋 EAV-HP 与褐壳鱼腥味 FMO3 标记](蛋鸡遗传育种/蓝壳蛋EAV_HP与褐壳鱼腥味FMO3标记.md) | `Chr1 SLCO1B3` 上游 `~4.2 kb EAV-HP` 插入促胆绿素蓝壳蛋；`Chr8 FMO3 (T329S)` 隐性突变致菜籽饼日粮鱼腥味，可单代清零 |
| [蛋鸡伴性慢羽 K 与银羽 SLC45A2 自别雌雄](蛋鸡遗传育种/蛋鸡伴性慢羽K与银羽SLC45A2自别雌雄.md) | `chrZ` `K`（`176,324 bp` 串联重复涉 `PRLR/SPEF2 + ev21`）与 `S`（`SLC45A2`）实现公隐配母显 1 日龄 `99%` 肉眼分公母 |
| [蛋壳基质 OC116 与钙化节律基因](蛋鸡遗传育种/蛋壳基质OC116与钙化节律基因.md) | 壳腺 `20h` 节律内 `CALB1/ATP2B1` 泵钙叠加有机模板 `OC116 (MEPE)` 与 `OCX32/36` 固化方解石抗破损；壳色须记定量 `L*a*b*` |
| [蛋品质哈氏单位与龙骨钙代谢平衡](蛋鸡遗传育种/蛋品质哈氏单位与龙骨钙代谢平衡.md) | 哈氏单位 `HU` 必控储蛋日龄与温度；蛋重增大常与壳厚负相关；高产长期透支髓质骨后侵蚀皮质骨诱发福利散养 **龙骨骨折** |
| [蛋鸡四系配套杂交与纯杂遗传相关 r_pc](蛋鸡遗传育种/蛋鸡四系配套杂交与纯杂遗传相关r_pc.md) | `(A×B)♂ × (C×D)♀` 分工解耦合；单笼纯繁 vs 商业合笼/平养 `G×E`、显性及微染色体 `LD` 相位反转令 $r_{pc}$ 常仅 `0.55–0.85` |
| [蛋鸡等位基因品系来源 BOA 与 CCPS 联合选择](蛋鸡遗传育种/蛋鸡等位基因品系来源BOA与CCPS联合选择.md) | `CCPS` 双性状纳入商业半同胞杂交测试；`BOA` 定相追溯杂交基因来自哪个纯系，彻底消除微染色体跨品系 `LD` 冲突 |
| [公鸡限性产蛋性状 ssGBLUP 与世代间隔](蛋鸡遗传育种/公鸡限性产蛋性状ssGBLUP与世代间隔.md) | 破解公鸡零产蛋：幼龄公鸡 `ssGBLUP` 在性成熟前即精准分辨全同胞孟德尔偏差，使世代间隔压缩近半；十万系谱用 `APY` 提速 |
| [蛋鸡剩余采食量 RFI 与 OCS 近交控制](蛋鸡遗传育种/蛋鸡剩余采食量RFI与OCS近交控制.md) | `RFI` 回归剥离体重、增重 $\Delta\text{BW}$ 与产蛋量直选纯省料高产鸡；以 $\mathbf{G}$ 阵跑 **`OCS`** 限制人工授精纯系 $\Delta F \le 0.5\%$/代 |
| [ChickenGTEx 顺式调控与直系同源映射](蛋鸡遗传育种/ChickenGTEx顺式调控与直系同源映射.md) | `ChickenGTEx` 跨越 `28` 核心组织产出 `~297 万` *cis*-eQTL；通路富集前必将 `ENSGALG/LOC` 映射至直系同源符号并控旁系分母 |
| [蛋鸡肝 VTG 转录偏斜与有核红细胞 scRNA 陷阱](蛋鸡遗传育种/蛋鸡肝VTG转录偏斜与有核红细胞scRNA陷阱.md) | 开产肝 `VTG/APOVLDLII` 抢占文库引发 `TMM/DESeq2` 假下调；鸡成熟红细胞有核，抗 `ACK` 且破损泄 `HBA1/HBAD` 必用 `SoupX` |
| [鸡 Chr16 极简 MHC-B 与 chNHE1 抗 ALV-J](蛋鸡遗传育种/鸡Chr16极简MHC_B与chNHE1抗ALV_J.md) | `Chr16 MHC-B`（`~92 kb/19` 基因）主宰马立克 `MDV`（$B^{21}$ 抗 vs $B^{19}$ 感）；`ALV` 鉴伪禁拿 `gag/pol` 须看高变 `env`，`chNHE1 W38` 阻断感染 |
| [蛋鸡盲肠输卵管微生物与有核宿主去污染](蛋鸡遗传育种/蛋鸡盲肠输卵管微生物与有核宿主去污染.md) | 鸡盲肠 `SCFA` 助老龄高产钙吸收；输卵管鸟枪法 `85–98%` 读段为有核宿主 DNA，需完整含 `chrW` 参考剥离并拦截 *S. Enteritidis* |
| [鸡图泛基因组 SV 与微染色体 Liftoff 校验](蛋鸡遗传育种/鸡图泛基因组SV与微染色体Liftoff校验.md) | 构建鸡图泛基因组接纳地方蛋鸡 `SV/PAV` 与 `PanGenie` 分型；必经 `Liftoff` + 测序深度防高 GC 微染色体漏注假缺失 |
| [鸡内源逆转录病毒 ALVE 图谱与断点鉴伪](蛋鸡遗传育种/鸡内源逆转录病毒ALVE图谱与断点鉴伪.md) | 多态 `ALVE` 兼具指纹与调控功能禁硬屏蔽，定位新插入必须锁定“宿主单拷贝边界 + `LTR`”跨界断点且纳入 `chrW` |
| [蛋鸡隐性致死单倍型与纯合子缺失扫描](蛋鸡遗传育种/蛋鸡隐性致死单倍型与纯合子缺失扫描.md) | 在活鸡群检出期望高频却实测 `0` 纯合子的单倍型，无需剖检死胚即可精准避开“携带公 × 携带母”救回 `25%` 胚损 |
| [鸡储精腺 SST 受精期与孵前性别鉴定](蛋鸡遗传育种/鸡储精腺SST受精期与孵前性别鉴定.md) | `UVJ` 储精腺 `SST` 保活精子 `10–14+` 天；第 `9` 天尿囊液 `E1S` 与第 `11–14` 天 `VIS/NIR` 高光谱驱动禁扑杀公雏转型 |
| [蛋鸡群体啄癖与间接遗传效应 IGE](蛋鸡遗传育种/蛋鸡群体啄癖与间接遗传效应IGE.md) | 混笼散养中 `σ_T²` 随 `(n−1)² σ_AS²` 倍增，Muir–Bijma 联合直接+同伴间接遗传效应防错选高产反社会啄癖鸡 |
| [蛋鸡热应激呼吸性碱中毒与 THI 反应规范](蛋鸡遗传育种/蛋鸡热应激呼吸性碱中毒与THI反应规范.md) | 无汗腺蛋鸡高温喘息排 `CO₂` 引爆呼吸性碱中毒切断蛋壳钙源；以 `THI` 反应规范斜率平衡适温高产与热浪耐受 |
| [BLUPF90 与 HIBLUP 蛋鸡建模核心参数](蛋鸡遗传育种/BLUPF90与HIBLUP蛋鸡建模核心参数.md) | `PLINK` 必加 `--chr-set 38`；`RENUMF90 RRM` 必附 `pe` 永久环境防 `h²` 虚高，`tunedG 2` 与 `APY` 加速十万级评估 |
| [OptiSel 配种选配与 ChickenQTLdb 注释](蛋鸡遗传育种/OptiSel配种选配与ChickenQTLdb注释.md) | `OptiSel` 依 `G` 阵限 `ΔF ≤ 0.5%` 避配同胞与致死携带者生成选配单；`ChickenQTLdb/OMIA/VEP` 务必先统转 `GRCg7b` 再查重 |
| [蛋鸡脂肪肝出血综合征 FLHS 与脂输出](蛋鸡遗传育种/蛋鸡脂肪肝出血综合征FLHS与脂输出.md) | 日产 `5–6 g` 卵黄脂致肝 `MTTP/APOB` 输出堵车引发 `FLHS`；对比健康鸡须剥离 `VTG/APOVLDLII` 防止标准化假性反转 |
| [蛋鸡 IBV 假母鸡与 ANP32A 抗流感多靶编辑](蛋鸡遗传育种/蛋鸡IBV假母鸡与ANP32A抗流感多靶编辑.md) | 雏鸡 `1–14` 日龄 `IBV` 闭锁输卵管造“假母鸡”；Idoko-Akoh (2023) `ANP32A (N129I/D130N)` 逃逸证明须多靶协同 `ANP32B/E` |

---

返回[知识库总览](../README.md) ｜ 进入[公共基座导航](../00-公共基座/README.md) ｜ 返回[专题一导航](../01-测序技术与基因组变异/README.md) ｜ 返回[专题二导航](../02-群体遗传与选择信号/README.md) ｜ 返回[专题三导航](../03-GWAS与Post-GWAS/README.md) ｜ 返回[专题四导航](../04-转录组与多组学定量/README.md) ｜ 返回[专题五导航](../05-基因组预测与数量遗传/README.md) ｜ 返回[专题六导航](../06-序列比对组装与分子演化/README.md) ｜ 返回[专题七导航](../07-转录调控网络剪接与因果推断/README.md) ｜ 返回[专题八导航](../08-蛋白质结构预测与功能设计/README.md) ｜ 返回[专题九导航](../09-宏基因组与微生物组全流程/README.md) ｜ 进入[专题十导航](../10-空间组学与单细胞多模态整合/README.md) ｜ 进入[专题十一导航](../11-生物基础模型与Transformer应用/README.md) ｜ 进入[专题十二导航](../12-T2T基因组与图泛基因组/README.md) ｜ 进入[专题十三（蛋鸡）导航](../13-蛋鸡遗传育种与生信实战/README.md)
