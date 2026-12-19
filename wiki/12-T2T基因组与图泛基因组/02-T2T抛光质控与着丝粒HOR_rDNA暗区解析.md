# 02｜T2T 抛光质控与着丝粒 `HOR / rDNA` 暗区解析

> **本篇定位**：拿到两条端到端完整连贯的单倍型后，初学者顺手套用传统长读长流程习惯——**“拿高深度二代 `Illumina` 短读长跑几轮 `Pilon / Racon` 抛光磨掉同聚物错误”——恰恰是摧毁 T2T 组装精度的最大杀手！** 本篇剖析 **McCartney 等（2022）** 发现的“短读长抛光反而在 `rDNA` 与着丝粒 `HOR` 制造假移码”的机理，并系统梳理无参考 k-mer 质控 **`Merqury QV`**、长读长深度异常扫描 **`Flagger`** 与着丝粒串联图谱 **`StainedGlass / HumAS-HMMER`**。
>
> **前置衔接**：`k-mer` 与传统 `BUSCO` 基础见[专题六第 02 篇](../06-序列比对组装与分子演化/02-索引结构BWT与从头基因组组装评估.md)。

---

## 一、致命惯性陷阱：为什么千万别拿 `Illumina` 短读长盲目抛光 T2T 组装？

在老一代容易出现大量单碱基错配与同聚物插入缺失的 ONT R9 / PacBio CLR 时代，“二代短读长抛光”曾是标配救命稻草。然而当人类 T2T 联盟验证 `CHM13` 时（**McCartney 等, *Nat Methods*, 2022**），研究者惊愕地发现：**自动化的二代短读长抛光非但没有把高度精确的 `HiFi` 组装变好，反而在重复区亲手“修”出了大量原本不存在的假错误！**（图 12-02-1）：

![短读长Illumina抛光在多拷贝rDNA和HOR中跨拷贝错配引发假移码报错机理](assets/12-02-short-read-polishing-false-errors.svg)

1. **物理错因（Multi-copy Ambiguous Mapping）**：
   只有 `150 bp` 长的 `Illumina` 读段，面对基因组里有几十上百个近似拷贝（相似度 `99.5%`）的 **`rDNA` 阵列、片段重复（SD）或着丝粒 `HOR`** 时，短读段根本分不清自己到底来自第 3 份拷贝还是第 27 份拷贝！
2. **共识篡改灾变（例如 `FAM156B` 假错例）**：
   比对器把属于其他高拷贝旁系基因或不同单倍型上的带有微弱 SNP/Indel 差异的短读段强行堆叠到主目标拷贝上。短读抛光软件误以为“这儿堆积了高支持度变异！”，于是直接**把原本由 `HiFi` 正确拼出的碱基覆盖改写成混合旁系碱基，人为引入编码框移码（Frameshift）或假突变（如 McCartney 报道的 *FAM156B* 等多拷贝区案例）**！
3. **现代 T2T 抛光正确范式**：
   - 主体由 **`Q30+ PacBio HiFi`（`Verkko/hifiasm`）** 构成，碱基精度天然已高出二代比对容错能力，**不要再盲跑全基因组 `Illumina Pilon`**；
   - 如仅为了修正罕见极长同聚物（Homopolymer）或 ONT 桥接残留缺口，必须采用 **仅限独特单拷贝区域映射 + 严格限制 `k-mer` 单倍型特异校验（Marker-assisted polishing）** 的精准抛光流（如结合 `Merfin` / `NextPolish2` 仅保留不产生新错误 $k$-mer 的修正）。

---

## 二、真伪辨别双核心：`Merqury QV` 与 `Flagger` 折叠/假重复审计

拼出几条超长染色体并不意味着里面真的没有“折叠少算一半”或“未分相多出一块”。T2T 时代的两大金标准质控工具各守一道硬门（图 12-02-2）：

![Merqury QV碱基精确度换算与Flagger通过读段覆盖深度定位塌陷与假重复](assets/12-02-merqury-qv-and-flagger-duplications.svg)

### 1. 无参考碱基共识精度：`Merqury`（Rhie 等, *Genome Biol*, 2020）

`Merqury` 将高精准原始测序读段切分为 $k$-mer 集合（如 $k = 21$，依托 `Meryl` 统计），检查组装序列中究竟有多少个“原始高精度读段里根本不存在的错误 $k$-mer”，从而无需参考基因组直接推导出单碱基错误率 $P_{\text{error}}$ 与 Phred 风格质量值 `QV`：

$$\text{QV} = -10 \log_{10}(P_{\text{error}})$$

* **精准刻度标尺**：
  - **`QV 40`**：$P_{\text{error}} = 10^{-4}$（`99.99%` 准确率，每 `10 kb` 约 `1` 处错）；
  - **`QV 50`**：$P_{\text{error}} = 10^{-5}$（**`99.999%`** 准确率，每 **`100 kb`** 仅有 **`1`** 处错——当代优质 `HiFi + T2T` 及格线）；
  - **`QV 60+`**：$P_{\text{error}} = 10^{-6}$（**`99.9999%`**, 百万碱基级零瑕疵，如完善版 `CHM13` 与 HPRC 精选组装可突破 `QV 55–60+`）。

### 2. 结构拼接完整性审计：`Flagger`（Liao 等, HPRC *Nature* 2023）

即便 `QV = 60`（每个局部字母全都拼对），组装器依然可能在重复区把“两份相邻近拷贝压缩叠成了一份（**Collapsed duplication**）”，或者把“同一单倍型因微弱测序误差分叉出的冗余碎块当成了独立第二份（**False duplication**）”。

`Flagger` 通过把高精度 `HiFi` 长读段回帖到最终两套合体二倍体组装上，按全基因组期望单倍体覆盖度（设每套单倍体平均深为 $D_{\text{hap}}$）扫描局部读段深度分布混合模型，将基因组精准标记为四类区域：
- **`Haploid`（健康正常单拷贝区，深度 $\approx 1\times D_{\text{hap}}$）**：分相完全无误的核心区域；
- **`Collapsed`（塌陷重复错误，深度 $\ge 2\times D_{\text{hap}}$）**：原本该拼出 2–4 份的重复区在组装图上被叠合压缩成 1 份，导致所有拷贝的读段全压在这 1 份上面，引发深度异常倍数飙升；
- **`Duplicated` / `Error`（虚假冗余或杂散错误，深度 $\approx 0.5\times D_{\text{hap}}$ 或接近 `0`）**：应当在两套单倍型对齐区中剥离审查，严防把虚假碎片带进下游 `PAV` 或基因复制分析！

---

## 三、穿透着丝粒“黑洞”：`HOR` 结构、核糖体 `rDNA` 与 `StainedGlass`

传统 Dot plot 点阵图在面对数百万碱基、相似度高达 `98%–99.9%` 的人类着丝粒串联重复时，整张图会彻底涂成一片毫无层次的黑块，根本无法看清演化层次。现代着丝粒与近端着丝粒短臂分析依赖两大专精工具（图 12-02-3）：

![着丝粒171bp单体组织成HOR高阶重复结构及StainedGlass全尺度热图解剖](assets/12-02-centromere-hor-and-stainedglass.svg)

1. **着丝粒分级结构（`171 bp` 单体 $\to$ `HOR` 高阶重复）与 `HumAS-HMMER`**：
   人类典型着丝粒并非单调重复同一种短序列，而是由长度约 **`171 bp`** 的 α-卫星单体（Monomer）先以不同排列顺序组合成一套多单体组合（称为 **Higher-Order Repeat, `HOR`**，例如 `4-mer` 到 `30-mer` 不等的大单元），随后整套 **`HOR`** 再首尾相连串联成几兆碱基长的核心阵列（往往只有中央最年轻同质 `HOR` 才负载着 `CENP-A` 动粒组装功能！）。
   * **`HumAS-HMMER`** 利用针对人类不同着丝粒祖先单体的隐马尔可夫模型，可全自动把长读长和 T2T 组装中的 `HOR` 精确切块归类并测定多态拷贝扩缩；
2. **`StainedGlass`（Vollger 等, *Bioinformatics*, 2022）身份一致性热图**：
   将几 Mb 至全染色体滑窗切分成 `2–5 kb` 小窗口，高效两两计算局部高精细碱基序列一致性并用色彩梯度渲染上三角形矩阵图——能瞬间直观暴露“核心活跃高同质区（深红 `>99%`）”、“远侧老化发散区（黄绿 `85–95%`）”、“新发生的大片段倒位与复制事件”以及潜在的 **折叠组装断裂点**！

---

## 四、实战排查清单（T2T QC & Centromere Audit）

- [ ] **禁止粗暴二代抛光**：核实流程中绝无全基因组范围直接运行未做 $k$-mer 过滤的 `Illumina Pilon / Racon`；检查多拷贝编码基因是否存在错位修正。
- [ ] **双轨 QC 汇报标准**：同步提交 `Merqury` 全局 `QV`（目标 `≥ 50`）与 **$k$-mer 完整性百分比（Completeness）**，配合 **`Flagger`** 统计 `Collapsed` 与 `False duplicated` 所占基因组总百分比（优秀二倍体通常 `< 1%`）。
- [ ] **着丝粒真实性复核**：利用 `StainedGlass` 检查核心 `HOR` 热图是否连续对称无异常垂直截断带，同时对照 `ONT Ultra-Long` 跨断点读段深度分布排除人工硬接假象。

---

## 延伸阅读与参考文献

* **本篇新增关键词卡片**：
  * [短读长抛光反致错与 rDNA_HOR 假共识](../关键词库/T2T与泛基因组/短读长抛光反致错与rDNA_HOR假共识.md)
  * [组装质控 Merqury_QV 公式与 Flagger 折叠识别](../关键词库/T2T与泛基因组/组装质控Merqury_QV公式与Flagger折叠识别.md)
  * [着丝粒高阶重复 HOR 与 StainedGlass 热图](../关键词库/T2T与泛基因组/着丝粒高阶重复HOR与StainedGlass热图.md)
* **核心文献**：
  1. **McCartney AM, Shafin K, Alonge M, et al. (2022).** *Chasing perfection: validation and polishing strategies for telomere-to-telomere genome assemblies.* Nature Methods 19:687–695.
  2. **Rhie A, Walenz BP, Koren S, Phillippy AM (2020).** *Merqury: reference-free quality, completeness, and phasing assessment for genome assemblies.* Genome Biology 21:245.
  3. **Vollger MR, Kerpedjiev P, Phillippy AM, Eichler EE (2022).** *StainedGlass: interactive visualization of massive tandem repeat structures with identity heatmaps.* Bioinformatics 38:2049–2051.
