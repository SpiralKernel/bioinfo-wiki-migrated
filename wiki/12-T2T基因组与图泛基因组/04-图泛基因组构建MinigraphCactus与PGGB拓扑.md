---
updated: "2026-12-30"
aliases: ["图泛基因组构建：Minigraph-Cactus vs PGGB 与图拓扑"]
---

# 图泛基因组的节点、路径与参考偏倚

> 两份基因组大部分相同，其中一份中间多了一段。用一条线表示时，必须选定哪一份作参照。用一张图表示时，可以让两条路径共享相同部分，在差异处各走一段。

在[序列图](../关键词库/T2T与泛基因组/泛基因组图拓扑GFA格式与rGFA坐标系.md)中，节点可以保存序列片段，边表示片段之间的连接，路径记录某一份序列如何经过这些片段。图能保留多种选择，但覆盖范围仍取决于收录的样本。

相关阅读　[端粒到端粒组装与单倍型分相](01-T2T超长组装架构Verkko与hifiasm单倍型定相.md) · [结构变异、拷贝数与存在缺失有什么区别？](../01-测序技术与基因组变异/05-结构变异CNV与PAV.md)

## 一、告别单线参考偏倚：泛基因组图格式（`GFA v1` 与 `rGFA`）解码

把基因组的几个片段依次记作 A、B、C。若两份样本的路径分别为 `A → B → C` 和 `A → C`，那么 A、C 都可以共用，在 B 处出现分支，之后又汇合。这种局部形状常被称为气泡（bubble）。

对第二条路径来说，第一条多了一段 B。若把第一条当参考，第二条又会被描述为缺了一段 B。差异本身没有变，变的是参照方向。参见[人类泛基因组参考草图](https://www.nature.com/articles/s41586-023-05896-x)。

![线性参考偏倚与GFA(S/L/W/P)和rGFA图坐标系编码图解](assets/12-04-pangenome-gfa-rgfa-and-refbias.svg)

| `GFA / rGFA` 核心记录行 | 内部字段与表达语义 | 工程级关键价值与陷阱 |
|---|---|---|
| **`S`（Segment 节点）** | `S  <node_id>  <sequence>`：一段无分叉的具体核苷酸序列 | 图越细碎节点越多，`rGFA` 额外附加 **`SN`（源参考染色体名）、`SO`（偏移坐标）与 `SR`（秩 rank，`0` 为主参考）** 实现向主参考线性坐标回溯！ |
| **`L`（Link 有向边）** | `L  u  +  v  -  0M`：表示节点正链/负链（`+/-`）如何首尾顺接 | 带负链反转相连允许直接表达染色体**倒位（Inversion）与回环复制** |
| **`W`（Walk）与 `P`（Path）** | 完整记录“某特定单倍型（如 `HG002#1#chr1`）从头到尾究竟踩过哪些有序节点” | 没有 `Walk / Path` 的纯拓扑图只剩散乱碎片，失去了构建单倍型索引（`GBWT`）和分型先验的骨架！ |

---

## 二、两大主流建图架构正面交锋：`Minigraph-Cactus` vs `PGGB`

人类泛基因组参考联盟（HPRC，Liao 等, *Nature*, 2023）基于 **`47` 份分相二倍体基因组**发布了首版人类图泛基因组草案（新增约 **`119 Mb`** 原 `GRCh38` 所缺的常染色体常染色质多态序列，且其中 **`~90 Mb` 来自结构变异**）。当前建图路线形成了两大旗舰体系（图 12-04-2）：

![Minigraph-Cactus参考渐进有向无环图 vs PGGB全对全无偏构建拓扑对比图](assets/12-04-minigraph-cactus-vs-pggb-topology.svg)

| 比较维度 | **`Minigraph-Cactus`**（Hickey 等, *Nat Biotechnol*, 2024） | **`PGGB` (`PanGenome Graph Builder`)**（Garrison 等, *Nat Methods*, 2024） |
|---|---|---|
| **建图指导原则** | **参考引导渐进式（Reference-anchored）**：先由 `minigraph` 从核心参考骨架逐步只挂载大型 `SV`（`≥ 50 bp`），再用 `Cactus` 填入碱基级全部 `SNP / Indel` | **完全无参考全对全互比（All-to-all Reference-free）**：借助 `wfmash` 全两两映射 $\to$ `seqwish` 无损诱导出变图 $\to$ `smoothxg` + `GFAffix` 局部多序列重排整理（`1D` 拓扑压平） |
| **环路（Cycles）处理策略** | **刻意阻断倒位等长环回流（强制生成 DAG / 有向无环图，常见剪掉着丝粒极致串联区）**，确保坐标系可单向线性排序推进 | **原生忠实保留有向倒位环路与多拷贝复杂串联收缩（Cycle-capable）**，任何一段真实序列均按全同源对称平等对待 |
| **参考偏倚与坐标兼容性** | 轻度继承锚定参考骨架的选择顺序影响；但完美兼容下游传统 `vg giraffe`、直接坐标 `surject` 回 `GRCh38/CHM13` 与大规模人群 VCF 投射 | 理论彻底零参考偏倚（不会漏掉脱离主干的极端异质区）；但在高度纠缠微环处部分仅支持 DAG 的旧式映射/投影工具会报错崩溃 |

---

## 三、图复杂度权衡：`odgi` 拓扑梳理、倒位环与着丝粒“毛球坍塌”

把几十份包含未简化着丝粒高阶重复或复杂倒位的组装一股脑喂进 `PGGB` 时，常常看到局部区域像乱麻一样拧成一团缠绕极紧的“毛球（Hairball）”（图 12-04-3）：

![复杂倒位有环节点与odgi图拓扑整理及片段截取边界](assets/12-04-graph-cycles-and-coordinate-anchoring.svg)

1. **为什么“完美无损保留所有重复环”反而会摧毁实用比对速度？**
   如果在着丝粒里几千份 `99.9%` 相同的单体全都塌缩成图上一个短短 `171 bp` 的高重入自环节点，比对器顺着环绕转路径搜索的组合数量呈指数级爆炸，既极慢又毫无唯一定位价值！
2. **现代泛基因组工程务实分区策略**：
   - **按染色体/直系区间切分建图**：人类（`HPRC`）在跑 `PGGB` 或 `Minigraph-Cactus` 前先用主同源锚定分群（Partition into communities by chromosome），防止非同源近端着丝粒短臂互相打结；
   - **屏蔽/单独处理着丝粒卫星阵列**：常染色体功能基因区与一般 SV 放进泛基因组图做人群高频比对与基因分型；超高同质着丝粒 `HOR` 则结合第 02 篇 `StainedGlass` 与独立单体拷贝序列作专病分析；
   - **依托 `odgi` 进行拓扑梳理与质量检查**：用 `odgi sort` 按 1D 图排序优化访问局部性，并用 `odgi stats` / `odgi viz` 扫描是否存在断裂孤岛组件或反常高入度死结节点。

```bash
# 1. Minigraph-Cactus 参考锚定建图极简示例 (推荐面向人群重测序比对与传统坐标映射主干)
cactus-pangenome ./js ./samples.seqfile \
  --outDir ./mc_out --outName hprc_chr20 --reference CHM13 \
  --vcf --giraffe --gfa --gbz

# 2. PGGB 全无偏泛基因组图构建 (配合 odgi 查看 1D 拓扑分布与统计信息)
pggb -i all_haplotypes_chr20.fa.gz -o pggb_out -n 10 -t 32 -p 95 -s 5000
odgi stats -i pggb_out/*.og -S
```

---

## 四、泛基因组图构建与 `vg stats / odgi` 拓扑质控实战工作流模板

```bash
# 1. Minigraph-Cactus：制备单倍型清单（PanSN 命名：样本.单倍型 路径）并构建 DAG 泛基因组图
cat <<'EOF' > samples.seqfile
CHM13	/data/refs/T2T_CHM13v2.0.chr20.fa.gz
HG002.1	/data/haps/HG002.hap1.chr20.fa.gz
HG002.2	/data/haps/HG002.hap2.chr20.fa.gz
HG005.1	/data/haps/HG005.hap1.chr20.fa.gz
HG005.2	/data/haps/HG005.hap2.chr20.fa.gz
EOF

cactus-pangenome ./js_chr20 ./samples.seqfile \
  --outDir ./mc_chr20 --outName hprc_chr20 \
  --reference CHM13 \
  --vcf --giraffe --gfa --gbz --odgi --maxCores 32

# 2. vg stats：审计压缩图（GBZ）节点数、边数、总序列长度与弱连通组件
vg stats -z -l -N -E ./mc_chr20/hprc_chr20.gbz

# 3. PGGB 全对全无参考建图（按染色体分群输入，-n 等于输入单倍型总数）
bgzip -@ 8 -c all_chr20_haplotypes.fa > all_chr20_haplotypes.fa.gz
samtools faidx all_chr20_haplotypes.fa.gz
pggb -i all_chr20_haplotypes.fa.gz -o pggb_chr20 \
  -n 10 -p 98 -s 10000 -t 32

# 4. odgi 拓扑整理、路径完备性统计与 1D 线性结构可视化（核查断裂孤岛与毛球纠缠）
odgi sort -i pggb_chr20/*.final.og -o pggb_chr20/chr20.sorted.og -p Ygs -t 16
odgi stats -i pggb_chr20/chr20.sorted.og -S -W > pggb_chr20/graph_stats.tsv
odgi viz -i pggb_chr20/chr20.sorted.og -o pggb_chr20/chr20_1d_topology.png -x 2000 -y 500
```

---

## 五、图泛基因组构建与拓扑梳理常见排障自查表

| 异常表现 | 底层原因剖析 | 排查与纠正举措 |
|---|---|---|
| **全基因组直接喂给 `PGGB` 引发内存爆仓或局部拧成“毛球”** | 近端着丝粒短臂 `rDNA` 与高同质 `HOR` 跨染色体互相缠结，导致大量高重入自环组合爆炸 | 建图前先按同源染色体分群（如 `wfmash` 社区划分），并单独剥离或屏蔽超高同质着丝粒阵列后再分染色体建图 |
| **下游 `vg giraffe` / `GBWT` 建索引失败或缺失单倍型信息** | 输入 `GFA` 仅含 `S / L` 节点与边，缺失记录各单倍型轨迹的 `W`（Walk）或 `P`（Path）行 | 使用 `odgi stats -P` 或 `grep -m 5 "^[WP]"` 确认图内嵌有完整单倍型路径，优先使用带 `--gbz` 的官方流程导出 |
| **`PGGB` 产出的有环图直接跑传统线性投影或旧版工具报错** | `PGGB` 原生保留倒位环路与多拷贝回环，不满足部分工具隐含的有向无环图（DAG）假设 | 面向群体短读长 `vg giraffe` 与线性坐标投射主干优先选 `Minigraph-Cactus`；如需分析 `PGGB` 局部倒位环请改用 `odgi` 生态工具 |
| **`cactus-pangenome` 导出 VCF 单倍型折叠错乱或参考坐标缺失** | `samples.seqfile` 中双单倍型命名未遵循 `Sample.1 / Sample.2` 规范，或主参考未排在首位 | 规范命名并在 `--reference` 中显式指定主参考坐标骨架；运行后用 `vg stats` 与 `bcftools stats` 交叉核对样本单倍型数 |

---

## 延伸阅读与参考文献

* **本篇新增关键词卡片**：
  * [泛基因组图拓扑 GFA 格式与 rGFA 坐标系](../关键词库/T2T与泛基因组/泛基因组图拓扑GFA格式与rGFA坐标系.md)
  * [建图流程 Minigraph_Cactus 与 PGGB 无参对比](../关键词库/T2T与泛基因组/建图流程Minigraph_Cactus与PGGB无参对比.md)
  * [参考偏倚消除与单倍型路径压缩边界](../关键词库/T2T与泛基因组/参考偏倚消除与单倍型路径压缩边界.md)
* **核心文献**：
  1. **Liao WW, Asri M, Ebler J, et al. (2023).** *A draft human pangenome reference (HPRC, 47 phased diploid genomes).* Nature 617:312–324.
  2. **Hickey G, Monlong J, Ebler J, et al. (2024).** *Pangenome graph construction from genome alignments with Minigraph-Cactus.* Nature Biotechnology 42:663–673.
  3. **Garrison E, Guarracino A, Heumos S, et al. (2024).** *Building pangenome graphs (PGGB).* Nature Methods 21:2008–2012.
