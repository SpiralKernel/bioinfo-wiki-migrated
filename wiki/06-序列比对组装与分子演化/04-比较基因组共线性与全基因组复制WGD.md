---
title: "04. 比较基因组共线性与全基因组复制 WGD"
topic: "06-序列比对组装与分子演化"
order: 4
depth: "共线性块检测、WGD 年代算例与饱和界限"
prerequisites: ["01. 双序列与多序列比对及远缘同源检索", "03. 重复序列屏蔽与基因结构从头注释"]
updated: "2026-12-16"
---

# 04. 比较基因组共线性与全基因组复制 `WGD`

> **本篇定位**：完成两个物种高质量组装与注释后，怎么从“基因顺序点图（Dotplot）”一眼看出历史上发生过几次全基因组加倍（`WGD`）、大染色体融合裂变或大片段倒位？又怎么用同义替换率 `Ks` 分布把这场亿万年前的加倍事件推算出大致年代？本篇打通 **全基因组比对（含 `AnchorWave` 破局高重复植物/鱼类）$\to$ 共线性区块识别（`MCScanX / JCVI`）$\to$ `Ks` 年代测算及饱和失真陷阱**全流程。
> **读完你将能**：① 从共线性比例（`1:1`、`1:2` 候选、`2:4`）与 Dotplot 纹理精确辨别倒位、易位、染色体融合及多轮 `WGD` 候选；② 理解 **`MCScanX` / `JCVI`** 如何靠基因共线性链接压低基因家族串联冗余噪声，以及全基因组比对器 **`minimap2 / MUMmer / AnchorWave`** 在多倍体与高重复 TE 区间的适用边界；③ 手算共享同义速率假设下 $T = K_s / (2r)$（`Ks=0.60, r=1e-8/yr => 30.0 Mya`；异速时 $T=K_s/(r_1+r_2)$）与 **Jukes–Cantor 饱和曲率**（当 $p \to 0.75$ 时 `JC69` 对数发散至无穷，而多模型在 `Ks > 1.5–2.0` 经验警戒区往往失去可靠定年分辨力），区分倾向保留的 **`Ohnolog`** 与 **`Tandem`** 串联重复命运。

---

## 1. 全基因组比对、共线性区块（Synteny）与重排识别

判断两段染色体是不是同一起源，“不能只看两个基因长得像，更要看它们**左右邻居的排兵布阵顺序是不是一起保住了**”——这就是**共线性（Collinearity / Synteny）**（详参 [基因组共线性 MCScanX 与 AnchorWave](../关键词库/序列与演化/基因组共线性MCScanX与AnchorWave.md)）：

1. **核酸级全基因组比对 vs 基因顺序共线性**：
   * **核酸序列直比（`minimap2 -x asm5/asm10/asm20` 或 `MUMmer nucmer`）**：按 `minimap2` 预设分歧与对齐特征适配**极近缘或同物种内对比**（注意 `asm5/10/20` 并不承诺能拉通全基因组均超该比例的远缘物种）；一旦跨到科/目以上跨度（如“鸡 vs 斑马雀”或“水稻 vs 玉米”），非编码内含子早已面目全非，且植物海量嵌套 TE 会把核酸比对切得七零八落！
   * **全基因组编码区锚定比对破局工具 `AnchorWave`**：按 `gff2seq` $\to$ 剪接锚定比对回参考与查询 $\to$ `proali`（可通过 `-R/-Q` 指定参考/查询各自允许的最大比对覆盖深度，并输出 MAF），用全长 CDS 锚定再在基因间做 Wavefront 局部精准对齐——专治传统 `nucmer / minimap2` 在高重复作物/鱼类里丢掉一半共线区的问题！
   * **蛋白基因顺序共线性（`MCScanX` / `JCVI MCScan`）**：先以蛋白比对找同源基因对，再沿各自染色体上的基因序号（Index order）跑动态规划最长共线链——能横跨上亿年演化精准拉出清晰共线区块。
2. **Dotplot 点图上的四大结构指纹**：
   * **主对角单调直线（1:1）**：染色体保持保守共线；
   * **局部斜率反号（斜率符号反转与侧翼连续）**：**染色体倒位（Inversion）**；跨越不同染色体分界的成对跳块则指向**易位（Translocation）**；
   * **同横行对应两条清晰纵列平行线（`1:2` 共线性深度比）**：提示目标谱系分离后发生 **`WGD` 的重要候选信号**（须同步核查全基因组跨多染色体的 `1:2` 分布、外群极化，并排除未去冗余单倍型造成的伪 `1:2`！）；
   * **同一物种一条染色体上某基因簇纵横交替出现一条小稠密对角短簇**：**局部串联复制阵列（Tandem Array）**。

![共线性 Dotplot 结构重排与 1:2 WGD 比值指纹图](assets/06-04-synteny-dotplot-and-rearrangements.svg)

---

## 2. `Ks` 峰定位 `WGD` 年代、饱和曲率（$p \to 0.75$）与复制基因命运

### 2.1 用同义替换率 `Ks` 为 `WGD` 定年：算例与饱和死亡线

由于编码区同义替换不改变氨基酸序列，在近似中性漂变下随时间均匀累积，于是常计算共线性旁系同源对（Ohnologs）间的 **`Ks`** 分布并拟出直方图峰（详参 [全基因组复制 WGD 与 Ks 饱和失真](../关键词库/序列与演化/全基因组复制WGD与Ks饱和失真.md)）：
* **年代推算公式（假定两副本共享恒定同义速率 $r$，故双向独立累积分母为 `2r`；若速率不同须用 $T = K_s/(r_1+r_2)$）**：
  $$T = \frac{K_s}{2r}.$$
  例如测得某个独立共线 `Ks` 主峰位置在 **$K_s = 0.60$**，已知该物种谱系平均中性同义替换率 $r = 1.0 \times 10^{-8}\; \text{substitutions/site/year}$：
  $$T = \frac{0.60}{2 \times 1.0 \times 10^{-8}} = 3.0 \times 10^{7}\text{ yr} = \mathbf{30.0\text{ Mya}}!$$
* **为什么高 `Ks`（经验警戒线常在 `1.5–2.0` 附近）往往失去可靠定年分辨力？**
  观察最基础的 Jukes–Cantor 核苷酸多重命中校正公式 $d = -\frac{3}{4}\ln\!\left(1 - \frac{4}{3}p\right)$：当真实演化时间极久远、位点经历来回多次反复突变时，表观观测差异比例 $p$ 渐近撞向 `0.75`：
  * $p = 0.10 \implies d = \mathbf{0.1073}$；
  * $p = 0.30 \implies d = \mathbf{0.3831}$；
  * $p = 0.50 \implies d = \mathbf{0.8240}$；
  * $p = 0.70 \implies d = \mathbf{2.0310}$；
  * 当 $p \to 0.75^-$ 时 `JC69` 对数发散至无穷，$p \ge 0.75$ 时模型不再产生实值解！虽然具体密码子模型（如 `YN00` / ML）并非在严格同一固定值截断，**但在常见经验警戒区间 `Ks = 1.5–2.0` 以上（并非 `Ks ≤ 2` 即绝对保真），方差急剧放大且部分软件对上限的截断/收敛上限（如常见 `2` 或 `5`）及过滤规则可能制造出虚假“堆峰”**，因此古近/极古老峰必须联合跨基因组共线深度而非仅凭 `Ks` 直方图定年！

### 2.2 两种主要基因复制产物的分化保留倾向：`Ohnolog` vs `Tandem`

不同复制机制往往伴随统计上显著不同的保留倾向（可由 `MCScanX duplicate_gene_classifier` 分类统计，详参 [基因复制命运 Ohnolog 与串联重复](../关键词库/序列与演化/基因复制命运Ohnolog与串联重复.md)）：
* **`WGD / Ohnolog`（全基因组加倍伴生副本）**：成对分布在两段大共线区上，**常符合“基因剂量平衡假说（Gene Dosage Balance）”预期**——涉及蛋白复合体亚基、激酶信号核、核心转录因子在加倍后若单边丢失容易破坏化学计量比并可能降低适合度甚至致死，因此更倾向成对保留；
* **`Tandem`（串联局部复制）**：紧挨在同一染色体相邻基因座上（常由不等交换制造），较少受整套蛋白复合体化学计量平衡的同步束缚，常高频富集于**免疫受体（`MHC / NLR`）、细胞色素 `P450` 解毒酶、嗅觉受体与次生代谢路径**，快速扩增并伴随亚功能化、新功能化或假基因化！

![WGD Ks 峰拟合、Jukes-Cantor 饱和失真曲率及 Ohnolog vs Tandem 分化图](assets/06-04-ks-distribution-wgd-and-saturation.svg)
![Ohnolog 剂量平衡保留与 Tandem 局部抗逆扩增进化命运图](assets/06-04-gene-duplication-ohnolog-vs-tandem.svg)

---

## 3. 实战工作流模板：`JCVI / MCScanX` 共线性与 `wgd` / `KaKs_Calculator` 算 `Ks`

```bash
# --- 模块 A：JCVI (Python MCScan) 规范 GFF3->BED、共线检索与 Dotplot 绘图 ---
# 1. 从两物种最长代表本 GFF3 提取规范 .bed（第 4 列 ID 务必与 FASTA 一致；默认检索 spA.cds / spB.cds，如传蛋白须加 --dbtype=prot！）
python -m jcvi.formats.gff bed --type=mRNA --key=ID spA.longest.gff3 -o spA.bed
python -m jcvi.formats.gff bed --type=mRNA --key=ID spB.longest.gff3 -o spB.bed
# 若 ID 带后缀遭默认修剪导致失配，需检查命名或传 --no_strip_names

# 2. 检索两物种间共线区块（默认 LAST 后端；--cscore=.99/.70 筛选相对比对分数门槛而非直接限定 1:2 深度，确认比例须用 --full --quota 或独立深度统计）
python -m jcvi.compara.catalog ortholog spA spB --cscore=.70
python -m jcvi.graphics.dotplot spA.spB.anchors --outfile dotplot_spA_spB.pdf

# 如需同时完成基因组内共线分析与基因复制起源分类（WGD / Tandem / Proximal / Dispersed），可用 MCScanX：
# 准备合并共用的 spA.gff（4 列简化格式）与 12 列 spA.blast（确保 ID 严格一致）：
# MCScanX spA && duplicate_gene_classifier spA

# --- 模块 B：用 wgd v2 在同一物种共线性旁系锚点内算 Ks（切忌直接把跨物种 spA.spB.anchors 当成 spA 内 WGD 锚点！）---
# 1. wgd v2 序列聚类与全旁系 Ks 估算（输出目录中的实际 .tsv 家族表名以该版本实测生成为准）
wgd dmd spA.cds.fa -o wgd_dmd
wgd ksd wgd_dmd/spA.tsv spA.cds.fa -o wgd_ksd

# 2. 随后须获取同一物种（spA 自身）的基因组内共线旁系锚点（anchors）并按成对 ID 与 Ks 表连接，或调用 wgd viz -d ... -ap ... 仅绘制/拟合共线 Ks！
# 提醒：观察与拟合 WGD 峰时须审慎界定饱和临界与软件截断边界，通常将精密定年重点放在经验有效区间（如 Ks <= 1.5–2.0）内！
```

---

## 4. 配套关键词与参考文献

### 本篇关联关键词卡片
* **比较基因组与复制（本篇新增）**：[基因组共线性 MCScanX 与 AnchorWave](../关键词库/序列与演化/基因组共线性MCScanX与AnchorWave.md) · [全基因组复制 WGD 与 Ks 饱和失真](../关键词库/序列与演化/全基因组复制WGD与Ks饱和失真.md) · [基因复制命运 Ohnolog 与串联重复](../关键词库/序列与演化/基因复制命运Ohnolog与串联重复.md)
* **前序衔接**：[直系同源 Ortholog 与旁系同源 Paralog](../关键词库/序列与演化/直系同源Ortholog与旁系同源Paralog.md) · [基因组坐标与 GFF3/GTF](../关键词库/格式与质控/基因组坐标与GFF3_GTF.md)

### 参考文献
1. **Wang Y, Tang H, DeBarry JD, et al. (2012).** *MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity.* Nucleic Acids Research 40(7):e49.
2. **Song B, Marco-Sola S, Moreto M, et al. (2022).** *AnchorWave: sensitive alignment of genomes with high sequence diversity, extensive structural polymorphism, and whole-genome duplication.* PNAS 119(1):e2113075119.
3. **Chen H, Zwaenepoel A, Van de Peer Y (2024).** *wgd v2: a suite of tools to uncover and date ancient polyploidy and whole-genome duplication.* Bioinformatics 40(5):btae272.
4. **Conant GC, Wolfe KH (2008).** *Turning a hobby into a job: how duplicated genes find new functions.* Nature Reviews Genetics 9:938–950.
