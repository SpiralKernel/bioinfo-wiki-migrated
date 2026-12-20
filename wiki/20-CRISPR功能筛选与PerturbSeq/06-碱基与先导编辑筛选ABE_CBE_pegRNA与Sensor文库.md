---
title: "碱基与先导编辑筛选：ABE / CBE、pegRNA 与 Sensor 文库"
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# `06｜碱基与先导编辑筛选`：`ABE / CBE`、`pegRNA` 与 `Sensor` 文库

> **本篇定位**：传统的 `SpCas9-KO` 大刀阔斧砍出双链断裂把整个蛋白连根拔起，根本无法细腻研究“某个癌蛋白激酶活化域上特定 1 颗点突变是功能增强（GOF）还是功能分离（SOF）”，更躲不开前面提到的高拷贝 `CNV` 毒性坑。**单碱基编辑（Base Editing, `CBE / ABE`）** 与 **先导编辑（Prime Editing, `PE`）** 的高通量混合筛选直接原地改写基因组单字母。但同时带来生信领域最狡猾的两个工程陷阱：**“旁观者突变（Bystander Edits）”到底算谁改变了细胞？** 以及 **“一条 `pegRNA` 失效是因为蛋白本身无害，还是这根向导根本就没切进细胞 DNA 里？”**

---

## 一、`CBE` 与 `ABE` 混合筛选：活性编辑窗与旁观者突变归因（图 20-06-1）

![碱基编辑筛选机制与旁观者泥潭：CBE与ABE各自限定于protospacer第4-8位狭窗编辑并带来邻近同碱基旁观突变的复合多态惩罚](assets/20-06-base-editing-abe-cbe-activity-window-bystander.svg)

1. **无 `DSB` 精准原位氨基酸筛查里程碑（Hanna et al., *Cell* 2021；Cuella-Martin et al., *Cell* 2021）**
   * **胞嘧啶碱基编辑器 (`CBE`, `C·G → T·A`)** 与 **腺嘌呤碱基编辑器 (`ABE`, `A·T → G·C`)** 将脱氨酶融合在仅切单链的缺口酶 `nCas9 (D10A)` 上：几乎消除 `DSB` 复制毒性和大段染色体删失，允许在大范围肿瘤细胞直接做全基因密集平铺突变（Tiling Screen）筛选出耐药突变（Gain-of-Function）以及 **功能分离（Separation-of-Function, SOF）** 关键残基（如把 `53BP1` 一条交互接口敲死而不损伤其余域）。
   * 若结合 `PAM-relaxed` 工程变体（如 `SpCas9-NG` 或 `SpRY`），可把本被限制在 `NGG` 的可编辑密码子覆盖度提升至外显子约 `60%–80%`。
2. **生信注释最大雷区：编辑窗（Activity Window `4–8 nt`）与旁观者关联突变**
   * 在距离 `PAM` 最远的第 1 位算起，常规编辑器的高活性窗口主要集中在 **第 `4–8 nt` 处（宽窗可延至 `3–9 nt`）**：如果这段短短 5 个碱基框里除了你瞄准的那个目标碱基外恰好旁边还有另一颗同类型 `C` 或 `A`，它们几乎总被顺带着一并改掉——这就是 **旁观者突变（Bystander Edits）**！
   * **严正警告**：生信注释表里绝不能想当然写死“此条 `sgRNA` 等价突变 `p.R175H`”——只要窗内存在其他非同义旁观 `C/A`，它的真实表现很可能是同源旁观残基顺带的错义或提前截短引入的无义移码假信号！必须按所有共窗可能编辑结果列出 **全组合注解（Ambiguous / Multi-codon Annotation）**，并专门用无偏阴性位点（如制造“剪接破坏/同义替换”作为阳性与阴性基准组）。

---

## 二、先导编辑（`Prime Editing`）高通量 `pegRNA` 文库设计与结构（图 20-06-2）

![先导编辑pegRNA双锚定架构：结合20 nt spacer识别端与含PBS引物结合位点及RTT逆转录模板的双尾臂，实现全部12类转换及精准插删](assets/20-06-prime-editing-pegrna-pbs-rtt-sensor.svg)

* **突破碱基互换天花板（`12` 种全方向单碱基替换 + 精确小片段增删）**
  * 碱基编辑器仅覆盖转换突变（Transitions：`C↔T, A↔G`），遇上像 `KRAS G12C (G→T)`、`BRAF V600E (T→A)` 这种临床核心 **颠换突变（Transversions）** 束手无策；**先导编辑 (`PE2 / PE3 / PEmax`)** 用融合逆转录酶的 `nCas9 (H840A)` 直接拿着自带模板改写基因组。
  * 一根合格高产 **`pegRNA`** 由三大模块严丝合缝组装：
    1. 5′ 端常规 **20 nt 引导序列（Spacer）**；
    2. `Cas9` 支架发卡后拖出 3′ 延伸尾部；
    3. 3′ 尾部含 **逆转录模板 (`RTT`, Reverse Transcription Template, 常约 `10–20 nt`)** 编码带所需突变的拷贝 + 最末端的 **引物结合位点 (`PBS`, Primer Binding Site, 常约 `10–15 nt`)**，回搭裸露靶链触发逆转录，并务必尽可能加入破坏 `PAM` 或核心区的 **“沉默同义屏蔽突变（Silent PAM-blocking Mutation）”** 防范二次重切或 `MMR` 错配修复擦回野生型！
* **生信合成与质控瓶颈**：由于 `pegRNA` 引物加长至 `~130–160 nt` 且尾部高互补极易成发卡降解，高通量 `pegRNA` 筛选必须核查 **3′ 端降解截断错配率（`Scaffold + RTT/PBS` 全长完整比）**，并常用 `PRIDICT / DeepPE` 筛选高活性序列构造。

---

## 三、`cis Sensor` 传感器文库：用同一条质粒里的真实靶子矫正失效偏倚（图 20-06-3）

![顺式传感器Sensor文库原理与效率加权：在慢病毒载体中让每条sgRNA/pegRNA紧挨一个复制过来的内源真实靶序列框，通过双端同时测序直接读出每条向导真实编辑效率及副产物谱](assets/20-06-cis-sensor-empirical-efficiency-qc.svg)

1. **为什么常规 `CBE/ABE/PE` 筛选一旦报“无显性生长变化（No Phenotype）”极其不可信？**
   * 在全基因组敲除库里大多切得比较干净，但碱基与先导编辑不同条导引的编辑转化效率可以从 **`0.5%` 到 `85%`** 天差地别！如果你测试了 3,000 个临床 `VUS` 位点后有 2,000 个在细胞池里毫无波动，是这些变异全无毒无害，还是这 2,000 根 `pegRNA` 在细胞里压根就没把基因改成功（False Negative）？
2. **破局神设计：顺式自测传感器文库（`In-cis Sensor Library` —如 Gould, Gould/Sanchez-Rivera 等团队实证框架）**
   * 在合成每一根 `sgRNA` 或 `pegRNA` 的同一个慢病毒质粒上，紧挨着它下游顺式（*in cis*）人为塞进一小段 **长约 `40–60 bp` 的对应真实内源靶位点 DNA 副本（Cognate Target Sensor）**！
   * 随着编辑酶在细胞体内干活，它既去切染色体上的真基因，也会高相关地同时去改写每个细胞各自质粒上的这片微型“哨兵拷贝”；收细胞测序时一炮双响（Reads 同时覆盖上游向导身份 ID + 下游传感器真实 DNA 结果序列）：
     * 直接获得**每一根向导实测精确编辑效率 `%Editing`** 与 **旁观者/副产物分布比例（如真实精确突变占 `62%`、旁观串联占 `18%`、未动 `20%`）**！
     * 在生信下游过滤时：凡传感器实测编辑率低于基线阈值（例如 `< 10%`）的向导果断列为“未有效递送不作阴性判定（Undetermined）”，同时可直截了当做效率加权回归，把临床变异筛选敏感度拉高数个量级！

---

## 四、数学对比：为什么 `In-cis Sensor` 效率加权统计显著拉高灵敏度？

假定临床真实致病位点在理想 100% 编辑率下引起的适应度真实下降为 $\beta_{\text{true}} = -2.0$，若某根向导实测只在细胞中达成了较低编辑转化率 $\eta_g = 12\%$（剩余 `88%` 细胞保持纯野生型 `WT` 未变），那么实际筛选培养池里观测量到的混合表观折算信号将被严重稀释：
$$\Delta_{\text{observed}} \approx \ln\left((1 - \eta_g) \cdot 1 + \eta_g \cdot 2^{\beta_{\text{true}}}\right) / \ln 2 = \log_2(0.88 + 0.12 \times 0.25) = \log_2(0.91) \approx \mathbf{-0.136}$$
在常规测序方差约 $\pm 0.15$ 的波动里，这枚实打实致命的致病变体极容易直接淹没在噪声之中变成假阴性！而当引入 **`In-cis Sensor`** 实测出精确比例 $\hat{\eta}_g = 0.12$ 与副产物杂质比 $\hat{\gamma}_g$ 后，下游检验首先果断把 $\hat{\eta}_g < 5\%–10\%$ 的哑弹屏蔽标记为 **`Undetermined`**，同时对中等活跃位点按 $\hat{\eta}_g$ 拟合斜率加权混合似然回归，瞬间恢复真实检验效力！

---

## 五、实战代码框架：碱基编辑旁观者全组合注释与 `Sensor` 双端实测清洗流程

```python
# 1. 碱基编辑筛选旁观者全组合审计骨架（禁止单点盲目归因！）
def annotate_base_editor_window(protospacer_20nt, editor="CBE", win=(4, 8)):
    """列出 4-8 nt 编辑窗内所有可发生脱氨的同碱基位置，提示潜在多位置复合编辑与早停污染。"""
    target_base = "C" if editor == "CBE" else "A"
    sub_base = "T" if editor == "CBE" else "G"
    editable_pos = [pos for pos in range(win[0], win[1] + 1) if protospacer_20nt[pos - 1] == target_base]
    return {
        "editable_positions": editable_pos,
        "bystander_risk": len(editable_pos) > 1,
        "warning": f"Ambiguous window ({len(editable_pos)} {target_base}->{sub_base} sites); check bystander Stop-gained!"
                   if len(editable_pos) > 1 else "Clean single-base target in window"
    }

# 2. Sensor 文库双端测序解算每条 sgRNA / pegRNA 的精确效率与副产物比例
# CRISPResso2 命令示例：批量针对顺式传感器参考框提取高精度等位基因编辑占比
# CRISPRessoBatch --batch_settings sensor_batch_info.tsv --skip_failed -n_processes 16
```

---

## 六、精准单碱基与先导编辑筛选踩坑自查表

| 常见筛选失效与失真症状 | 底层机制元凶 | 修正方法 |
|---|---|---|
| **某个碱基编辑筛选的“致死位点”回做点突变后竟然完全正常存活** | 真实杀伤是由 **`4–8 nt`** 窗口里邻近 **旁观者 `C`** 顺带变成无义终止密码子或剪接位点导致的假阳性 | 立刻回查 `All Window Edit Outcomes` 并做单独克隆验证；切忌盲信单位置标定 |
| **所有 `pegRNA` 文库总体编辑效率均跌破 `< 2%` 全盘哑火** | `oligo` 合成阶段 `3'` 端（含核心 `PBS`）发生严重截断缺失，或被细胞错配修复 **`MMR`** 全部洗回原状 | 测序查质粒库全长完整率；切入 **`epegRNA`（`evopreQ1` 护尾）**，植入沉默 `PAM` 屏蔽突变及加 **`PEmax + MLH1dn`** |
| **传感器显示某条向导编辑率 `70%`，但染色体位点功能验证依旧无效** | 质粒传感器位于开放染色质活跃表达区，而对应内源染色体靶区恰好处于高度致密异染色质闭锁区 | 对高度关注的核心高优阴性候选结合内源位点小批量 `Amplicon-seq` 复核 |

---

## 关联关键词卡

* [单碱基编辑筛选CBE_ABE编辑窗与旁观者突变解析](../关键词库/CRISPR功能筛选与扰动/单碱基编辑筛选CBE_ABE编辑窗与旁观者突变解析.md)
* [先导编辑pegRNA设计PBS_RTT与高效筛查策略](../关键词库/CRISPR功能筛选与扰动/先导编辑pegRNA设计PBS_RTT与高效筛查策略.md)
* [顺式靶向传感器Sensor文库与实测编辑效率矫正](../关键词库/CRISPR功能筛选与扰动/顺式靶向传感器Sensor文库与实测编辑效率矫正.md)
