#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 20 Chapters 01–02."""

from argparse import ArgumentParser
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_spatial_g12 import audit, smart_card
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, SVG as StructSVG, axes, center, key, pair,
)

OUT = ROOT / '20-CRISPR功能筛选与PerturbSeq/assets'


class CrisprSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def ko_vs_i_a():
    s = CrisprSVG('20-01-crispr-ko-vs-crispri-crispra-mechanisms.svg',
                  'CRISPR-KO vs CRISPRi vs CRISPRa 分子机制与靶点定位窗口差异',
                  'CRISPR-KO切出DSB不可逆移码但受CNV毒性干扰；CRISPRi闭锁TSS -50~+300 bp；CRISPRa激活TSS -400~-50 bp沉默基因', 920)
    pair(s, 678,
         ('CRISPR-KO (SpCas9)：不可逆移码灭活但切双链 DSB', '编码区前 5–65% 稳健敲除，但高拷贝区诱发毒性、对 lncRNA 无能为力'),
         ('CRISPRi / CRISPRa (dCas9)：零断链调控非编码与双向启动子', '可逆改变染色质开放度或强招 Pol II，极度依赖精准 TSS 定位！'))

    smart_card(s, 78, 266, 678, 286, SKY, '三大模式核心靶区与基因组转录起始位点 (TSS) 物理坐标映射', (), BLUE)
    for y0, w, fill, col, title, desc in [
        (332, 616, ROSE, CORAL, 'CRISPR-KO (外显子前 5%–65%)', '切出 DSB + NHEJ 移码；约 1/3 产生 In-frame 逃逸；避开末外显子'),
        (402, 616, SKY, BLUE, 'CRISPRi (dCas9-KRAB: TSS -50 ~ +300 bp)', '主峰 +25~+100 bp 沉积 H3K9me3；lncRNA/增强子必选，零 DSB 假阳'),
        (472, 616, MINT, TEAL, 'CRISPRa (dCas9-VP64/VPR: TSS -400 ~ -50 bp)', '启动子开放区招募 Pol II 解锁沉睡与冗余基因（Gain-of-Function）'),
    ]:
        s.rect(108, y0, w, 54, fill, r=7, stroke=col, stroke_width=2)
        s.text(124, y0 + 23, title, 12, col, weight=700)
        s.text(124, y0 + 44, desc, 11, INK)

    smart_card(s, 78, 572, 678, 224, SAND, '双向启动子（Bidirectional Promoters < 1 kb）误伤警告',
               ('• 人基因组约 10% 基因共享双向间隔 < 1 kb 的共轭启动子；',
                '• CRISPRi 沉积长达 ~1 kb 的 H3K9me3 异染色质团常连累背靠背相邻基因一起被',
                '  压低表达，须结合靶标方向与单独克隆回补验证因果归属！'), GOLD_INK)

    smart_card(s, 842, 266, 678, 252, MINT, '非编码元件（lncRNA 与增强子）筛选技术选型',
               ('• lncRNA 缺乏开放阅读框：SpCas9 哪怕切出 4 bp 缺失也通常打不断完整结构，',
                '  若用配对双 sgRNA 切整条染色体片段效率极低又引入双倍 DSB 细胞凋亡；',
                '• 故研究非编码调控或极度重排扩增癌系时：dCas9-KRAB CRISPRi 是物理金标！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '替代启动子（Alternative TSS）盲区陷阱',
               ('• 许多基因拥有多套组织特异 TSS；设计 CRISPRi 文库时须参考本细胞系 CAGE/ATAC',
                '  或全长 RNA-seq 确定真实活跃主 TSS，切勿把 sgRNA 布在休眠上游远端启动子上！'), MUTED)

    s.foot('Gilbert et al., Cell 2014 (CRISPRi TSS -50..+300 bp & CRISPRa -400..-50 bp); H3K9me3 spreads ~1 kb.')
    return s.save(dict(
        crispri_tss_bp=[-50, 300],
        crispra_tss_bp=[-400, -50],
        ko_exon_pct=[5, 65],
    ))


def coverage_gini_qc():
    s = CrisprSVG('20-01-library-coverage-500x-gini-qc.svg',
                  '混合文库转导铁律：MOI ≤ 0.3、全程 300–500× 覆盖与质粒 Gini < 0.1–0.2',
                  '高 MOI 导致超 40% 感染细胞混拿多条无关 sgRNA；从转染传代到 gDNA PCR 任一节点覆盖低于 300-500x 都会拉大 Gini 并裂出随机零值假峰', 920)
    pair(s, 678,
         ('MOI = 0.3 泊松安全线 vs MOI = 1.0 多重混合灾难', 'MOI 0.3 仅 ~3.7% 总细胞多染；MOI 1.0 超 41.8% 阳性细胞带 ≥2 条混淆向导'),
         ('全程 300–500× 代表度与 T0 Gini < 0.1–0.2 均匀基线', '8万文库每步至少维持 4千万细胞及 160-240 μg gDNA 投入扩增！'))

    smart_card(s, 78, 266, 678, 286, ROSE, '泊松转导分布（MOI=0.3 vs MOI=1.0）：阳性感染细胞内的多发污染比例', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0, 25, 55], 2.5, 62, '慢病毒 MOI 设定比较', '阳性群双染及以上占比 %', xmin=0)
    for x0, val, fill, lbl in [(0.7, 14, TEAL, 'MOI=0.3: ~14% (总3.7%)'), (1.7, 41.8, CORAL, 'MOI=1.0: 41.8% 严重混乱!')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, '为什么不能在抽提 gDNA 做 PCR 时“省样品只取几微克”？',
               ('• 1 个人类二倍体细胞约含 6.6 pg DNA → 1,000,000 细胞约 6.6 μg gDNA；',
                '• 覆盖 80,000 条文库 500× 需 4×10^7 细胞，即整整 **160–240 μg gDNA** 全投入建库！',
                '• 只拿 5 μg 扩增相当于瞬间把覆盖率砍到 10×，随机零掉失与 PCR 假飙峰值直冲云霄！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '质粒库与 T0 早期基线四大硬性均匀度 QC 线',
               ('• 覆盖倍率（Representation）：最低 **≥ 300–500×** 每条 sgRNA 全程零妥协；',
                '• 基尼系数（Gini Index）：**Gini < 0.1–0.2**（理想质粒 < 0.12，高则说明扩大失衡）；',
                '• 丢包率（Zero-count sgRNAs）：**< 0.5%–1%**；',
                '• 90th / 10th 百分位比值：**≤ 4–6 倍** 方能进入高置信筛选。'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '阳性选择 vs 阴性枯竭筛选对覆盖度容忍度差',
               ('• 极少数抗药生存的阳性富集筛选哪怕传代微紧也偶能抓出头部超级耐药基因；',
                '• 但寻找敲除后下降 30%–50% 的“增敏/致死枯竭”位点，必须严守 ≥ 500× 防噪声淹没！'), MUTED)

    s.foot('Poison P(k) multi-infection rate & 300-500x bottleneck rule across transduction, passage, and gDNA PCR.')
    return s.save(dict(
        safe_moi=0.3,
        coverage_range_x=[300, 500],
        gini_max=[0.1, 0.2],
        gdna_ug_for_80k=[160, 240],
    ))


def azimuth_vs_cfd():
    s = CrisprSVG('20-01-ontarget-azimuth-vs-offtarget-cfd.svg',
                  'sgRNA 打分设计原则：Azimuth 在靶活性、CFD 错配惩罚与 4–6 条冗余投票',
                  '切忌因 U6 启动子遇到 TTTT 提前终止；Azimuth/Rule Set 2-3 优化碱基位置与 GC 平衡，CFD 在 8-12 nt Seed 区严惩错配，每基因需 4-6 条互证', 920)
    pair(s, 678,
         ('在靶高效（Azimuth）与避开 Pol III 终止符 TTTT', '紧邻 PAM -1 位喜 G 忌 C；GC 卡 35-75%；禁用连续 4 个 TTTT！'),
         ('CFD 脱靶打分严控核心 Seed 区 + 4–6 条冗余 sgRNA 投票', '宁删外显子 CFD > 0.2 危险位点，配合 500-1000 NTC 对照定基线'))

    smart_card(s, 78, 266, 678, 286, MINT, '合格 20-nt sgRNA 关键结构划分（5′ PAM 远端 → 3′ PAM NGG）', (), TEAL)
    for x0, w, fill, col, t1, t2 in [
        (106, 178, PALE, MUTED, 'PAM 远端 (1–8 nt)', 'Cas9 较容忍错配'),
        (292, 232, SKY, BLUE, '核心 Seed 区 (8–12 nt + 近PAM)', 'CFD 极严惩错配敏感区!'),
        (532, 188, SAND, GOLD_INK, '-1位 + PAM (NGG)', '-1位最偏爱 G；禁连 TTTT!'),
    ]:
        s.rect(x0, 344, w, 66, fill, r=7, stroke=col, stroke_width=2)
        center(s, x0 + w / 2, 372, t1, 12, col, 700)
        center(s, x0 + w / 2, 394, t2, 11, INK)
    s.text(106, 456, '• 若含连续四个胸腺嘧啶 TTTT，U6 Pol III 聚合酶半路当成终止信号提前脱落，该向导直接零活性！', 12, CORAL, weight=700)
    s.text(106, 496, '• 每个靶基因标准设计 4–6 条位置各异的独立 sgRNA（Rule Set 2 / 3 Top-ranked），避免全靠单孤儿线！', 12, INK)

    smart_card(s, 78, 572, 678, 224, ROSE, '为什么不能只靠“总错配 ≤ 3 个碱基”一刀切判断脱靶？',
               ('• 1 条位于最远 5′ 端第 1/2 位 2-bp 错配的 sgRNA 在细胞内照样几乎 0% 脱靶切割；',
                '• 反之近 PAM 第 18 位含 rG:dT 摆动错配或配 NAG 非典型 PAM 可能保留极高脱靶！',
                '• Doench CFD 经验矩阵精准拟合位置+碱基身份替换惩罚，剔除编基因外显子 CFD > 0.2。'), CORAL)

    smart_card(s, 842, 266, 678, 252, SKY, '阴性对照池的必要配置：NTC vs Intergenic Cutting Controls',
               ('• 典型基因组文库须配置 500–1,000 条 **Non-targeting Controls (NTC)**（全库不匹配）；',
                '• 但仅放 NTC 有缺陷！NTC 根本不造成任何 DNA 切断损伤；还必须掺入 **安全港或基因间区',
                '  切割对照 (Intergenic Cutting Controls)**，用以刻画正常 2-copy DSB 修复自身的基线延迟！'), BLUE)

    smart_card(s, 842, 538, 678, 258, PALE, '新基因名别名与外显子注释同步清理',
               ('• 避免在多个常用人源文库里混用已过时 HUGO 符号导致基因合并漏位；建议按 Ensembl ID 归核！'), MUTED)

    s.foot('Doench et al., Nat Biotechnol 2016 (Rule Set 2 / Azimuth & CFD score); 4-6 sgRNAs/gene + NTC/cutting controls.')
    return s.save(dict(
        sgrnas_per_gene=[4, 6],
        cfd_threshold=0.2,
        pol3_terminator='TTTT',
        ntc_count=[500, 1000],
    ))


def mageck_rra():
    s = CrisprSVG('20-02-mageck-rra-negative-binomial-dispersion.svg',
                  'MAGeCK（Li et al., Genome Biol 2014）：中位数归一、NB平滑方差与 α-RRA 排序',
                  '正向药物筛选少见耐药超级峰会扯垮总RPM归一；MAGeCK借中位数比例缩放、负二项均值方差平滑与α-RRA(p<=0.25截断)防止单条脱靶假高排名', 920)
    pair(s, 678,
         ('为何不能用简单 Total-sum RPM 标准化阳性药筛文库？', '极少 3 个耐药克隆占领 70% 总深度，会把所有中性基因人为拉塌成假枯竭！'),
         ('MAGeCK α-RRA（Li 2014）：平滑负二项检验 + 一致性截断投票', '仅前 α (p≤0.25) 显著向导参与投票，单个奇葩脱靶向导独飞绝不放过！'))

    smart_card(s, 78, 266, 678, 252, SKY, 'MAGeCK 标准流水线三大核心算法步骤（Genome Biol 2014）',
               ('1. 中位数比例缩放（Median Ratio Normalization，与 DESeq 同源，抗少数超高富集峰扭曲）；',
                '2. 负二项均值–方差平滑回归：全库共借信息 $\\log(\\sigma^2)$ vs $\\log(\\mu)$ 估算各向导离散度与 $p$ 值；',
                '3. $\\alpha$-RRA（Modified Robust Rank Aggregation）：对全库各向导按 $p$ 值排名并设阈值 $\\alpha$（仅',
                '   保留显著 $p \\le 0.25$ 截断内向导计算位置富集分 $\\rho$）置换定基因级 FDR。'), BLUE)

    smart_card(s, 78, 538, 678, 258, ROSE, 'α-RRA 是如何封杀“单条超级离群假阳性 sgRNA”的？',
               ('• 设想某废基因 `Gene_Fake` 的 4 条 sgRNA 分别排在第 `1`、`35,000`、`42,000`、`60,000` 名；',
                '• 若只凭均值 log2FC 会被第 1 名脱靶爆款拖入前排；而 α-RRA 计算全部合格位点聚集概率',
                '  时发现只有孤孤单单 1 条过了截断线，剩余 3 条沉底，其置换汇总 `FDR` 立刻跌出显著区！'), CORAL)

    smart_card(s, 842, 266, 678, 286, MINT, '两类真伪靶点的 4 条独立 sgRNA 排名分布对比（总库 80,000 条）', (), TEAL)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 45, 95], 2.5, 108, '基因内部多向导一致性测试', '进前 10% 显著窗 sgRNA 比例 %', xmin=0)
    for x0, val, fill, lbl in [(0.7, 75, TEAL, '真靶点 Gene_True (3/4 一致!)'), (1.7, 25, CORAL, '脱靶伪阳 Gene_Fake (仅1/4孤线)')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 842, 572, 678, 224, SAND, '实操调参经验提醒',
               ('• 当阳性筛选存活极严苛导致全库大半向导消失（Zero-inflated）时，使用 `--norm-method control`',
                '  强制专拿内置 1,000 条 NTC 阴性对照计算缩放因子，精准锁定稳健零尺度！'), GOLD_INK)

    s.foot('Li et al., Genome Biology 2014 (MAGeCK median normalization, NB mean-variance smoothing & alpha-RRA).')
    return s.save(dict(
        mageck_ref='Li et al., Genome Biology 2014',
        norm_methods=['median', 'control'],
        rra_alpha_cutoff=0.25,
    ))


def mageck_mle_vs_bagel2():
    s = CrisprSVG('20-02-mageck-mle-vs-bagel2-bayes-factor.svg',
                  '多条件设计 MAGeCK MLE（Beta分数）vs 致死打分 BAGEL2（Bayes Factor）',
                  'MAGeCK MLE通过负二项GLM分解多时间点交互Beta并借EM过滤钝刀sgRNA；BAGEL2用核心必备CEG2 vs非必备NEG1算Bayes Factor', 920)
    pair(s, 678,
         ('多时间点 / 双基因突变 + 加药交互矩阵：用 MAGeCK MLE', '避免把 T0/T7/T14 切碎硬跑多次 RRA；Beta 直接量化斜率交互与向导效度'),
         ('单看适应度/细胞必死枯竭筛选（Drop-out）：用 BAGEL2', '借助 684 CEG2 与 927 NEG1 核密度模型直接算高纯 Bayes Factor (BF > 5–10)'))

    smart_card(s, 78, 266, 678, 252, SKY, 'MAGeCK MLE（Li et al., 2015）多变量设计矩阵优势',
               ('• 写入截距基线（T0）+ 遗传背景（WT vs Mut）+ 处理交互（DMSO vs Drug）设计矩阵；',
                '• 负二项 GLM 同时估计每基因在对应条件下净选择效应 **Beta (β)**（类比线性模型斜率）；',
                '• **EM 算法隐变量**：同步拟合每条 sgRNA 自身概率效率 $p_i$，自动剥除失效哑弹向导污染！'), BLUE)

    smart_card(s, 78, 538, 678, 258, MINT, 'BAGEL2（Kim & Hart, Genome Med 2021）有监督核心逻辑',
               ('• 在极大规模先验数据积累的基础上定义真必备 **`CEG2` (684)** 与非必备 **`NEG1` (927)**；',
                '• 对待测全样本计算每条 sgRNA 的折叠变化落入 CEG2 vs NEG1 密度分布的概率比，',
                '  集成 **10-fold 交叉验证 + 多重靶点脱靶罚分** 输出直观可比 **`Bayes Factor (BF)`**。'), TEAL)

    smart_card(s, 842, 266, 678, 286, SAND, '三款主流计分引擎场景决策矩阵对比', (), GOLD_INK)
    for y0, fill, col, title, desc in [
        (332, SKY, BLUE, 'MAGeCK RRA (双组直面比较)', '两两比较（处理 vs 对照）；耐药强阳性筛选或单组枯竭；输出极速稳健'),
        (402, MINT, TEAL, 'MAGeCK MLE (纵向与交互设计)', '多时间点 T0→T7→T14 轨迹；或识别“药物仅杀伤 Mut 不杀 WT”合成致死'),
        (472, SAND, GOLD_INK, 'BAGEL2 (Drop-out 致死专精)', '严密量化必需基因清单；自带正负对照基准评估且可无缝结合低假阳门槛'),
    ]:
        s.rect(872, y0, 618, 54, fill, r=7, stroke=col, stroke_width=2)
        s.text(888, y0 + 23, title, 12, col, weight=700)
        s.text(888, y0 + 44, desc, 11, INK)

    smart_card(s, 842, 572, 678, 224, ROSE, '使用 MLE 绝不可踩的低基线噪声陷阱',
               ('• 起始 T0 质粒/早期池内原本读数极低（如 `< 30 reads`）的 sgRNA，哪怕稍微丢失 5 条',
                '  就足以把 GLM MLE 迭代梯度扯飞给出虚假巨额负 Beta；跑前必删极低计数线！'), CORAL)

    s.foot('Li et al., Genome Biol 2015 (MAGeCK MLE Beta); Kim & Hart, Genome Med 2021 (BAGEL2 Bayes Factor).')
    return s.save(dict(
        bagel2_ref='Kim & Hart, Genome Med 2021',
        ceg2_count=684,
        neg1_count=927,
        bf_high_conf=[5, 10],
    ))


def core_vs_nonessential_qc():
    s = CrisprSVG('20-02-core-vs-nonessential-pr-auc-qc.svg',
                  '筛选成败第一道体检标尺：核心必备集 CEG2 vs 非必备集 NEG1 与 ROC/PR-AUC',
                  '合格的致死枯竭筛选必须使核心核糖体/蛋白酶体CEG2与非必备NEG1显出巨大分离（ROC-AUC ≥ 0.90）；低于0.75表明Cas9失效或传代失控禁发结论', 920)
    pair(s, 678,
         ('先别急着看未知新靶点：先验体检 CEG2 vs NEG1 分离度', '已知 684 个核糖体等核心必死基因都跌不下来，整锅细胞就已经实验报废'),
         ('ROC-AUC ≥ 0.90（优秀 ≥ 0.95）作为硬门槛', '低于 0.75 必停检！重查 Cas9 切割效率、培养传代时间代数或覆盖瓶颈'))

    smart_card(s, 78, 266, 678, 286, MINT, '黄金标尺 CEG2 vs NEG1 在致死筛选中的 log2FC 分布理想形态', (), TEAL)
    xp, yp = axes(s, 178, 350, 245, 116, [-3, -1.5, 0, 1], [0, 50, 100], 1.2, 112, '基因敲除 log2FC 效应分布', '核密度', xmin=-3.2)
    ceg = [(-3.0, 8), (-2.3, 62), (-1.8, 92), (-1.2, 46), (-0.5, 8)]
    neg = [(-0.8, 10), (-0.2, 68), (0.0, 96), (0.3, 52), (0.8, 6)]
    s.poly([(xp(x), yp(y)) for x, y in ceg], CORAL, 3)
    s.poly([(xp(x), yp(y)) for x, y in neg], BLUE, 3)
    key(s, 455, 382, 'CEG2 (684核心必备)', CORAL)
    key(s, 455, 418, 'NEG1 (927中性非必)', BLUE)

    smart_card(s, 78, 572, 678, 224, SKY, '为什么先看标准集区分度而非先算“有多少 FDR < 0.05 基因”？',
               ('• 如果实验重复间噪点大或细胞压根没长够 14 天分裂期，可能全库一个 FDR < 0.05',
                '  都拿不到（以为“这个细胞什么都不敏感”）；查一眼 CEG2/NEG1 ROC-AUC 立判技术死刑！'), BLUE)

    smart_card(s, 842, 266, 678, 286, SAND, '不同实验质控水平的 ROC-AUC 判定警戒线对比', (), GOLD_INK)
    xp2, yp2 = axes(s, 962, 350, 420, 116, [0, 1, 2], [0.5, 0.80, 1.12], 2.5, 1.20, '筛选质控评估分类结果', 'CEG2/NEG1 ROC-AUC', xmin=0, ymin=0.5)
    for x0, val, fill, lbl in [(0.7, 0.94, TEAL, '优秀合格: AUC ≥ 0.90–0.95'), (1.7, 0.68, CORAL, '严重失败: AUC < 0.75 禁发!')]:
        bx = xp2(x0) - 34
        by = yp2(val)
        s.rect(bx, by, 68, yp2(0.5) - by, fill, r=4, opacity=0.88)
        center(s, xp2(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 842, 572, 678, 224, PALE, '药物阳性富集筛查（Positive Selection）怎么做同理体检？',
               ('• 无法用枯竭 ROC-AUC！阳性药筛看：已知耐药阳性控制对照位点是否在极短时间内突围、',
                '  以及药物半致死 IC90 杀伤下其余 99% 中性/NTC 基因是否如期清退，同时严格核查 T0 覆盖度。'), MUTED)

    s.foot('Hart et al. (CEG2 vs NEG1 precision-recall / ROC-AUC benchmark >= 0.90 for fitness screen validity).')
    return s.save(dict(
        roc_auc_pass=0.90,
        roc_auc_fail=0.75,
        metrics=['PR-AUC', 'ROC-AUC'],
    ))


FIGURES = [
    ko_vs_i_a,
    coverage_gini_qc,
    azimuth_vs_cfd,
    mageck_rra,
    mageck_mle_vs_bagel2,
    core_vs_nonessential_qc,
]

if __name__ == '__main__':
    p = ArgumentParser()
    p.add_argument('--no-audit', action='store_true')
    args = p.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    for fn in FIGURES:
        path = fn()
        if not args.no_audit:
            audit(path)
        print('OK', path.name)
