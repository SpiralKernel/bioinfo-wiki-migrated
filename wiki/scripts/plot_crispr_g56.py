#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 20 Chapters 05–06."""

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


def dms_design():
    s = CrisprSVG('20-05-dms-mave-saturating-mutagenesis-design.svg',
                  '深层突变扫描（DMS / MAVE）：外源条形码配对与内源 SGE 双重图谱框架',
                  'ORF简并饱和突变库用长条形码Subassembly读表、同义与无义突变定上下锚点；Findlay(2018)内源SGE用HDR原位捕获外显子剪接与表达双重效应', 920)
    pair(s, 678,
         ('外源 ORF 饱和诱变 + 条形码配对 (Subassembly)', '低成本覆盖全蛋白所有单点变化，但脱离内源剂量且看不见剪接破坏'),
         ('内源饱和基因组编辑 SGE（Findlay, Nature 2018）', '在染色体内源外显子直接改写所有 SNV，连带剪切隐匿缺陷全盘抓获！'))

    smart_card(s, 78, 266, 678, 252, SKY, '两代饱和诱变核心机制（MaveDB 高通量变异图谱库）',
               ('1. **外源 cDNA `NNK / NNS` / 三联体芯片合成库**：对每位点穷举其余 19 氨基酸 + 终止',
                '   密码子；经一次全长配对定位 `Subassembly` 绑定短条形码，后续筛选专测条形码降本；',
                '2. **内源饱和编辑 `SGE`（CRISPR + ssODN HDR 池）**：直接修改体内基因组原生外显子，',
                '   完胜外源 cDNA——完整捕获影响 mRNA **剪接效率与 NMD** 的同义/内含子旁突变！'), BLUE)

    smart_card(s, 78, 538, 678, 258, MINT, '不可或缺的双内置锚定标准线（Calibration Anchors）',
               ('• **同义突变集群（Synonymous Variants）**：氨基酸序列一字不改，提供最真实可靠的中性背景基线；',
                '• **无义早停集群（Nonsense / Stop-gained）**：天然剥夺全部催化功能，锁定“全丧失功能底线”！'), TEAL)

    smart_card(s, 842, 266, 678, 286, SAND, '两大主流表型读出通道适用场景对照', (), GOLD_INK)
    for y0, fill, col, title, desc in [
        (332, SKY, BLUE, '1. 生长竞争 / 药物抗性时间轴挑选', '适合必需存活或致死通路（如 BRCA1 SGE）；连取 T0→T3→T6 追踪斜率'),
        (402, MINT, TEAL, '2. 流式荧光蛋白稳定性分选 (VAMP-seq)', '针对非生长型蛋白，凭 GFP/抗体强度分入 4–6 Bins 测序推算稳定性分'),
        (472, PALE, MUTED, '3. 噬菌体/酵母双杂交表面展示结合', '高通量绘制蛋白–配体或抗体–抗原结合界面立体亲和力热点分布地图'),
    ]:
        s.rect(872, y0, 618, 54, fill, r=7, stroke=col, stroke_width=2)
        s.text(888, y0 + 23, title, 12, col, weight=700)
        s.text(888, y0 + 44, desc, 11, INK)

    smart_card(s, 842, 572, 678, 224, ROSE, '警惕“单密码子多突”同义噪音干扰',
               ('• 如果文库混合了双突变（Double Mutants）却没有从条形码阶段物理清洗剥离，下游评估单点错义分值会被邻座致命突变拉塌！',), CORAL)

    s.foot('Findlay et al., Nature 2018 (BRCA1 SGE); MaveDB standard anchors (Synonymous vs Nonsense).')
    return s.save(dict(
        sge_ref='Findlay et al., Nature 2018',
        anchors=['Synonymous (Neutral)', 'Nonsense (Loss-of-Function)'],
        readouts=['Growth selection', 'FACS Bins (VAMP-seq)', 'Display binding'],
    ))


def enrich2_wls_re():
    s = CrisprSVG('20-05-enrich2-random-effects-wls-score.svg',
                  'Enrich2（Rubin, Genome Biol 2017）：加权最小二乘 WLS 与随机效应整合模型',
                  '直接算终末/起始比值在早期致死掉零时噪声暴涨且抹平高低计数精度差别；Enrich2依泊松逆方差跑WLS斜率加跨重复随机效应汇总Score/SE', 920)
    pair(s, 678,
         ('天真的终点除法陷阱：log2(T_end / T0) 遭早期清零彻底扭曲', '致死突变早于 T1 掉空归零后在终点变成 0/1 噪声；10 条和 1万条权重混为一谈'),
         ('Enrich2（Genome Biol 2017）双阶统计学精算引擎', '层一：时间轴逆方差 WLS 拟合斜率；层二：DerSimonian-Laird 随机效应融合 SE'))

    smart_card(s, 78, 266, 678, 286, SKY, '极高深度（1万条）vs 极低计数（10条）在 WLS 里的方差权重', (), BLUE)
    xp, yp = axes(s, 178, 350, 245, 116, [0, 3, 6], [0, -1.5, -3.0], 7.0, 0.2, '筛选采样时间点 (天)', 'log(Variant/WT 比)', xmin=0, ymin=-3.2)
    hi = [(0, 0.0), (2, -0.8), (4, -1.6), (6, -2.4)]
    lo = [(0, 0.0), (2, -1.3), (4, -1.1), (6, -2.5)]
    s.poly([(xp(x), yp(y)) for x, y in hi], TEAL, 3)
    s.poly([(xp(x), yp(y)) for x, y in lo], CORAL, 2.2, stroke_dasharray='5 3')
    key(s, 455, 382, '高计数精确斜率 (重权)', TEAL)
    key(s, 455, 418, '低计数波动噪点 (轻权)', CORAL)

    smart_card(s, 78, 572, 678, 224, MINT, 'Enrich2（Rubin et al., Genome Biol 2017）两层黄金数学拆解',
               ('• **层一（单个重复内部多时间点 WLS）**：按各时间点计数倒数估算泊松采样方差',
                '  $\\sigma^2 \\approx 1/(c_{v,t}+0.5) + 1/(c_{WT,t}+0.5) + \\dots$，以逆方差加权拟合斜率 $\\hat{\\beta}$；',
                '• **层二（跨独立重复 Meta 随机效应）**：用 DerSimonian–Laird 兼顾组间异质性 $\\tau^2$！'), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, 'FACS 分箱流式筛选（Sort-seq / VAMP-seq）为何同样依赖 Enrich2？',
               ('• 流式细胞分选后得到各区间 Bins 读数，利用野生型为基准校正每个格门比例后即可',
                '  等价算出精确加权均值表型分及精确标准误 `SE`；',
                '• 千万避免拿未校准、缺乏标准误估计的纯原始排名分直接丢进临床门槛判定！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, '零计数偏移（+0.5 Pseudocount）与极小深度剔除',
               ('• 尽管公式自带 `+0.5` 平滑防真零崩溃，若起始点 `T0` 本身不足 `15–20 reads`，仍应在分析前强行清出高噪声低可靠名单！',), MUTED)

    s.foot('Rubin et al., Genome Biology 2017 (Enrich2: Poisson WLS time-course slope & DerSimonian-Laird random effects).')
    return s.save(dict(
        enrich2_ref='Rubin et al., Genome Biology 2017',
        stage1_method='Weighted Least Squares (WLS)',
        stage2_method='DerSimonian-Laird Random Effects',
    ))


def acmg_oddspath():
    s = CrisprSVG('20-05-acmg-ps3-bs3-oddspath-calibration.svg',
                  'ClinGen SVI 校准标尺（Brnich 2019）：OddsPath 驱动 ACMG PS3 / BS3 分级',
                  '实验室突变失活分不可直接充当致病结论；需独立ClinVar致病与良性金标对照计算OddsPath：>18.7授PS3_Strong，4.3-18.7降为Moderate，留白灰区', 920)
    pair(s, 678,
         ('过去滥用危机：主观拍脑袋划一刀即乱套 PS3 强证据', '导致相同基因不同实验室对同一变异给出截然相反的致病或良性裁决'),
         ('Brnich et al. (2019) 贝叶斯 OddsPath 临床转换铁律', '依验证集中致病 vs 良性对照真实灵敏度/特异度严格赋予 Supporting/Moderate/Strong'))

    smart_card(s, 78, 266, 678, 286, SAND, 'ClinGen SVI ACMG 功能证据分级 OddsPath 阈值阶梯图', (), GOLD_INK)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0, 18, 36], 2.5, 40, '功能测定验证性能分级', '致病奇数比 OddsPath', xmin=0)
    for x0, val, fill, lbl in [(0.7, 3.2, BLUE, 'Supporting (>2.1)'), (1.35, 11.0, GOLD_INK, 'Moderate (>4.3)'), (2.0, 24.0, CORAL, 'PS3 Strong (>18.7)')]:
        bx = xp(x0) - 24
        by = yp(val)
        s.rect(bx, by, 48, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, 'OddsPath 数学合规要求（Validation Controls 独立准则）',
               ('• 验证金标准集合必须**提前独立于门槛设定**由 ClinVar 高置信致病（P/LP）与人群',
                '  高频率良性（B/LB）变异构成（每侧通常至少 **`≥ 11–12` 个**以缩小极小样本波动）；',
                '• 对应良性方向（**`BS3`**）：`OddsPath < 0.053` → `BS3_Strong`，`< 0.23` → `BS3_Supporting`！'), BLUE)

    smart_card(s, 842, 266, 678, 252, ROSE, '为什么必须显式保留“不确定灰区（Indeterminate）”？',
               ('• 许多中间效应错义变异（Hypomorphic variants）恰巧落在同义中性分布与完全无义失活',
                '  分布交叉重叠的正中间；强行二分法一刀切会让错误临床定级风险翻倍；',
                '• 规范临床图谱须划出明确灰区（不触发 `PS3` 也不赋予 `BS3`）留待其他遗传学证据定夺！'), CORAL)

    smart_card(s, 842, 538, 678, 258, MINT, '同义/剪接位点外溢验证边界',
               ('• 当使用纯 cDNA ORF 体系验证临床位点发现正常得分时，请千万核实该突变位点是否紧挨外显子端头——cDNA 版看不出它其实破坏剪接，不可轻易授予 `BS3`！',), TEAL)

    s.foot('Brnich et al., Genome Med 2019 (ClinGen SVI functional evidence PS3/BS3 OddsPath calibration thresholds).')
    return s.save(dict(
        clingen_ref='Brnich et al., 2019',
        ps3_strong_oddspath=18.7,
        ps3_moderate_oddspath=4.3,
        ps3_supporting_oddspath=2.1,
        bs3_strong_oddspath=0.053,
    ))


def base_editing_bystander():
    s = CrisprSVG('20-06-base-editing-abe-cbe-activity-window-bystander.svg',
                  '碱基编辑筛选（CBE / ABE）：4–8 nt 狭窗编辑与“旁观者突变”注释混淆陷阱',
                  'CBE(C->T)与ABE(A->G)无需DSB即可大批量测试点突变，但4-8 nt编辑窗常把紧挨的无关邻近同碱基顺手改出副突变导致归因乌龙', 920)
    pair(s, 678,
         ('无 DSB 点对点筛查革命：CBE (C→T) 与 ABE (A→G)', '借助单链缺口酶 nCas9(D10A) 规避高拷贝 CNV 假阳性并细拆错义功能'),
         ('生信头号陷阱：编辑窗 4–8 nt 内的旁观者（Bystander）混淆', '窗口相邻旁观 C/A 顺带出无义早停或第二错义，严禁只标单点氨基酸！'))

    smart_card(s, 78, 266, 678, 286, SKY, '20-nt 靶链序列内部的活性窗口（Activity Window 4–8 nt）实物示意图', (), BLUE)
    for k in range(10):
        pos = k + 1
        in_win = 4 <= pos <= 8
        x0 = 104 + k * 60
        fill = ROSE if pos == 5 else (SAND if in_win else PALE)
        col = CORAL if pos == 5 else (GOLD_INK if in_win else MUTED)
        s.rect(x0, 344, 52, 60, fill, r=6, stroke=col, stroke_width=2)
        center(s, x0 + 26, 368, f'P{pos}', 11, col, 700)
        center(s, x0 + 26, 390, '靶C' if pos == 5 else ('旁C!' if pos == 7 else 'N'), 11, INK, 700 if pos in (5, 7) else 400)
    s.text(104, 444, '• 目标 P5 改为 C→T 旨在测试 Arg→His 错义，但若 P7 恰好也是 C 且处于 4–8 nt 窗内，会同步变成终止子 Stop!', 12, CORAL, weight=700)
    s.text(104, 488, '• Hanna & Cuella-Martin (Cell 2021)：对这种复合旁观编辑必须在注解表中显式标记 Ambiguous/Stop Flag！', 12, INK)

    smart_card(s, 78, 572, 678, 224, MINT, 'PAM-relaxed 工程扩展变体（SpCas9-NG / SpRY）大幅推升覆盖率',
               ('• 经典 NGG 限制令人类外显子约仅 ~25–30% 的 SNV 恰好落在黄金 4–8 nt 编辑框内；',
                '• 引入识别 NGN 或近任意 NNN PAM 的 SpCas9-NG / SpRY，使可评估编码变体一举跨过 60%–80%！'), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, '分离功能（Separation-of-Function, SOF）与耐药扫描独特价值',
               ('• 全基因组 KO 把整个蛋白切没了；唯有碱基编辑 tiling 文库能在如 `BRCA1 / 53BP1`',
                '  或激酶域内精密扫出“不破坏表达却专毁某一相互作用接口或阻断靶向药结合”的精确单点（SOF/GOF）！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, '文库必备特殊阴性对照：同义突变组 + 经典剪接位点阳性对照',
               ('• 除了传统 NTC，碱基筛选池必加几百条已知破坏必需基因剪接供/受体位点 `Splice-site` 的真阳性 sgRNA 校准窗口真实工作活性！',), MUTED)

    s.foot('Hanna et al., Cell 2021 & Cuella-Martin et al., Cell 2021 (Pooled BE screens, 4-8 nt window & bystander flags).')
    return s.save(dict(
        be_refs=['Hanna et al., Cell 2021', 'Cuella-Martin et al., Cell 2021'],
        editing_window_nt=[4, 8],
        editors=['CBE (C->T)', 'ABE (A->G)'],
    ))


def prime_pegrna_design():
    s = CrisprSVG('20-06-prime-editing-pegrna-pbs-rtt-sensor.svg',
                  '先导编辑高通量筛选：pegRNA（Spacer + RTT + PBS）构造与防降解策略',
                  '碱基编辑器卡在转换限制无法做KRAS G12C或BRAF V600E等颠换；pegRNA借PBS和RTT完成12类置换与插删，加沉默PAM阻断及epegRNA假结护尾', 920)
    pair(s, 678,
         ('超越碱基交换瓶颈：打通全部 12 种替换 + 精准微增删', '直接攻克 G→T / T→A 等重要癌症驱动颠换突变（Transversions）'),
         ('pegRNA 工程：PBS + 沉默 PAM + epegRNA 护尾', '抑制 MMR 回修、杜绝二次重切与减少 3′ 裸尾降解截断'))

    smart_card(s, 78, 266, 678, 286, MINT, '一根全长 ~130–160 nt 先导编辑 epegRNA 模块拼接解剖图', (), TEAL)
    for x0, w, fill, col, t1, t2 in [
        (104, 150, SKY, BLUE, '5′ Spacer (20 nt)', '定位切割单链'),
        (262, 130, PALE, MUTED, 'Cas9 支架', '固定蛋白骨架'),
        (400, 140, ROSE, CORAL, 'RTT (10–20 nt)', '携带目标突变+PAM盾'),
        (548, 172, SAND, GOLD_INK, 'PBS + evopreQ1 护尾', '10–15nt引物+防降解假结'),
    ]:
        s.rect(x0, 344, w, 66, fill, r=7, stroke=col, stroke_width=2)
        center(s, x0 + w / 2, 372, t1, 11, col, 700)
        center(s, x0 + w / 2, 394, t2, 10, INK)
    s.text(104, 456, '• 在 RTT 内额外塞进一颗不影响氨基酸编码的 **沉默 PAM 屏蔽突变（Silent PAM-blocking）**，编辑完立刻锁死不再被二切或回修！', 11, INK)
    s.text(104, 496, '• 联用 **PEmax + MLH1dn (PE4/PE5)** 临时抑制细胞内错配修复，将颠换编辑率成倍抬高！', 12, TEAL, weight=700)

    smart_card(s, 78, 572, 678, 224, ROSE, 'oligo 长链合成（130–160 nt）高发截断伪影与 PRIDICT 打分',
               ('• 因为比常规 20 nt 文库长出很多，芯片寡核苷酸合成极易发生 `3′-end` 缺失或发卡交叉杂交；',
                '• 文库质控必须用足够长双端读段通读全长 pegRNA 至 PBS 末梢核实截断错率，',
                '  并用深度学习工具 **PRIDICT / DeepPE** 预先按 PBS/RTT GC 及结构优选候选构造！'), CORAL)

    smart_card(s, 842, 266, 678, 252, SKY, '极高灵活性带来的巨大文库组合探索需求',
               ('• 哪怕仅改 1 个单碱基错义位点，往往也可围绕邻近 PAM 搭配不同长度的 PBS (11, 13, 15 nt)',
                '  与 RTT (12, 16, 20 nt) 生成 **3–6 套候选 pegRNA** 并配合顺式传感器择优防哑弹！'), BLUE)

    smart_card(s, 842, 538, 678, 258, PALE, '为何长插删筛查需要格外小心 RTT 模板长度？',
               ('• 过长 > 35–40 nt 的 RTT 模板效率断崖跌落且极易折成内部茎环锁死逆转录酶；单次常规高通量混合筛选以精准 SNV 及 ≤ 15 bp 短插入/缺失最稳。',), MUTED)

    s.foot('Anzalone et al., Nature 2019 (PE PBS+RTT); Nelson et al., Nat Biotechnol 2022 (epegRNA evopreQ1); PRIDICT.')
    return s.save(dict(
        pe_lengths_nt=dict(pbs=[10, 15], rtt=[10, 20]),
        all_substitutions=12,
        protection_motif='evopreQ1',
    ))


def cis_sensor_qc():
    s = CrisprSVG('20-06-cis-sensor-empirical-efficiency-qc.svg',
                  '顺式靶向传感器（In-cis Sensor）文库：实测每条向导真实编辑效率除假阴性',
                  '碱基与先导编辑效率可相差0.5%-85%；在同一质粒顺式塞入40-60 bp同源靶副本，双读直接实测%Editing及旁观分布以过滤假阴哑弹', 920)
    pair(s, 678,
         ('黑箱痛点：零表型是“良性”还是“根本没切开”？', '不同 pegRNA/BE 向导活性波动跨越 0.5% 至 85%，假阴性严重淹没真实图谱！'),
         ('顺式传感器（In-cis Sensor）一箭双雕破局', '在同一病毒上紧挨 sgRNA 复制真实内源靶框，双测序直读实测编辑效率与纯度'))

    smart_card(s, 78, 266, 678, 286, MINT, '同质粒双读定量载体结构（Reads 同时穿透向导标 ID + 传感器真实序列）', (), TEAL)
    for x0, w, fill, col, t1, t2 in [
        (106, 200, SKY, BLUE, 'U6 + sgRNA / pegRNA', '既改染色体真基因，也同步改下游哨兵'),
        (316, 120, PALE, MUTED, '短间隔连接', '极短距防模板切换'),
        (446, 274, SAND, GOLD_INK, 'In-cis Target Sensor (40–60 bp)', '直接双端测序算出实测 %Editing 与旁观谱!'),
    ]:
        s.rect(x0, 344, w, 66, fill, r=7, stroke=col, stroke_width=2)
        center(s, x0 + w / 2, 372, t1, 12, col, 700)
        center(s, x0 + w / 2, 394, t2, 11, INK)
    s.text(106, 456, '• 测序统计得：如 向导#142 实测在哨兵处达到 `68% 精确点突变` + `12% 旁观`；而向导#143 仅 `0.8%` 哑弹！', 12, INK, weight=700)
    s.text(106, 496, '• 凡哨兵编辑效率未越过基线门槛（如 `< 5%–10%`）者果断移出阴性列表标为 Undetermined！', 12, CORAL, weight=700)

    smart_card(s, 78, 572, 678, 224, ROSE, '为什么常规筛选不可用简单均值替代，而需要实测旁观产物分解？',
               ('• 即使实测有 `50%` 编辑发生，如果传感器测序显示其中 **`40%` 全是切出随机移码 Indel 或邻位无义旁观者**、',
                '  仅有 `10%` 是目标单碱基替换，那么该位点的阳性生长衰减表型很可能完全归功于副产物污染！'), CORAL)

    smart_card(s, 842, 266, 678, 286, SKY, '按传感器实测编辑率（<10% vs ≥50%）剔除哑弹后 VUS 召回敏感度对比', (), BLUE)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 50, 96], 2.5, 108, '下游生信过滤策略', '已知真致病突变召回率 %', xmin=0)
    for x0, val, fill, lbl in [(0.7, 34, CORAL, '不过滤混杂全跑: ~34%'), (1.7, 78, TEAL, '按Sensor>=10%清洗: ~78%!')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 842, 572, 678, 224, PALE, '质粒传感器 vs 真正染色质开放度局限提示',
               ('• 须知：慢病毒随机整合入活跃染色质中的质粒传感器仅反映向导本身结合–催化序列内在活性；极度紧锁异染色质内源靶点效率仍可能略低于哨兵实测值。',), MUTED)

    s.foot('Gould et al., Nat Biotechnol 2024 / Sanchez-Rivera labs (In-cis sensor libraries measure empirical editing & purity).')
    return s.save(dict(
        sensor_length_bp=[40, 60],
        min_efficiency_pct=[5, 10],
        efficiency_span_pct=[0.5, 85],
    ))


FIGURES = [
    dms_design,
    enrich2_wls_re,
    acmg_oddspath,
    base_editing_bystander,
    prime_pegrna_design,
    cis_sensor_qc,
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
