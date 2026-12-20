#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 17 Chapters 05–06."""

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

OUT = ROOT / '17-全长异构体与表观转录组/assets'


class FullRNASVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def merip_vs_drs():
    s = FullRNASVG('17-05-meripseq-antibody-bias-vs-drs.svg',
                   '表观转录组对比：抗体法 MeRIP-seq 四大盲区 vs ONT 直接 RNA 单分子解码',
                   'MeRIP-seq 存在 100–200 nt 模糊宽峰、m6Am 交叉反应且丢失化学计量比；ONT DRS 无需抗体直接凭穿孔离子流实现单分子百分比定量', 920)
    pair(s, 678,
         ('MeRIP-seq（抗体免疫沉淀）的百年糊涂账', '100–200 bp 宽峰混着多个 A，还分不清是 10% 还是 90% 被修饰'),
         ('Nanopore Direct RNA (DRS) 零抗体直读突破', '单碱基坐标 + 单分子化学计量比（Stoichiometry）+ 关联剪接链'))

    smart_card(s, 78, 266, 678, 168, ROSE, '1. 100–200 nt 宽峰分辨率：究竟是哪一颗 A 被甲基化？',
               ('• 超声打碎与抗体抓取产出约 150 bp 宽包峰（exomePeak2 / MACS2），一条峰下',
                '  常藏 2–4 个候选 DRACH 位点——完全无法精确锁定单碱基功能突变目标！'), CORAL)
    smart_card(s, 78, 452, 678, 168, SAND, '2. 抗体交叉粘连伪影（m6Am 与二级结构杂音）',
               ('• 抗 m6A 抗体往往顺带抓起紧贴 5′ 帽子的 m6Am 修饰及高 GC 发卡结构 RNA 片段，',
                '  且受限于 Input/IP 背景深浅耦合偏移，相对富集倍率极易夸大或失真。'), GOLD_INK)
    smart_card(s, 78, 638, 678, 158, PALE, '3. 彻底丢失“绝对化学计量比（Stoichiometry）”',
               ('• 抗体倍比上升既可能是修饰率从 10%→80%，也可能是全基因分子涨而抗体饱和畸变！',), MUTED)

    smart_card(s, 842, 266, 678, 252, MINT, 'ONT DRS（无反转录无扩增）：物理直读修饰离子电流指纹',
               ('• 当完整天然单链 mRNA 逐个碱基穿过纳米孔时，带甲基团的 m6A 或假尿嘧啶 Ψ',
                '  改变孔道瞬时离子流阻力与滞留时长，形成清晰电信号偏移特征；',
                '• 一举打通：① 单核苷酸精度；② 无抗体非特异偏差；③ 精确统计“100 条分子里有',
                '  78 条被甲基化（78% 化学计量比）”；④ 同分子直连上游剪接与末端 poly(A) 尾长！'), TEAL)

    smart_card(s, 842, 538, 678, 258, SKY, '替代短读化学单碱基法（GLORI / eTAM-seq）定位比较',
               ('• GLORI 与 eTAM-seq 靠亚硝酸盐或脱氨酶将未修饰 A 全转为 G/I，实现了高通量',
                '  短读端高精 m6A 计量定量；但因需要化学严苛处理切碎片段，仍丧失长程全长异构体',
                '  与多修饰共现连锁图谱——两者恰形成完美的低上样量短读 vs 全长单分子互补！'), BLUE)

    s.foot('Dominissini/Meyer 2012 (MeRIP-seq) vs ONT DRS native single-molecule stoichiometry.')
    return s.save(dict(
        merip_peak_width_nt=[100, 200],
        drs_stoichiometry=True,
        antibody_cross_reactivity='m6Am',
    ))


def m6anet_mil():
    s = FullRNASVG('17-05-m6anet-mil-drach-stoichiometry.svg',
                   'm6Anet（Hendra 等, Nat Methods 2022）：多实例学习（MIL）破译单分子 m6A 计量比',
                   'm6Anet 解决训练缺少单分子读段真值痛点：以 DRACH 位点作 Bag、穿过读段作 Instance，仅凭位点级真值即可端到端预测每条单分子概率与化学计量比', 920)
    pair(s, 678,
         ('核心挑战：只有基因位点级真标签，缺少单条读段真标签', '谁也不知道穿孔跑过去的 100 条读段里究竟第 3 条有 m6A 还是第 9 条有'),
         ('m6Anet (Hendra 2022)：多实例学习 MIL 反演单分子定量', 'Site 为 Bag、Reads 为 Instances，训练后反推每条分子修饰概率与百分比'))

    smart_card(s, 78, 266, 678, 286, SKY, '多实例学习（MIL）Bag-Instance 神经网络拓扑直觉', (), BLUE)
    s.rect(108, 336, 238, 174, SKY, r=10, stroke=BLUE, stroke_width=2)
    center(s, 227, 364, 'Site Bag: chr1:123456 (DRACH)', 12, BLUE, 700)
    for k, (txt, col, fill) in enumerate([
        ('Read #1: 电流偏移 → P=0.94 (修饰)', TEAL, MINT),
        ('Read #2: 常规电流 → P=0.06 (未改)', MUTED, PALE),
        ('Read #3: 电流偏移 → P=0.91 (修饰)', TEAL, MINT),
    ]):
        s.rect(122, 382 + k * 40, 210, 32, fill, r=5, stroke=col, stroke_width=1.5)
        center(s, 227, 403 + k * 40, txt, 11, col, 700)

    s.line(352, 422, 430, 422, GOLD_INK, 2.5, arrow=True)
    s.rect(438, 344, 288, 156, SAND, r=10, stroke=GOLD_INK, stroke_width=2)
    center(s, 582, 378, 'MIL Noisy-OR / Pooling 聚合层', 13, GOLD_INK, 700)
    center(s, 582, 412, '预测位点化学计量比 Stoichiometry', 13, INK, 700)
    center(s, 582, 446, '（仅需≥20条覆盖读段统计修饰占率！）', 12, TEAL, 700)
    center(s, 582, 478, '且精准跨物种/跨细胞系直接迁移泛化', 11, MUTED)

    smart_card(s, 78, 572, 678, 224, MINT, 'DRACH 保守基序编码严格界定：D-R-A-C-H 五聚体',
               ('• D = A / G / U（排除了 C），R = G / A（嘌呤），A = 核心目标甲基化腺苷，',
                '• C = 胞嘧啶，H = A / C / U（排除了 G），如典型热位点 GGACT / AGACA；',
                '• Hendra 等证实无需对特定细胞系微调重训即可高稳定输出绝对 Stoichiometry！'), TEAL)

    smart_card(s, 842, 266, 678, 286, SAND, '典型单分子解锁分析：对比不同异构体在同一坐标的甲基化比例差异', (), GOLD_INK)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 50, 100], 2.5, 118, '同一基因相同坐标的两条全长异构体', 'm6A 化学计量比 %', xmin=0)
    for x0, val, fill, lbl in [(0.7, 22, BLUE, '滞留异构体A: 22%'), (1.7, 74, CORAL, '短UTR异构体B: 74%')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 842, 572, 678, 224, PALE, '最低覆盖深度门禁建议',
               ('• 为保证百分比计量比例采样标准误不发散，常规至少过滤 depth ≥ 20 reads；',
                '• 对较低表达基因建议利用 m6Anet 的概率期望直接汇总跨样本置信区间！'), MUTED)

    s.foot('Hendra et al., Nat Methods 2022 (m6Anet: MIL over DRACH sites predicting single-molecule stoichiometry).')
    return s.save(dict(
        m6anet_ref='Hendra et al., Nat Methods 2022',
        algorithm='Multiple Instance Learning (MIL)',
        motif='DRACH',
        min_coverage_reads=20,
    ))


def dorado_rna004():
    s = FullRNASVG('17-05-dorado-rna004-m6a-pseudouridine.svg',
                   'Dorado RNA004 原生多修饰模型（MM/ML）与 SNV 附近电流串扰排雷',
                   'ONT RNA004 + Dorado 直接在 BAM 嵌入 MM/ML 标签解码 m6A 与假尿嘧啶 pseU；必须结合 DNA SNP/A-to-I 排查或 IVT 零修饰对照剔除电信号串扰假阳', 920)
    pair(s, 678,
         ('Dorado RNA004：端到端统一标准 BAM MM/ML 标签', '突破仅限 DRACH 窄口，一步兼容全上下文 m6A 与假尿嘧啶 pseU'),
         ('不可忽视的大雷：邻近 SNV / A-to-I 造成假修饰峰！', '由于穿孔电流受 5–9 nt 窗口共同作用，SNP 直接扰乱电流误报假 m6A'))

    smart_card(s, 78, 266, 678, 252, SKY, 'RNA004 现代流水线极简革命：一步直出标准 modBAM + modkit',
               ('1. 摆脱旧时代繁琐耗时数天的 Nanopolish eventalign 电流中间对齐；',
                '2. Dorado basecaller (--modified-bases m6A pseU) 直接写出标准 BAM MM/ML',
                '   字节概率标签，全通用兼容 IGV、pysam 与官方极速 pileup 工具 modkit；',
                '3. 支持 all-context m6A（非 DRACH 也可识别）及丰厚 RNA 修饰假尿嘧啶 Ψ。'), BLUE)

    smart_card(s, 78, 538, 678, 258, MINT, '为什么假尿嘧啶（Pseudouridine, pseU / Ψ）越来越受关注？',
               ('• 假尿嘧啶不仅存在于核糖体 tRNA/rRNA，还在大量 mRNA 调控稳定与核糖体通读；',
                '• Dorado RNA004 在化学改性与碱基识别级突破性显著拉开 U 与 Ψ 的电流对比度，',
                '  令研究者得以一次性同孔双管测齐 m6A 与 Ψ，开启 mRNA 多修饰共现图谱。'), TEAL)

    smart_card(s, 842, 266, 678, 252, ROSE, '致命陷阱：5–9 nt 纳米孔电流感知窗下的 SNV 与编辑串扰',
               ('• 纳米孔蛋白读头并非只看 1 颗碱基——孔喉同时容纳约 5–9 个连续核苷酸；',
                '• 若你测的患者肿瘤样本里，在目标 A 旁边 -1 或 +2 位置恰好出现一个真实',
                '  点突变 SNP 或 ADAR 酶造成的 A-to-I (肌苷 G) RNA 编辑，电流轮廓立刻大改，',
                '  致使任何基于单样本预测的深度学习修饰模型高分误判出一个虚假的 m6A！'), CORAL)

    smart_card(s, 842, 538, 678, 258, SAND, '三大物理排雷防伪基线（审稿前必核！）',
               ('1. 匹配同株基因组 DNA SNP / 去除已知 RNA A-to-I 编辑位点（REDIportal）；',
                '2. 有条件时加测一份体外转录合成、100% 绝对不含修饰的 IVT 阴性对照转录组；',
                '3. 对比组间差异（如 METTL3 敲除 KO vs WT / xPore）验证电流差仅依赖于酶活性！'), GOLD_INK)

    s.foot('ONT RNA004 Dorado (--modified-bases m6A pseU) + modkit; control SNVs/A-to-I & IVT baseline.')
    return s.save(dict(
        chemistry='RNA004',
        basecaller='Dorado',
        bam_tags=['MM', 'ML'],
        kmer_pore_window_nt=[5, 9],
        confounders=['SNV', 'A-to-I editing'],
    ))


def riboseq_periodicity():
    s = FullRNASVG('17-06-riboseq-28nt-3nt-periodicity-psite.svg',
                   'Ribo-seq（Ingolia 2009）铁证质控：28–30 nt 长度峰、P-site 偏移与 3-nt 周期性',
                   '真核 80S 核糖体护住约 28–30 nt 片段，经 ~12–13 nt P-site 校准映射至 CDS 后必须呈现强烈 Frame 0 富集（60%–80%+）的三核苷酸周期阶梯', 920)
    pair(s, 678,
         ('为何只测 28–30 nt 还不够？必须看 3-nt 三联周期性！', '活体延伸核糖体每步严格跳 3 nt，垃圾降解碎 RNA 则三框均糊'),
         ('P-site Offset 按长分群校准（riboWaltz / RiboCode）', '5′ 端偏左 ~12–13 nt，精准对齐起始密码子 AUG 与终止崖壁'))

    smart_card(s, 78, 266, 678, 286, SKY, '合格文库试金石：P-site 校准后三阅读框分布（真延伸 vs 降解垃圾）', (), BLUE)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0, 60, 120], 2.6, 138, '密码子内部可读框相位 (Frame)', '读段占比 %', xmin=0)
    for x0, val, fill, lbl in [
        (0.45, 76, TEAL, '健康库 F0:76%'),
        (0.95, 13, BLUE, 'F1:13%'),
        (1.45, 11, BLUE, 'F2:11%'),
        (2.05, 34, CORAL, '降解均摊~33%'),
    ]:
        bx = xp(x0) - 20
        by = yp(val)
        s.rect(bx, by, 40, yp(0) - by, fill, r=3, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, MINT, 'Ingolia et al. (Science 2009) 物理尺标与分段偏移校正',
               ('• 真核 80S 核糖体护住的主峰长度精准落在 28–30 nt（短暂停滞态另见 ~21 nt）；',
                '• 因核酸酶切口偏左于正在配对的肽酰位，必须分读长（27/28/29/30 nt）利用',
                '  AUG 起始峰各自标定精准 5′→P-site 偏移量（典型值 ~12–13 nt）后再统计周期！'), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, 'AUG 起始骤升与终止密码子悬崖跌落（Metagene Profile）',
               ('• 将所有蛋白编码基因按起始密码子 AUG 与终止密码子对齐叠加后：',
                '  1. 5′ UTR 极低稀疏（仅存微量 uORF），到 AUG 处瞬间如悬崖拔起；',
                '  2. 全长 CDS 保持每 3 个碱基一跳的尖锐锯齿规律推进；',
                '  3. 越过 Stop 密码子一刹那断崖跌入 3′ UTR 零点——证明未切碎过头或染杂音！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, ROSE, 'Ribo-seq 污染大敌：rRNA 核糖体自源碎片与非核糖体 RNP',
               ('• 即使经过探针去除，文库仍常塞满大量 28–30 nt 核糖体 rRNA 碎片，比对前',
                '  必用 Bowtie 先减除 rRNA/tRNA/snoRNA 再贴回基因组或转录本参考；',
                '• 如果核查发现 Frame 0 居然不及 45%–50%，直接判定核糖体解离或 RNA 降解失控！'), CORAL)

    s.foot('Ingolia et al., Science 2009 (Ribo-seq 28-30 nt RPF, ~12-13 nt P-site offset, 3-nt triplet periodicity).')
    return s.save(dict(
        riboseq_ref='Ingolia et al., Science 2009',
        rpf_length_nt=[28, 30],
        psite_offset_nt=[12, 13],
        healthy_frame0_pct=[60, 80],
    ))


def te_interaction_glm():
    s = FullRNASVG('17-06-translation-efficiency-interaction-glm.svg',
                   '翻译效率（TE）正确统计建模：交互广义线性模型 vs 裸算 RPF / RNA 陷阱',
                   '严禁裸算 RPF/RNA 直接 t 检验；必用 ~ Condition + Assay + Condition:Assay 交互模型或 anota2seq / Xtail 分离真实翻译变化与转录缓冲', 920)
    pair(s, 678,
         ('致命误操作：直接计算 Ratio = RPF / RNA 跑检验', '低表达分母轻微波动放大十倍造假阳，更错把缓冲当真下调'),
         ('正道解法：双因素交互 GLM 或 anota2seq（APV）', '协同传代 RPF 与 RNA 双组离散度方差拆清真翻译重编'))

    smart_card(s, 78, 266, 678, 168, ROSE, '陷阱 1：低计数分母假飙升与方差异质性',
               ('• 当 mRNA 计数本身仅有 5–10 条读段时，随机抽样偏差 2 条就会令直接商',
                '  (RPF/RNA) 在倍比柱状图里虚高 5–10 倍，瞬间霸占伪显著榜单前列！'), CORAL)
    smart_card(s, 78, 452, 678, 168, SAND, '陷阱 2：转录变化触发的“假 TE 反向漂移”（回归均值 + 缓冲）',
               ('• 当转录本 RNA 猛涨 4× 而细胞靠核糖体满载保持蛋白总量恒定（RPF 涨 1.1×），',
                '  裸算 RPF/RNA 暴跌貌似“强力翻译抑制”，实为经典的转录缓冲机制（Buffering）！'), GOLD_INK)
    smart_card(s, 78, 638, 678, 158, SKY, '正统统计处方：DESeq2 交互公式（与 anota2seq / Xtail）',
               ('• design = ~ Condition + Assay + Condition:Assay，严格检验交互项 Δlog2TE。',), BLUE)

    smart_card(s, 842, 266, 678, 286, MINT, 'anota2seq 四维正则分类解偶：谁在驱动最终蛋白产量变化？', (), TEAL)
    xp, yp = axes(s, 952, 350, 275, 116, [-3, 0, 3], [-3, 0, 3], 3.5, 3.8, 'mRNA log2FC', 'RPF log2FC', xmin=-3, ymin=-3)
    s.line(xp(-3), yp(-3), xp(3), yp(3), MUTED, 1.5, dash='5 4')
    for rx, ry, col in [(2.2, 2.2, BLUE), (0.2, 2.4, CORAL), (2.3, 0.2, GOLD_INK)]:
        s.circle(xp(rx), yp(ry), 6, col, stroke=INK, sw=1.5)
    key(s, 1265, 376, '同步转录驱动', BLUE)
    key(s, 1265, 406, '纯翻译效率飙升 (TE+)', CORAL)
    key(s, 1265, 436, '转录缓冲 (稳蛋白)', GOLD_INK)

    smart_card(s, 842, 572, 678, 224, PALE, '为什么做多组学蛋白组验证时要参考 anota2seq 分层？',
               ('• 只有把纯 Translation（斜偏离对角线）与 Buffering（落在横轴上稳定维持蛋白不变）',
                '  清楚剥离，你才能真正预测下游 MS 蛋白组里究竟哪个蛋白量会如实跃迁改变！'), MUTED)

    s.foot('Oertlin et al., Nucleic Acids Res 2019 (anota2seq); Xiao et al. (Xtail); DESeq2 interaction ~Assay+Condition+Assay:Condition.')
    return s.save(dict(
        glm_formula='~ Condition + Assay + Condition:Assay',
        tools=['anota2seq', 'Xtail', 'DESeq2'],
        confounding_phenomenon='Translational Buffering',
    ))


def uorf_smorf():
    s = FullRNASVG('17-06-uorf-ribosome-stalling-smorf.svg',
                   '上游开放阅读框 uORF 调控开关、核糖体停滞与 lncRNA 微肽（smORF）挖掘',
                   '5′ UTR 上游 uORF 截留核糖体抑制主框翻译；鉴定 lncRNA 功能微肽严禁只看总读段覆盖，必须靠 RiboCode/ORFquant 验证 Frame 0 显著周期律', 920)
    pair(s, 678,
         ('5′ UTR 分子减速带：uORF 开关与密码子停滞', '正常压抑主框 CDS 翻译，应激期越过 uORF 激活蛋白（ATF4 模型）'),
         ('去伪存真：如何从“假非编码 RNA”实锤微肽 smORF？', '仅粘附非周期碎片不叫翻译！必过 RiboCode/ORFquant 周期显著性'))

    smart_card(s, 78, 266, 678, 286, SKY, 'uORF 分子开关示意图与起始抑制药物 Harringtonine 交叉验证', (), BLUE)
    s.rect(108, 344, 210, 44, SAND, r=6, stroke=GOLD_INK, stroke_width=2)
    center(s, 213, 370, 'uORF (5′ UTR 阻滞开关)', 12, GOLD_INK, 700)
    s.line(318, 366, 378, 366, CORAL, 2.5, arrow=True)
    s.rect(384, 344, 338, 44, MINT, r=6, stroke=TEAL, stroke_width=2)
    center(s, 553, 370, '主编码框 Main CDS (正常被压低 / 应激跳过激活!)', 12, TEAL, 700)
    s.text(108, 434, '• uORF 常采用 AUG 或近同源非经典起始密码子（CUG / GUG / UUG）拦住扫描核糖体；', 13, INK)
    s.text(108, 470, '• Harringtonine / Lactimidomycin (LTM) 把核糖体死锁在真起始密码子上形成尖锐', 13, BLUE)
    s.text(108, 506, '  起始单峰，是分辨随机结合片段 vs 真实翻译微肽起始点的铁证试验！', 13, TEAL)

    smart_card(s, 78, 572, 678, 224, ROSE, '核糖体停滞（Ribosome Pausing）解析什么科学问题？',
               ('• 计算单个密码子处的相对足迹堆积尖峰（Pausing Score）：揭示特定氨基酸',
                '  串联（如多聚脯氨酸）、特定罕见 tRNA 耗竭或抗肿瘤氨基酸剥夺（如精氨酸',
                '  剥夺在 CGU/CGC 处卡壳触发移码）引发的精准翻译速度瓶颈！'), CORAL)

    smart_card(s, 842, 266, 678, 252, MINT, '掘金非经典微肽（smORFs, < 100 aa）三步铁证标准',
               ('1. 算法检验：使用 RiboCode / ORFquant / PRICE，硬性要求微小可读框内部',
                '   P-site 覆盖满足显著三联周期性（Frame 0 >> Frame 1 & 2, p < 0.01–0.05）；',
                '2. 保守与质谱复核：结合 PhyloCSF 密码子演化约束 + 高敏靶向质谱 PRM 找物理多肽；',
                '3. 绝不可仅凭基因落有普通无规律覆盖片段即宣称非编码 RNA 编码功能微肽！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '警惕重复区重叠多映射与长短构象错判',
               ('• 因 RPF 仅长 ~28–30 nt，高度同源家族或伪基因极易多重映射分散真实信号；',
                '• 严格仅计唯一比对读段（Unique mappers）做 uORF 框内周期统计防止异源假发现。'), MUTED)

    s.foot('Xiao et al., Nucleic Acids Res 2018 (RiboCode); Calviello et al. (ORFquant); Harringtonine initiation pausing.')
    return s.save(dict(
        near_cognate_starts=['CUG', 'GUG', 'UUG'],
        smorf_max_aa=100,
        tools=['RiboCode', 'ORFquant', 'PRICE'],
        initiation_drugs=['Harringtonine', 'Lactimidomycin'],
    ))


FIGURES = [
    merip_vs_drs,
    m6anet_mil,
    dorado_rna004,
    riboseq_periodicity,
    te_interaction_glm,
    uorf_smorf,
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
