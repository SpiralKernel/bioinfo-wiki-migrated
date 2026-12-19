#!/usr/bin/env python3
"""Build the six editable teaching SVGs for regulation chapters 03–04.

    /usr/bin/python3 scripts/plot_reg_g34.py --audit /tmp/reg-g34-audit.json
"""
from argparse import ArgumentParser
import json
import math
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

from plot_evo_g34 import (
    BLUE, CORAL, GOLD, GRID, INK, MINT, MUTED, PALE, ROOT, ROSE, SAND, SKY,
    TEAL, TE_INK, SVG as EvoSVG, axes, card, center, key, pair, table,
)

OUT = ROOT / '07-转录调控网络剪接与因果推断/assets'
GOLD_INK = '#795B25'


class SVG(EvoSVG):
    def save(self):
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def bell(x, center, width):
    return math.exp(-0.5 * ((x-center)/width)**2)


def draw_logo_letter(s, base, x, bottom, height):
    """Scale the two toy-logo glyphs to exactly p × IC bits."""
    outlines = {
        'A': ('M 0 100 L 30 0 H 70 L 100 100 H 75 L 69 77 H 31 L 24 100 Z '
              'M 37 60 H 63 L 50 23 Z', TEAL),
        'G': ('M 93 22 L 73 36 Q 66 20 51 20 Q 24 20 24 50 Q 24 80 51 80 '
              'Q 69 80 76 65 H 54 V 49 H 100 V 65 Q 91 100 51 100 '
              'Q 0 100 0 50 Q 0 0 51 0 Q 80 0 93 22 Z', BLUE),
    }
    path, color = outlines[base]
    s.path(path, 'none', 0, fill=color, fill_rule='evenodd',
           transform=f'translate({x-46},{bottom-height}) scale(.92,{height/100})',
           aria_label=base)


def pwm_information():
    s = SVG('07-03-pwm-information-content-and-logodds.svg', '基序信息含量与 PWM 背景打分',
            '序列标识图用概率计算每列信息量。PWM 再按背景碱基频率衡量同一匹配有多罕见。', 946)
    pair(s, 677, ('从 PFM 到 PPM 与 Sequence Logo', '四条等长序列的三个位点，按 A、C、G、T 排列'),
         ('同一结合偏好，两种背景得分', '同一位点的 G 概率 p(i,G) = 0.80'))

    bases = 'ACGT'
    pfm = ((4, 0, 0, 0), (2, 0, 2, 0), (1, 1, 1, 1))
    ppm = tuple(tuple(n/sum(counts) for n in counts) for counts in pfm)
    ic = tuple(2+sum(p*math.log2(p) for p in probs if p) for probs in ppm)
    edges = (88, 223, 398, 573, 748)
    table(s, edges, 270, 47, ('矩阵 / 位点', '位置 1', '位置 2', '位置 3'),
          (('PFM 计数', *(', '.join(map(str, col)) for col in pfm)),
           ('PPM 概率', '1, 0, 0, 0', '0.50, 0, 0.50, 0', '0.25 × 4')))
    s.text(92, 453, '均匀背景下 ICᵢ = 2 − Hᵢ', 25, INK, weight=700)
    s.text(748, 453, '字母高度 = p × ICᵢ', 18, MUTED, 'end')
    x, y = axes(s, 223, 508, 525, 180, (1, 2, 3), (0, 1, 2), 3.5, 2.35,
                '基序内位置', '总高度（bits）', xmin=.5)
    for i, (probs, bits) in enumerate(zip(ppm, ic), 1):
        stack = 0
        for base, p in zip(bases, probs):
            if p*bits:
                height = y(stack)-y(stack+p*bits)
                draw_logo_letter(s, base, x(i), y(stack), height)
                stack += p*bits
        center(s, x(i), y(bits)-14, f'{bits:.2f} bits', 20, TEAL, 700)
    s.text(91, 771, '算例设 pseudocount = 0，取 0 log₂ 0 = 0。', 18, MUTED)
    s.text(91, 803, '背景非均匀时，可用 D_KL(p ∥ q) 计算相对信息量。', 18, MUTED)

    p_g, backgrounds = .80, (('AT 富集背景', .20, BLUE), ('高 GC 启动子背景', .35, TEAL))
    s.text(855, 304, 'W(i,G) = log₂(p / q)', 30, INK, weight=700)
    x, y = axes(s, 927, 405, 556, 283, (), (0, .5, 1, 1.5, 2), 2.5, 2.38,
                'G 的背景频率 q(G)', 'PWM 对数优势分（bits）', xmin=.5)
    score_model = []
    for i, (label, q, color) in enumerate(backgrounds, 1):
        score = math.log2(p_g/q)
        s.rect(x(i)-53, y(score), 106, y(0)-y(score), color, r=4)
        center(s, x(i), y(score)-13, f'{score:+.2f}', 26, color, 700)
        center(s, x(i), 719, f'{label} · {q:.2f}', 19, color, 700)
        score_model.append(dict(background=label, q_G=q, log2_odds=score, displayed=round(score, 2)))
    s.text(857, 791, '背景中的 G 越常见，同一位置匹配 G 的得分越低。', 18, MUTED)
    s.foot('手算示例。实际 PPM 可加伪计数 p = (c + ε/4) / (N + ε)，候选序列总分为各位置的对数优势分之和。')
    s.model(dict(example_type='worked example', base_order=list(bases), positions=[1, 2, 3],
                 example_N=4, pseudocount=0, pfm_by_position=pfm, ppm_by_position=ppm,
                 information_content_bits=ic, ic_formula='2 - H = 2 + sum(p*log2(p))',
                 ic_background='uniform (q = 0.25 per base)',
                 nonuniform_background_information='D_KL(p || q)',
                 logo_height_bits=[[p*bits for p in row] for row, bits in zip(ppm, ic)],
                 pwm=dict(p_G=p_g, formula='log2(p/q)', comparisons=score_model)))
    return s.save()


def motif_background():
    s = SVG('07-03-motif-gc-matched-background-trap.svg', '开放峰的 GC 和长度偏倚会制造模体假富集',
            '先对齐峰宽和序列组成，再用同一样本的 RNA-seq 表达核查候选 TF。', 952)
    pair(s, 683, ('匹配背景可减弱 CpG 偏好造成的富集', '教学示例中，1,500 个差异开放峰集中在 TSS 近端 CpG 岛'),
         ('统一扫描长度，再检查 TF 表达', '相同基序密度下，更宽的序列提供更多命中机会'))

    gc_examples = (('目标差异开放峰', 64, TEAL), ('全基因组随机背景', 41, CORAL))
    s.text(86, 277, '平均 GC 含量', 20, INK, weight=700)
    for i, (label, value, color) in enumerate(gc_examples):
        y = 322+i*55
        s.text(87, y+7, label, 19, color, weight=700)
        s.rect(296, y-11, 384, 22, PALE, r=4)
        s.rect(296, y-11, 384*value/100, 22, color, r=4)
        s.text(310+384*value/100, y+7, f'{value}%', 21, color, weight=700)
    card(s, 84, 407, 668, 143, MINT, '以 summit 为中心取 ±200 bp（400 bp）',
         ('HOMER -bg：用等宽的 GC 匹配非差异开放峰。',
          'MEME SEA --order 1：省略 --n，洗牌保留二核苷酸组成。'))
    key(s, 86, 581, '全基因组随机背景', CORAL, '6 4')
    key(s, 392, 581, '组成受控的背景', TEAL)
    s.line(319, 751, 726, 751, MUTED, 1.5, arrow=True)
    s.text(85, 634, 'SP1 / KLF 等', 20, TE_INK, weight=700)
    s.text(85, 710, '真正特异的 TF', 20, TEAL, weight=700)
    s.line(444, 628, 683, 628, CORAL, 2.2, '6 4')
    s.circle(694, 628, 7, '#FFFFFF', CORAL, 3)
    s.circle(433, 628, 7, TEAL)
    s.circle(577, 704, 7, TEAL)
    center(s, 433, 660, '预期回落', 17, TEAL, 700)
    s.text(728, 779, '富集信号增强（示意）', 17, MUTED, 'end')

    hit_examples = (('目标峰', 800, CORAL), ('背景峰', 300, BLUE))
    for i, (label, length, color) in enumerate(hit_examples):
        y = 315+i*75
        s.text(854, y-5, label, 20, color, weight=700)
        s.text(854, y+23, f'{length} bp', 18, MUTED)
        start, scale = 991, .64
        s.line(start, y, start+length*scale, y, color, 4)
        for bp in range(50, length, 100):
            s.rect(start+bp*scale-5, y-11, 10, 22, color, r=2)
    s.text(853, 444, '短刻线示意命中机会，相同密度时长峰更易含有基序。', 18, MUTED)
    for i, label in enumerate(('目标峰', '背景峰')):
        y = 511+i*42
        s.text(855, y+6, label, 18, INK)
        s.line(1030, y, 1450, y, TEAL, 3)
        for x in (1030, 1240, 1450):
            s.line(x, y-7, x, y+7, TEAL, 2)
    for x, label in ((1030, '−200 bp'), (1240, '峰顶 0'), (1450, '+200 bp')):
        center(s, x, 590, label, 18, MUTED)
    card(s, 850, 624, 664, 151, SKY, 'RNA-seq 表达门控',
         ('归并共享基序的 TF 家族，再检查同一样本的 TPM 或 counts。',
          '通过表达阈值的 TF 才进入候选解释与后续验证。'), BLUE)
    s.foot('GC 百分比、富集位置和序列命中均为教学示意。背景控制后，由组成差异驱动的富集信号预期减弱。')
    s.model(dict(example_type='worked example and qualitative schematic',
                 target=dict(n_peaks=1500, peak_class='TSS-proximal differential open peaks', mean_gc_pct=64),
                 naive_background=dict(peak_class='genome-wide random intervals', mean_gc_pct=41),
                 artifact=dict(motifs=['SP1', 'KLF'], core_example='GGGCGG',
                               expected_trend='composition-driven enrichment can weaken with controls'),
                 summit_window_bp=[-200, 200], width_bp=400,
                 control_paths=dict(
                     HOMER=dict(option='-bg', peak_class='non-differential open peaks', match='GC'),
                     MEME_SEA=dict(option='--order 1', explicit_control=False,
                                   shuffle_preserves='dinucleotide composition')),
                 length_comparison_bp=[length for _, length, _ in hit_examples],
                 schematic_hit_spacing_bp=100,
                 expression_gate=dict(data='RNA-seq', samples='same samples', metrics=['TPM', 'counts'],
                                      motif_family_clustering=True)))
    return s.save()


def atac_footprint():
    s = SVG('07-03-atac-tn5-bias-and-tobias-footprint.svg', 'Tn5 序列偏倚校正与足迹分析',
            '核心谷底可能来自转座酶的序列偏好。校正后再结合两侧信号判断足迹。', 1012)
    pair(s, 743, ('单碱基切割信号以基序中心对齐', '裸 DNA 的 Tn5 序列偏好以局部 17–19 bp 为示意'),
         ('按有效片段深度选择分析尺度', '两种方法回答不同问题，分别输出足迹与基序可及性偏差'))

    lo, hi, core = -60, 60, (-8, 8)
    positions = range(lo, hi+1)
    bias = [.64-.39*bell(i, 0, 8) for i in positions]
    corrected = [.23*(bell(i, -18, 6)+bell(i, 18, 6))-.14*bell(i, 0, 4.1) for i in positions]
    raw = [b+c for b, c in zip(bias, corrected)]
    key(s, 85, 282, '原始插入', CORAL)
    key(s, 294, 282, 'Tn5 预期切割信号', MUTED, '7 5')
    key(s, 595, 282, '校正信号', TEAL)
    plot_left, plot_width = 136, 598
    core_left, core_right = (plot_left+plot_width*(bp-lo)/(hi-lo) for bp in core)
    for top, plot_series, ylim, ticks, ylabel in (
        (347, ((bias, MUTED, '7 5'), (raw, CORAL, None)), (0, 1), (0, .5, 1),
         '平均切割信号（相对单位）'),
        (631, ((corrected, TEAL, None),), (-.2, .3), (-.2, 0, .2),
         'ATACorrect 后信号（相对单位）'),
    ):
        s.rect(core_left, top, core_right-core_left, 152, SAND, r=0)
        x, y = axes(s, plot_left, top, plot_width, 152, (lo, -30, 0, 30, hi), ticks, hi,
                    ylim[1], '相对基序中心的位置（bp）', ylabel, xmin=lo, ymin=ylim[0])
        for values, color, dash in plot_series:
            s.poly([(x(i), y(v)) for i, v in zip(positions, values)], color, 3.5, stroke_dasharray=dash)
    s.text(734, 321, '阴影 = 基序核心', 17, GOLD_INK, 'end')
    s.text(731, 605, '两侧增强翼与中心保护凹陷', 17, TEAL, 'end', 700)

    s.rect(848, 269, 668, 326, MINT, r=12)
    s.text(871, 306, 'TOBIAS  ·  高深度 Bulk', 24, TEAL, weight=700)
    s.text(871, 339, '约 30–50M 有效片段为经验量级。', 19, INK)
    stages = (
        ('ATACorrect', '从原始切割信号扣除预期切割信号'),
        ('ScoreBigwig', '整合侧翼与中心，生成单碱基足迹得分'),
        ('BINDetect', '在基序位点比较条件间的结合信号'),
    )
    for i, (tool, purpose) in enumerate(stages):
        top = 365+i*72
        s.rect(869, top, 625, 53, '#FFFFFF', r=6)
        s.text(888, top+34, tool, 20, TEAL, weight=700)
        s.text(1075, top+34, purpose, 18, INK)
        if i < len(stages)-1:
            s.line(1181, top+55, 1181, top+68, MUTED, 1.4, arrow=True)
    card(s, 848, 633, 668, 182, SKY, 'chromVAR  ·  稀疏 scATAC-seq / 低深度样本',
         ('按 GC 含量和平均可及性为基序峰匹配背景峰。',
          '汇总峰集合，计算每个细胞或样本的偏差 Z-score。',
          '读出是基序相关可及性，分辨率为峰集合。'), BLUE)
    s.foot('教学示意。虚线代表按 Tn5 序列偏好估计的预期切割信号。校正信号 = 原始切割信号 − 预期切割信号。')
    s.model(dict(example_type='synthetic profile', relative_position_bp=list(positions), motif_core_bp=core,
                 sampling_bp=1, schematic_local_tn5_preference_span_bp=[17, 19],
                 raw_signal=raw, expected_tn5_bias=bias, corrected_signal=corrected,
                 expected_tn5_bias_meaning='expected cut signal from the sequence-bias model',
                 correction_formula='raw_signal - expected_tn5_bias',
                 tobias=dict(input='high-depth bulk ATAC-seq', effective_fragment_guide=[30_000_000, 50_000_000],
                             guide_type='empirical order of magnitude',
                             steps=[tool for tool, _ in stages], resolution='single base'),
                 chromvar=dict(input=['sparse scATAC-seq', 'low-depth samples'],
                               background_match=['GC', 'mean accessibility'], output='motif deviation Z-score',
                               resolution='peak set')))
    return s.save()


def small_rna_pipeline():
    s = SVG('07-04-small-rna-pipeline-and-mirgenedb.svg', '小 RNA 质控从切接头到核对发卡结构',
            '读长峰帮助识别文库成分，随机接头降低连接偏倚，发卡双臂证据支持 miRNA 注释。', 1040)
    pair(s, 771, ('切除 3′ 接头后的读长分布', '切接头 → 对全量读段做长度分布 QC → 按窗口过滤'),
         ('建库偏倚与数据库注释是两道关', '连接效率影响丰度，前体与双臂证据影响鉴定'))

    lengths = tuple(range(12, 41))
    profiles = (
        ('健康动物 · 21–23 nt miRNA', TEAL, None, ((1, 22, 1.02),)),
        ('植物示例 · 24 nt siRNA 峰', BLUE, '8 5', ((.34, 21, .88), (1, 24, .78))),
        ('降解与碎片 · 15–17 / 30–35 nt', CORAL, '3 5',
         ((.76, 16, 1.02), (.52, 32.5, 1.75), (.10, 22, 1.6))),
    )
    models = []
    for i, (label, color, dash, peaks) in enumerate(profiles):
        key(s, 89, 283+i*39, label, color, dash)
        values = [sum(amp*bell(n, mu, sigma) for amp, mu, sigma in peaks) for n in lengths]
        total = sum(values)
        models.append(dict(label=label, Gaussian_components=peaks, read_percent=[100*v/total for v in values]))
    x, y = axes(s, 132, 428, 594, 278, (12, 16, 20, 24, 28, 32, 36, 40), (0, 10, 20, 30, 40),
                40, 50, '去接头后的读长（nt）', '读段比例（%）', xmin=12)
    for (_, color, dash, _), model in zip(profiles, models):
        s.poly([(x(n), y(p)) for n, p in zip(lengths, model['read_percent'])],
               color, 3.5, stroke_dasharray=dash)
    card(s, 84, 788, 667, 126, SAND, 'QC 时关注 18–25 nt 的常见 miRNA 区间',
         ('同时排查 15–17 nt 短峰和 30–35 nt 长峰。',
          '完成 QC 后再按示例流程保留 18–28 nt。'), GOLD_INK)

    card(s, 848, 271, 668, 114, ROSE, '固定接头  ·  T4 RNA 连接酶',
         ('等量小 RNA 可产生 10–100× 的读段丰度差异。',
          '这会改变优势 miRNA 的丰度排名。'), TE_INK)
    card(s, 848, 400, 668, 118, MINT, '4N 随机接头降低连接偏倚',
         ('是否提取 UMI 并去重，取决于文库设计。',
          '用于 DESeq2 的输入是原始整数计数。'))
    s.text(850, 559, 'miRBase 条目可混入 tRNA / rRNA / snoRNA 碎片', 20, TE_INK, weight=700)
    s.text(850, 604, 'MirGeneDB  ·  约 60 nt 前体发卡', 24, TEAL, weight=700)
    s.text(851, 637, '复核精确 5′ 起点、双臂读段与进化保守性。', 18, INK)

    # Antiparallel duplex. The upper strand's 3′ end extends right and the
    # lower strand's 3′ end extends left, each by two nucleotides.
    start, stop, step = 1001, 1331, 15
    upper, lower = 726, 780
    s.path('M 1361 726 C 1451 692 1451 815 1331 780', MUTED, 2.5)
    s.line(953, upper, start, upper, MUTED, 2.5)
    s.line(start, upper, stop+2*step, upper, TEAL, 4.5)
    s.line(start-2*step, lower, stop, lower, BLUE, 4.5)
    s.line(939, lower, start-2*step, lower, MUTED, 2.5)
    for x0 in range(start, stop+1, step):
        s.line(x0, upper+5, x0, lower-5, '#A7BBC7', 1.6)
    for px, py, color in ((stop+step, upper, TEAL), (stop+2*step, upper, TEAL),
                          (start-step, lower, BLUE), (start-2*step, lower, BLUE)):
        s.circle(px, py, 4, '#FFFFFF', color, 2)
    s.text(918, 731, '5′', 17, TEAL, weight=700)
    s.text(939, 806, '3′', 17, BLUE, weight=700)
    s.text(1361, 704, '3′', 17, TEAL, weight=700)
    s.text(1356, 808, '5′', 17, BLUE, weight=700)
    s.text(1001, 699, '成熟链（miRNA）', 18, TEAL, weight=700)
    s.text(1331, 815, '星号链（miRNA*）', 18, BLUE, 'end', 700)
    center(s, 1179, 870, '双臂互补，两个 3′ 端各悬垂 2 nt', 21, INK, 700)
    s.foot('读长分布为教学示意。tRF = tRNA 衍生片段。新 miRNA 注释需复核前体与切割形成的双臂读段。')
    s.model(dict(example_type='synthetic read-length distributions and hairpin schematic', lengths_nt=lengths,
                 profiles=models, animal_mirna_peak_nt=[21, 23], plant_sirna_peak_nt=24,
                 abnormal_peak_ranges_nt=[[15, 17], [30, 35]], typical_mirna_window_nt=[18, 25],
                 example_length_filter_nt=[18, 28], length_qc_stage='after adapter trimming, before length filtering',
                 adapter=dict(trim_end='3-prime', fixed_ligase='T4 RNA ligase',
                              fixed_adapter_abundance_distortion_fold=[10, 100],
                              random_edge_bases=4, label='4N', purpose='reduce ligation bias',
                              umi_dedup='when encoded by the library design'),
                 annotation=dict(risk_database='miRBase', mislabels=['tRNA', 'rRNA', 'snoRNA'],
                                 curated_database='MirGeneDB', hairpin_length_nt_approx=60,
                                 duplex_arms=['mature', 'star'], overhang_nt=2, overhang_end='3-prime',
                                 additional_evidence=['precise 5-prime starts', 'evolutionary conservation'])))
    return s.save()


def mirna_seed_hierarchy():
    s = SVG('07-04-mirna-biogenesis-and-seed-hierarchy.svg', 'miRNA 种子匹配等级与靶位点实验证据',
            '用种子规则排序候选靶点，再用物理结合、切割或扰动实验检验调控。', 1066)
    pair(s, 796, ('TargetScan 种子匹配的四级阶梯', '成熟 miRNA 装载 AGO2，形成 RISC 后识别靶 mRNA 的 3′ UTR'),
         ('靶标验证与 PARE T-plot 示意', '分别检验物理结合、靶标切割和靶位点的调控功能'))

    s.text(85, 278, 'miRNA 5′ → 3′', 19, INK, weight=700)
    s.text(86, 330, '位置', 17, MUTED)
    first, step = 250, 44
    def seed_x(pos):
        return first+(pos-1)*step

    s.line(seed_x(2)-15, 288, seed_x(8)+15, 288, TEAL, 2)
    center(s, (seed_x(2)+seed_x(8))/2, 276, '种子区 2–8 nt', 19, TEAL, 700)
    miRNA = 'GGACUGAC'
    for pos, base in enumerate(miRNA, 1):
        center(s, seed_x(pos), 329, str(pos), 17, MUTED)
        center(s, seed_x(pos), 365, base, 22, INK, 700)
    s.text(85, 409, '靶链 3′ → 5′', 17, MUTED)
    s.text(750, 409, '相对抑制等级', 17, MUTED, 'end')

    classes = (
        ('8mer', 8, True, TEAL, 104),
        ('7mer-m8', 8, False, BLUE, 80),
        ('7mer-A1', 7, True, GOLD_INK, 56),
        ('6mer', 7, False, MUTED, 32),
    )
    complements = 'ACUGACUG'
    for i, (site_class, last, a1, color, tier_width) in enumerate(classes):
        top = 428+i*88
        s.rect(83, top, 669, 73, '#FFFFFF' if i % 2 else PALE, r=8)
        s.text(96, top+29, site_class, 22, color, weight=700)
        s.text(97, top+53, f'2–{last}'+(' + A1' if a1 else ''), 17, MUTED)
        for pos in range(1, 9):
            paired = 2 <= pos <= last
            if pos == 1 and a1:
                fill, label, ink = SAND, 'A', GOLD_INK
            elif paired:
                fill, label, ink = MINT, complements[pos-1], TEAL
            else:
                fill, label, ink = PALE, '·', MUTED
            s.rect(seed_x(pos)-17, top+18, 34, 33, fill, r=4)
            center(s, seed_x(pos), top+41, label, 18, ink, 700)
        s.rect(632, top+29, tier_width, 10, color, r=3)
    s.text(86, 817, 'A1 示意为靶链在对应 miRNA 第 1 位处的腺苷。', 19, GOLD_INK, weight=700)
    s.text(86, 854, '色块标示配对或 A1。阶梯长度只表示顺序。', 18, MUTED)

    evidence = (
        (MINT, TEAL, '物理结合证据', 'AGO CLIP 定位结合，CLASH 可捕获 miRNA–靶标嵌合体。'),
        (ROSE, TE_INK, '切割证据', '降解组 / PARE 定位靶标切割，见下图示例。'),
        (SKY, BLUE, '功能证据', 'miRNA 扰动与 3′ UTR 位点突变报告实验检验调控效应。'),
    )
    for i, (fill, color, title, detail) in enumerate(evidence):
        top = 263+i*81
        s.rect(849, top, 666, 73, fill, r=7)
        s.text(869, top+29, title, 19, color, weight=700)
        s.text(869, top+55, detail, 17, INK)
    center(s, 1182, 537, 'TargetScan ∩ miRanda ∩ RNAhybrid 仅提供预测候选', 17, TE_INK, 700)

    cut = 10.5
    junctions = tuple(pos+.5 for pos in range(22))
    reads = (2, 3, 1, 2, 3, 5, 1, 2, 4, 2, 47, 3, 1, 2, 5, 2, 1, 3, 2, 4, 2, 1)
    x, y = axes(s, 913, 636, 578, 162, (1, 5, 15, 20), (0, 20, 40), 22, 52,
                '以 miRNA 配对位点为参照的靶标坐标', '切割读段数（示意） · Degradome / PARE-seq')
    for pos, count in zip(junctions, reads):
        s.line(x(pos), y(0), x(pos), y(count), CORAL if pos == cut else BLUE, 5 if pos == cut else 2.5)
    peak_count = reads[junctions.index(cut)]
    s.circle(x(cut), y(peak_count), 5, CORAL)
    s.text(x(cut)+18, y(peak_count)+8, '切割峰示意', 18, TE_INK, weight=700)
    center(s, x(cut), 828, '10｜11', 18, TE_INK, 700)
    s.foot('降解组尖峰示意切割发生在与 miRNA 第 10、11 位配对的靶标碱基之间，常用于植物和部分切割靶点。')
    s.model(dict(example_type='ordinal site hierarchy and synthetic T-plot', seed_positions_nt=[2, 8],
                 complex='mature miRNA + AGO2 = RISC', target_region='3-prime UTR',
                 predictor='TargetScan', ordinal_rank_high_to_low=[
                     dict(site_class=name, paired_positions=list(range(2, last+1)), target_A1=a1)
                     for name, last, a1, _, _ in classes],
                 toy_pairing=dict(mirna_5prime_to_3prime=miRNA, target_columns_3prime_to_5prime=complements),
                 evidence_types=[dict(type=title, evidence=detail) for _, _, title, detail in evidence],
                 software_only_intersection=['TargetScan', 'miRanda', 'RNAhybrid'],
                 t_plot=dict(methods=['Degradome', 'PARE-seq'], cut_between_paired_positions=[10, 11],
                             display_coordinate=cut, interbase_coordinates=junctions, cleavage_reads=reads,
                             synthetic=True)))
    return s.save()


def cerna_stoichiometry():
    s = SVG('07-04-cerna-stoichiometry-trap-vs-clip.svg', 'ceRNA 海绵效应受可用靶位点总量约束',
            '按分子数和位点数估算名义容量，再用实验证据检验能否发生竞争。', 1018)
    pair(s, 747, ('分子计量比限定竞争容量', '肝细胞 miR-122 教学算例，拷贝数与靶位点池均为假设值'),
         ('正相关的共同来源与验证门槛', '共同转录调控和细胞组成变化都能让两条 RNA 同向升降'))

    pool, initial, increased, sites_per_copy = 10_000, 15, 45, 1
    extra_sites = (increased-initial)*sites_per_copy
    fraction = extra_sites/pool
    s.text(87, 278, '假设 miR-122 为 10,000–50,000 拷贝/细胞', 19, MUTED)
    s.text(87, 316, '总靶位点池', 19, INK, weight=700)
    s.text(748, 316, f'{pool:,} 个位点', 20, INK, 'end', 700)
    s.rect(87, 336, 661, 18, SKY, r=3)
    s.rect(87, 336, 661*fraction, 18, CORAL, r=0)
    s.line(88, 354, 88, 370, CORAL, 1.5)
    s.text(104, 377, f'新增 {extra_sites} 个位点（按总靶池比例绘制）', 17, TE_INK)

    s.rect(85, 396, 667, 255, ROSE, r=11)
    s.text(105, 434, f'普通 lncRNA  ·  {initial} → {increased} 拷贝 × {sites_per_copy} 个位点', 23, TE_INK, weight=700)
    s.text(105, 470, '位点数放大，横条共用 0–50 位点尺度', 17, MUTED)
    for i, copies in enumerate((initial, increased)):
        y = 502+i*31
        s.rect(106, y-9, 250, 15, '#FFFFFF', r=3)
        s.rect(106, y-9, 250*copies*sites_per_copy/50, 15, CORAL, r=3)
        s.text(370, y+5, f'{copies*sites_per_copy} 个位点', 17, TE_INK)
    s.text(105, 592, f'{extra_sites} / {pool:,} ≈ {fraction:.1%}', 32, TE_INK, weight=700)
    s.text(104, 625, '新增位点在总靶池中所占比例很小，难产生明显去抑制。', 18, INK)

    s.rect(85, 674, 667, 170, MINT, r=11)
    s.text(105, 714, 'CDR1as  ·  名义结合位点容量示意', 23, TEAL, weight=700)
    s.text(105, 754, '每条环状 RNA 含约 70 个以上 miR-7 位点。', 21, INK)
    s.text(105, 794, '拷贝数 × 每分子位点数给出名义容量，实际占据需测定。', 18, INK)

    for x0, label in ((856, '共同上游 TF'), (1218, '病理细胞比例变化')):
        s.rect(x0, 271, 294, 55, SAND, r=7)
        center(s, x0+147, 306, label, 20, GOLD_INK, 700)
    for x0, targets in ((1003, (979, 1341)), (1365, (1027, 1389))):
        for x1 in targets:
            s.line(x0, 334, x1, 394, MUTED, 1.8, arrow=True)
    for x0, label in ((856, 'lncRNA'), (1218, 'mRNA')):
        s.rect(x0, 401, 294, 51, SKY, r=7)
        center(s, x0+147, 434, label, 21, BLUE, 700)
    s.line(1003, 458, 1003, 478, CORAL, 1.6)
    s.line(1365, 458, 1365, 478, CORAL, 1.6)
    s.line(1003, 478, 1365, 478, CORAL, 1.6, '5 4')
    center(s, 1184, 509, '观察到的正相关', 19, TE_INK, 700)

    gates = (
        ('绝对拷贝数', '绝对定量，核算拷贝数 × 可用位点。'),
        ('种子突变与拯救', '双向扰动，检验野生型和种子突变体的拯救。'),
        ('Ago2 CLIP', '用 Ago2 交联证据定位 RISC 结合。'),
        ('去混杂', '检验共同 TF、邻近共调控及细胞比例。'),
    )
    for i, (title, detail) in enumerate(gates):
        top = 548+i*72
        s.rect(853, top, 661, 60, MINT if i % 2 == 0 else SKY, r=8)
        s.text(873, top+37, title, 20, TEAL if i % 2 == 0 else BLUE, weight=700)
        s.text(1067, top+37, detail, 18, INK)
    s.foot('0.3% 是该算例新增位点占原靶池的比例。有效竞争还取决于亲和力、可用位点和细胞内共定位。')
    s.model(dict(example_type='worked example and confounding diagram',
                 liver_example=dict(hypothetical=True, mirna='miR-122', mirna_copies_per_cell=[10_000, 50_000],
                                    existing_target_pool_sites=pool,
                                    lncRNA=dict(initial_copies=initial,
                                               increased_copies=increased, sites_per_copy=sites_per_copy,
                                               extra_sites=extra_sites, added_fraction_of_pool=fraction,
                                               added_percent_of_pool=100*fraction)),
                 CDR1as=dict(mirna='miR-7', sites_per_molecule_lower_bound=70, site_count_display='70+',
                             capacity_schematic=True,
                             nominal_site_capacity='copies per cell times sites per molecule'),
                 confounding=dict(common_causes=['upstream TF', 'disease-associated cell composition'],
                                  associated_observations=['lncRNA', 'mRNA']),
                 evidence_gates=[dict(check=title, purpose=detail) for title, detail in gates]))
    return s.save()


FIGURES = (pwm_information, motif_background, atac_footprint,
           small_rna_pipeline, mirna_seed_hierarchy, cerna_stoichiometry)


def audit(paths, report):
    from validate_popgen_figures import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='reg-g34-preview-'))
    results = [audit_svg(path, ET.parse(path).getroot(), preview_dir=preview_dir) for path in paths]
    issue_keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    passed = True
    for result in results:
        counts = {key: len(result[key]) for key in issue_keys}
        passed = passed and result['xml_valid'] and not any(counts.values())
        print(f"{result['file']} xml_valid={result['xml_valid']} "
              + ' '.join(f'{key}={count}' for key, count in counts.items()))
    payload = dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir), figures=results)
    report.write_text(json.dumps(payload, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(f'Audit report: {report}\nPNG previews: {preview_dir}')
    return passed


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render six PNG previews and write a JSON geometry report')
    args = parser.parse_args()
    paths = [plot() for plot in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit) else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
