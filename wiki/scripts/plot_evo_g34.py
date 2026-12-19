#!/usr/bin/env python3
"""Build six editable SVGs for evolution chapters 03–04.

    /usr/bin/python3 scripts/plot_evo_g34.py --audit /tmp/evo-g34-audit.json
"""
from argparse import ArgumentParser
import json
import math
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

from plot_omics_g12 import C, ROOT, SVG as OmicsSVG, axes, card, center, key, pair, table

OUT = ROOT / '06-序列比对组装与分子演化/assets'
TEAL, BLUE, CORAL, GOLD = (C[key] for key in ('teal', 'blue', 'coral', 'gold'))
INK, MUTED, GRID = (C[key] for key in ('ink', 'muted', 'grid'))
MINT, SKY, ROSE, SAND = '#E8F3F0', '#EBF1F7', '#F7ECE8', '#F6F0E3'
TE_INK = '#8F493D'
PALE = C['pale']


class SVG(OmicsSVG):
    def save(self):
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def track(s, y, intervals, color, *, height=20, join=True):
    """Draw filled blocks and the intervening splice / locus line on one axis."""
    if join:
        for (_, end), (start, _) in zip(intervals, intervals[1:]):
            s.line(end, y, start, y, color, 2.2)
    for start, end in intervals:
        s.rect(start, y - height/2, end - start, height, color, r=3)


def rect_key(s, x, y, label, color):
    s.rect(x, y - 14, 20, 12, color, r=2)
    s.text(x+29, y, label, 17, MUTED)


def mask_repeats():
    s = SVG('06-03-softmask-vs-hardmask-te.svg', '软屏蔽保留碱基，外显子判定取决于下游程序',
            '同一假想位点含三个外显子、一段内含子 TE 和一个旁侧转座酶 ORF。', 927)
    pair(s, 664, ('同一位点的三种屏蔽策略', '上轨为基因组窗口，下轨为输出的基因模型'),
         ('从物种专属重复库到软屏蔽', '在 RepeatMasker 扫描前核查重复家族的蛋白同源性'))
    exons = ((116, 210), (358, 435), (489, 573))
    te_spans = ((291, 375), (636, 727))
    te_units = ('ACGT', 'TGCA')
    row_examples = (
        ('未屏蔽', '转座酶 ORF 被多报为蛋白编码基因', BLUE, te_units, exons, True),
        ('硬屏蔽', 'N 遮掉重叠碱基，第二外显子起点截短', CORAL,
         tuple('N'*len(seq) for seq in te_units), (exons[0], (te_spans[0][1], 435), exons[2]), False),
        ('软屏蔽  -xsmall', '若下游允许延伸至小写区，有证据时可保留外显子边界', TEAL,
         tuple(seq.lower() for seq in te_units), exons, False),
    )
    center(s, 333, 279, '内含子 TE 延及外显子边缘', 17, TE_INK, 700)
    center(s, 681, 279, '旁侧 TE · ORF', 17, TE_INK, 700)
    for i, (title, note, ink, bases, model, false_call) in enumerate(row_examples):
        top = 304+i*147
        s.rect(83, top, 670, 132, (SKY, ROSE, MINT)[i], r=11)
        s.text(104, top+30, title, 20, ink, weight=700)
        s.text(740, top+30, note, 17, INK, 'end')
        s.rect(116, top+49, 611, 35, '#FFFFFF', r=5)
        for (start, end), seq in zip(te_spans, bases):
            s.rect(start, top+49, end-start, 35, SAND, r=3)
            center(s, (start+end)/2, top+73, seq, 19, TE_INK, 700)
        track(s, top+106, model, TEAL)
        if i == 1:
            s.rect(exons[1][0], top+96, model[1][0]-exons[1][0], 20, 'none', CORAL, r=1,
                   stroke_width=1.6, stroke_dasharray='3 3')
        if false_call:
            track(s, top+106, (te_spans[1],), CORAL)
    rect_key(s, 99, 780, '真基因外显子', TEAL)
    rect_key(s, 318, 780, '重复窗口', SAND)
    rect_key(s, 509, 780, '误报转座酶模型', CORAL)

    steps = (
        (266, SKY, BLUE, 'RepeatModeler2 / EDTA',
         ('从本物种组装发现重复家族，合并去冗余。',)),
        (385, SAND, GOLD, '用已知宿主蛋白库复核',
         ('优先复核 NLR、嗅觉受体等高拷贝宿主家族。',
          '结合结构和同源证据甄别，保留真实宿主基因。')),
        (531, SKY, BLUE, '物种专属 TE 库',
         ('RepeatModeler2 <db>-families.fa / EDTA *.EDTA.TElib.fa',
          '将复核后的重复共识序列交给 RepeatMasker。')),
        (678, MINT, TEAL, 'RepeatMasker -xsmall',
         ('输出重复区为小写 a/c/g/t 的 FASTA。',)),
    )
    for i, (top, fill, color, title, lines) in enumerate(steps):
        height = 92 if len(lines) == 1 else 121
        card(s, 845, top, 673, height, fill, title, lines, color)
        if i < len(steps)-1:
            s.line(1182, top+height+4, 1182, steps[i+1][0]-7, MUTED, 1.6, arrow=True)
    s.foot('TE 为转座元件，ORF 为开放阅读框。软屏蔽图示假设下游允许延伸进入小写区域，且有比对证据支持该边界。')
    s.model(dict(coordinate_system='schematic SVG x', exon_count=3, reference_exons=exons,
                 te_intervals=te_spans, te_roles=['intronic reaching exon 2', 'flanking transposase ORF'],
                 masking=[dict(mode=mode, repeat_bases=bases, predicted_exons=model, false_te_orf=false_call)
                          for mode, (_, _, _, bases, model, false_call) in
                          zip(('unmasked', 'hardmask', 'softmask'), row_examples)],
                 hardmask_character='N', softmask_flag='-xsmall', masker='RepeatMasker',
                 softmask_exon_retention=dict(schematic=True, requires=['downstream extension into lowercase',
                                                                      'alignment evidence for the exon boundary']),
                 repeat_library=dict(outputs={'RepeatModeler2': '<db>-families.fa', 'EDTA': '*.EDTA.TElib.fa'},
                                     protein_screen=['NLR', 'olfactory receptor'])))
    return s.save()


def braker_evidence():
    s = SVG('06-03-braker3-three-evidence-fusion.svg', 'BRAKER3 怎样用三路证据拼合基因结构',
            '剪接、转录末端和编码框提供不同约束。相邻基因的重叠末端需要独立辨认。', 952)
    pair(s, 689, ('转录、同源蛋白与从头预测', '两段示意基因座共用坐标。彩色块为 CDS，细块为 UTR。'),
         ('重叠 3′ UTR 如何造成假融合', '以相向转录为例，同向紧邻基因也可能在重叠末端被误拼'))
    transcribed = ((131, 229), (290, 353), (421, 510))
    cds = ((153, 229), (290, 353), (421, 489))
    novel = ((575, 625), (671, 715))
    guides = (131, 229, 290, 353, 421, 510, 575, 715)
    for x in guides:
        s.line(x, 271, x, 293, GRID, 1.2)
    s.line(104, 283, 741, 283, MUTED, 1.5, arrow=True)
    center(s, 320, 269, '有转录与蛋白证据', 17, MUTED)
    center(s, 645, 269, '候选新基因', 17, MUTED)
    rows = (
        (336, 'RNA-seq / Iso-seq', '剪接 + UTR', BLUE, transcribed, False),
        (438, 'OrthoDB 同源蛋白', '锚定 CDS', GOLD, cds, False),
        (540, 'GeneMark-ETP / AUGUSTUS', '本物种训练的 HMM', TEAL, cds, True),
        (665, 'TSEBRA 筛选后的结构模型', '整合支持', TEAL, transcribed, True),
    )
    for i, (y, title, note, color, intervals, show_novel) in enumerate(rows):
        s.rect(83, y-32, 670, 93, (SKY, SAND, MINT, MINT)[i], r=8)
        s.text(102, y-4, title, 21, color, weight=700)
        s.text(731, y-4, note, 17, INK, 'end')
        for x in guides:
            s.line(x, y+13, x, y+53, '#D1DDE2', 1)
        if intervals == transcribed:
            track(s, y+34, intervals, color, height=9)
            track(s, y+34, cds, color, height=22, join=False)
        else:
            track(s, y+34, intervals, color, height=22)
        if show_novel:
            for a, b in novel:
                s.rect(a, y+23, b-a, 22, '#FFFFFF', color, r=3, stroke_width=1.8)
            s.line(novel[0][1], y+34, novel[1][0], y+34, color, 2, dash='4 4')
        else:
            center(s, 645, y+41, ('低表达可漏检', '物种特异可无同源')[i], 16, MUTED)
    s.line(419, 608, 419, 626, MUTED, 1.8, arrow=True)
    s.text(89, 768, 'miniprot 可独立复核蛋白与基因组的剪接比对及 CDS 边界。', 19, BLUE)
    s.text(89, 806, '空心外显子代表仅预测支持，需进一步验证。', 18, MUTED)

    overlap = (1154, 1228)
    forward_cds = ((876, 939), (1005, 1073), (1105, 1154))
    reverse_cds = ((1228, 1277), (1313, 1371), (1435, 1495))
    for top, fill, title, color in (
        (269, ROSE, '非链特异组装 · 两基因被拼成一条', CORAL),
        (509, SKY, '链特异性文库 + 蛋白边界 · 分开建模', BLUE),
    ):
        s.rect(845, top, 673, 208, fill, r=11)
        s.text(866, top+34, title, 22, color, weight=700)
        s.rect(overlap[0], top+58, overlap[1]-overlap[0], 113, SAND, r=4)
    center(s, 1191, 353, '重叠窗口', 16, TE_INK, 700)
    track(s, 392, (*forward_cds[:2], (1105, 1277), *reverse_cds[1:]), CORAL)
    s.line(880, 428, 1492, 428, CORAL, 1.8, arrow=True)
    center(s, 1186, 457, '错误模型 · 单一转录方向', 17, TE_INK, 700)
    track(s, 605, forward_cds, BLUE)
    s.line(1154, 605, 1228, 605, BLUE, 7)
    s.line(881, 579, 1141, 579, BLUE, 1.6, arrow=True)
    track(s, 658, reverse_cds, TEAL)
    s.line(1228, 658, 1154, 658, TEAL, 7)
    s.line(1489, 683, 1239, 683, TEAL, 1.6, arrow=True)
    s.text(868, 684, '基因 1（+）', 17, BLUE, weight=700)
    s.text(1492, 580, '基因 2（−）', 17, TEAL, 'end', 700)
    card(s, 845, 735, 673, 85, MINT, '3′ UTR 可重叠，CDS 边界分属两个基因',
         ('同向紧邻时，再用全长转录本确认各自的转录末端。',))
    s.foot('CDS = 编码序列；UTR = 非翻译区；HMM = 隐马尔可夫模型。坐标和结构为教学示意。')
    s.model(dict(coordinate_system='schematic SVG x', transcript_exons=transcribed, cds_intervals=cds,
                 candidate_ab_initio_exons=novel, evidence=[
                     dict(source=['RNA-seq', 'Iso-seq'], support=['splice', 'UTR'],
                          blind_spot='low expression or unsampled tissue'),
                     dict(source='OrthoDB', support='CDS', boundary_review_tool='miniprot',
                          blind_spot='species-specific genes'),
                     dict(source=['GeneMark-ETP', 'AUGUSTUS'], training='species-specific',
                          tool_for_model_selection='TSEBRA')],
                 fusion=dict(utr_3prime_overlap=overlap, true_cds=[forward_cds, reverse_cds],
                             strands=['+', '-'], orientation_examples=['convergent', 'same-strand'],
                             unstranded_gene_count=1, corrected_gene_count=2,
                             resolution=['stranded RNA-seq', 'protein boundaries', 'full-length transcripts'])))
    return s.save()


def annotation_qc():
    s = SVG('06-03-annotation-qc-busco-and-aed.svg', '注释质控要同时看完整度和证据支撑',
            '以同一谱系 BUSCO 比较组装与代表蛋白，再用 AED 和单外显子比例定位异常。', 941)
    pair(s, 678, ('BUSCO 完整度与异构体重复', 'C = 完整（单拷贝 + 重复）；D = 完整且重复'),
         ('AED 累积分布与 TE 污染告警', 'AED = 0 表示预测与证据吻合；AED = 1 表示无证据支持'))
    genome_c, longest_c, isoforms_d = 97, 82, 35
    healthy_min, healthy_c, healthy_d = 95, 96, 3
    busco_rows = (
        ('基因组模式', 'C', genome_c, BLUE),
        ('全异构体蛋白', 'D', isoforms_d, CORAL),
        ('每基因最长蛋白', 'C', longest_c, BLUE),
        ('健康代表蛋白', 'C', healthy_c, TEAL),
        ('', 'D', healthy_d, CORAL),
    )
    start, width = 283, 394
    for tick in (0, 25, 50, 75, 100):
        x = start+tick*width/100
        s.line(x, 313, x, 323, MUTED, 1)
        center(s, x, 302, str(tick), 17, MUTED)
    s.line(start, 323, start+width, 323, GRID, 1)
    s.line(start, 323, start, 617, GRID, 1)
    s.text(714, 302, '%', 17, MUTED)
    for y, (label, metric, value, color) in zip((350, 413, 476, 552, 602), busco_rows):
        s.text(86, y+7, label, 20, INK, weight=700)
        s.rect(start, y-12, width*value/100, 24, color, r=3)
        s.text(start+width*value/100+10, y+7, f'{metric} {value}%', 17, color, weight=700)
    card(s, 84, 648, 669, 151, SKY, 'C 由 97% 降至 82%（−15 个百分点）',
         ('同谱系、每基因取最长蛋白，排除多异构体造成的虚高 D。',
          '完整度仍偏低时，回查漏注与截短。',
          f'常见物种参考示例：C ≥ {healthy_min}%，D 低。'), BLUE)

    # A synthetic empirical CDF, including the left limit and jump at AED = 1.
    healthy = ((0, 4), (.08, 29), (.17, 54), (.28, 73), (.39, 85),
               (.5, 92), (.62, 95), (.78, 97), (.9, 98), (1, 100))
    polluted = ((0, 0), (.1, 6), (.21, 13), (.32, 23), (.44, 35),
                (.5, 42), (.63, 49), (.76, 57), (.91, 62), (1, 100))
    cutoff, warning = .5, 30
    key(s, 850, 275, '健康注释（示意）', TEAL)
    key(s, 1200, 275, 'TE 污染（示意）', CORAL, '9 5')
    x, y = axes(s, 950, 347, 502, 287, (0, .25, .5, .75, 1), (0, 25, 50, 75, 100),
                1.09, 105, '注释编辑距离  AED', '累积基因比例（%）')
    s.line(x(cutoff), y(0), x(cutoff), y(100), MUTED, 1.5, dash='4 5')
    for values, color, dash in ((healthy, TEAL, None), (polluted, CORAL, '9 5')):
        steps = [(x(0), y(0))]
        previous = 0
        for aed, cumulative in values:
            steps.extend(((x(aed), y(previous)), (x(aed), y(cumulative))))
            previous = cumulative
        s.poly(steps, color, 3.1, stroke_dasharray=dash)
        fraction = dict(values)[cutoff]
        s.circle(x(cutoff), y(fraction), 5.6, color, '#FFFFFF', 1.5)
        s.text(x(cutoff)+15, y(fraction)+21, f'{fraction}%', 18, color, weight=700)
    s.text(x(1)-14, y(76), 'AED = 1 跃升', 17, TE_INK, 'end', 700)
    card(s, 845, 720, 673, 91, ROSE, f'常见物种参考示例 · 单外显子基因 > {warning}%',
         ('健康注释通常有 85%–90% 以上的基因达到 AED ≤ 0.5。',), TE_INK)
    s.foot('BUSCO 与 AED 均为教学情景。单外显子比例受谱系和注释口径影响，应结合转座子和证据轨道核查。')
    s.model(dict(example_type='teaching', busco=dict(genome_complete_percent=genome_c,
                 all_isoforms_duplicated_percent=isoforms_d, longest_protein_complete_percent=longest_c,
                 complete_drop_pp=genome_c-longest_c, healthy_complete_reference_gte_percent=healthy_min,
                 reference_scope='illustrative reference for commonly studied species',
                 healthy_complete_example_percent=healthy_c, healthy_duplicated_example_percent=healthy_d,
                 selection='longest protein per gene'),
                 aed=dict(domain=[0, 1], health_cutoff=cutoff, healthy_target_percent=[85, 90],
                          healthy_example_at_cutoff_percent=dict(healthy)[cutoff],
                          polluted_example_at_cutoff_percent=dict(polluted)[cutoff],
                          healthy_cdf_percent=healthy, polluted_cdf_percent=polluted,
                          polluted_mass_at_1_percent=polluted[-1][1]-polluted[-2][1]),
                 mono_exonic=dict(comparison='>', warning_percent=warning,
                                  reference_scope='illustrative reference for commonly studied species')))
    return s.save()


def synteny():
    s = SVG('06-04-synteny-dotplot-and-rearrangements.svg', '共线性点图揭示重排与复制深度',
            'MCScanX 按基因顺序连接同源锚点，AnchorWave 用保守 CDS 锚点引导碱基级比对。', 965)
    pair(s, 702, ('MCScanX / JCVI · 基因顺序点图', '每点为一对共线锚基因，横轴为参考，纵轴为目标'),
         ('在富 TE 区间恢复碱基级比对', '同一对基因组窗口，目标基因组的 TE 插入拉大了锚点间距'))
    # Coordinates in normalized genomic order. Chromosome boundaries are explicit.
    collinear = [(v, v) for v in range(7, 97, 4)]
    flanks = [(v, v) for v in (*range(7, 35, 4), *range(69, 97, 4))]
    inverted = [(v, 102-v) for v in range(35, 70, 3)]
    stable = [(v, v) for v in (*range(7, 27, 4), *range(53, 63, 4), *range(87, 97, 4))]
    moved = [(v, v+38) for v in range(27, 46, 3)] + [(v, v-38) for v in range(65, 84, 3)]
    wgd = [(v, 6+.37*v) for v in range(8, 95, 4)], [(v, 57+.37*v) for v in range(8, 95, 4)]
    plots = (
        ('1:1 保守共线', '锚基因顺序连续', ((collinear, TEAL),), (), ()),
        ('倒位  Inversion', '反斜率穿过预期对角线', ((flanks, BLUE), (inverted, CORAL)), (), ()),
        ('易位  Translocation', '两条染色体互换锚点区段', ((stable, BLUE), (moved, CORAL)), (50,), (50,)),
        ('1:2 WGD 指纹', '两个目标区块与参考共线', ((wgd[0], TEAL), (wgd[1], BLUE)), (), (50,)),
    )
    for i, (title, note, series, xbreaks, ybreaks) in enumerate(plots):
        left, top = 111+(i % 2)*350, 310+(i // 2)*260
        w, h = 256, 173
        center(s, left+w/2, top-16, title, 20, INK, 700)
        s.rect(left, top, w, h, '#FFFFFF', GRID, r=0)
        for fraction in (.25, .5, .75):
            px, py = left+w*fraction, top+h*(1-fraction)
            s.line(px, top, px, top+h, GRID, .7)
            s.line(left, py, left+w, py, GRID, .7)
        for value in xbreaks:
            px = left+w*value/100
            s.line(px, top, px, top+h, MUTED, 1.4, dash='5 4')
        for value in ybreaks:
            py = top+h*(1-value/100)
            s.line(left, py, left+w, py, MUTED, 1.4, dash='5 4')
        if i == 1:
            s.line(left+.34*w, top+.66*h, left+.69*w, top+.31*h, MUTED, 1.5, dash='4 4')
        for points, color in series:
            for gx, gy in points:
                s.circle(left+w*gx/100, top+h*(1-gy/100), 3.3, color)
        center(s, left+w/2, top+h+29, note, 17, MUTED)
        if ybreaks:
            for frac, label in ((.25, 'B₂'), (.75, 'B₁')):
                s.text(left-7, top+frac*h+6, label, 15, MUTED, 'end')
        if xbreaks:
            for frac, label in ((.25, 'A₁'), (.75, 'A₂')):
                center(s, left+frac*w, top+h+50, label, 15, MUTED)

    ref = ((945, 991), (1155, 1201), (1360, 1406))
    target = ((945, 991), (1225, 1271), (1442, 1488))
    insertions = ((1018, 1087), (1100, 1191), (1313, 1401))
    for top, title, color in ((268, '核酸直比 · minimap2 / MUMmer', CORAL),
                              (480, 'CDS 锚定 + Wavefront · AnchorWave', TEAL)):
        s.rect(845, top, 673, 194, ROSE if color == CORAL else MINT, r=10)
        s.text(866, top+33, title, 21, color, weight=700)
        y_ref, y_target = top+79, top+152
        s.text(866, y_ref+5, '参考', 17, MUTED)
        s.text(866, y_target+5, '目标', 17, MUTED)
        for y in (y_ref, y_target):
            s.line(936, y, 1500, y, '#A6B6C3', 2)
        for i, ((a, b), (c, d)) in enumerate(zip(ref, target)):
            if color == TEAL or i in (0, 2):
                s.path(f'M {a} {y_ref+9} L {b} {y_ref+9} L {d} {y_target-9}'
                       f' L {c} {y_target-9} Z', 'none', 0, SKY, opacity='.88')
                s.line((a+b)/2, y_ref+10, (c+d)/2, y_target-10, BLUE, 1.5)
        if color == TEAL:
            for i in range(len(ref)-1):
                start, end = ref[i][1], ref[i+1][0]
                target_start, target_end = target[i][1], target[i+1][0]
                s.path(f'M {start} {y_ref+10} L {end} {y_ref+10} L {target_end} {y_target-10}'
                       f' L {target_start} {y_target-10} Z', 'none', 0, '#D0E7E3')
                s.line((start+end)/2, y_ref+11, (target_start+target_end)/2, y_target-11,
                       TEAL, 1.5, dash='5 4')
        else:
            center(s, 1178, top+119, '富重复区中间断链', 18, TE_INK, 700)
        track(s, y_ref, ref, BLUE, height=17, join=False)
        track(s, y_target, target, BLUE, height=17, join=False)
        track(s, y_target, insertions, GOLD, height=12, join=False)
    rect_key(s, 853, 709, '保守 CDS', BLUE)
    rect_key(s, 1073, 709, '目标额外 TE 序列', GOLD)
    rect_key(s, 1310, 709, '锚间对齐区间', '#D0E7E3')
    s.rect(845, 739, 673, 99, SKY, r=11)
    s.text(865, 771, '存在 / 缺失变异（PAV）', 21, BLUE, weight=700)
    s.text(865, 805, '额外插入对应参考侧缺口。', 17, INK)
    aligned_flanks = ((1225, 1281), (1418, 1474))
    gap = (1281, 1418)
    for y, label in ((772, '参考'), (805, '目标')):
        s.text(1208, y+6, label, 16, MUTED, 'end')
        track(s, y, aligned_flanks, TEAL, height=12, join=False)
    s.line(gap[0], 772, gap[1], 772, MUTED, 2, dash='5 5')
    track(s, 805, (gap,), GOLD, height=12, join=False)
    s.foot('点图和区间均为示意。1:2 是目标谱系 WGD 的候选信号，应核查多个同源区块与外群。')
    s.model(dict(dotplots=dict(units='normalized gene order', x='reference', y='target',
                               collinearity=dict(depth=[1, 1], anchors=collinear),
                               inversion=dict(flanks=flanks, inverted=inverted,
                                              expected_diagonal=[34, 69]),
                               translocation=dict(kind='reciprocal', x_chr_boundaries=[50], y_chr_boundaries=[50],
                                                  retained=stable, moved=moved),
                               wgd=dict(depth=[1, 2], target_chr_boundaries=[50], copies=wgd)),
                 gene_order_tools=['MCScanX', 'JCVI'], alignment=dict(
                     coordinate_system='schematic SVG x', nucleotide_mappers=['minimap2', 'MUMmer'],
                     nucleotide_mapper_anchor_indices=[0, 2], anchorwave_anchor_indices=[0, 1, 2],
                     reference_cds=ref, target_cds=target, target_te_insertions=insertions,
                     anchorwave_method='CDS anchors + inter-anchor wavefront alignment',
                     variant='PAV', alignment_gap_example=dict(reference='gap', target='TE insertion',
                                                               svg_interval=gap))))
    return s.save()


def ks_saturation():
    s = SVG('06-04-ks-distribution-wgd-and-saturation.svg', '从共线锚点的 Ks 峰到 WGD 年代',
            '锚点筛选凸显复制峰。多重替换使久远分化的观测差异接近上限。', 963)
    pair(s, 699, ('共线锚点的 Ks 分布', '密度为教学模型。虚线混入了近零的非共线串联对。'),
         ('JC69 核苷酸模型的多重命中校正', 'd = −¾ ln(1 − 4p/3)，定义域为 0 ≤ p < 0.75'))
    peak, rate = .60, 1e-8
    age_years = peak/(2*rate)
    sigma, tandem_scale, tandem_fraction = .12, .09, .55

    def anchor_density(ks):
        area = sigma*math.sqrt(math.tau)*(1+math.erf(peak/(sigma*math.sqrt(2))))/2
        return math.exp(-.5*((ks-peak)/sigma)**2)/area

    def mixed_density(ks):
        return (1-tandem_fraction)*anchor_density(ks) + tandem_fraction*math.exp(-ks/tandem_scale)/tandem_scale

    key(s, 85, 274, '共线锚点', TEAL)
    key(s, 311, 274, '混入非共线串联对', CORAL, '10 6')
    x, y = axes(s, 132, 349, 586, 287, (0, .3, .6, .9, 1.2, 1.5, 1.8, 2), (0, 2, 4, 6),
                2.04, 6.7, '同义替换距离  Ks', '概率密度')
    peak_y = y(anchor_density(peak))
    s.line(x(peak), peak_y, x(peak), y(0), TEAL, 1.5, dash='5 5')
    samples = [i/150 for i in range(301)]
    s.poly([(x(v), y(anchor_density(v))) for v in samples], TEAL, 3.6)
    s.poly([(x(v), y(mixed_density(v))) for v in samples], CORAL, 3.1, stroke_dasharray='10 6')
    s.circle(x(peak), peak_y, 5.5, TEAL, '#FFFFFF', 1.6)
    center(s, x(peak), peak_y-34, 'WGD 峰  Ks = 0.60', 19, TEAL, 700)
    s.text(x(.25), y(5.25), '近零峰 · 串联噪底', 18, TE_INK, weight=700)
    card(s, 84, 730, 668, 93, MINT, f'T = Ks / (2r) = 0.60 / (2 × 10⁻⁸) = {age_years/1e6:.1f} Mya',
         ('r = 1 × 10⁻⁸ 次替换 / 位点 / 年；两个谱系各自积累替换。',))

    def jc_distance(p):
        return -.75*math.log1p(-4*p/3)

    p_values = (.10, .30, .50, .70)
    coordinates = [(p, jc_distance(p)) for p in p_values]
    asymptote, ymax = .75, 3.6
    key(s, 850, 274, 'p → 0.75 时 JC69 核苷酸距离发散', CORAL, '7 5')
    x, y = axes(s, 911, 349, 580, 242, (0, .1, .3, .5, .7), (0, 1, 2, 3),
                .8, ymax, '观测位点差异比例  p', '校正替换距离  d（每位点）')
    s.rect(x(asymptote), y(ymax), x(.8)-x(asymptote), y(0)-y(ymax), ROSE, r=0)
    s.line(x(asymptote), y(0), x(asymptote), y(ymax), CORAL, 2.2, dash='7 5')
    s.text(x(asymptote)-12, 337, 'p = 0.75', 18, TE_INK, 'end', 700)
    p_limit = .75*(-math.expm1(-ymax/.75))
    grid = [p_limit*i/350 for i in range(351)]
    s.poly([(x(p), y(jc_distance(p))) for p in sorted([*grid, *p_values])], BLUE, 3.5)
    for p, d in coordinates:
        s.circle(x(p), y(d), 5.8, BLUE, '#FFFFFF', 1.5)
    table(s, (846, 1060, 1174, 1288, 1402, 1517), 673, 34,
          ('观测差异 p', *(f'{p:.2f}' for p in p_values)),
          [('校正距离 d', *(f'{d:.4f}' for _, d in coordinates))])
    card(s, 845, 760, 673, 76, ROSE, 'Ks = 1.5–2.0 为饱和的经验警戒区间',
         ('高 Ks 对噪声敏感。软件截断可在 Ks = 2.0 或 5.0 堆出假峰。',), TE_INK)
    s.foot('p = 0.75 是 JC69 核苷酸模型的边界，密码子模型的 Ks 无此硬上限。实际 Ks 警戒范围随数据和模型而变。')
    s.model(dict(ks_peak=peak, substitution_rate_per_site_per_year=rate, age_formula='Ks/(2*r)',
                 denominator=2*rate, age_years=age_years, age_mya=age_years/1e6,
                 illustrative_density=dict(ks_range=[0, 2], syntenic='normal truncated below zero',
                                           syntenic_mean=peak, syntenic_sd=sigma,
                                           tandem='exponential', tandem_scale=tandem_scale,
                                           mixture_tandem_fraction=tandem_fraction),
                 jc=dict(model='JC69 nucleotide model', formula='-0.75*ln(1-4*p/3)', p_asymptote=asymptote,
                         p_domain=dict(min=0, max_exclusive=asymptote),
                         points=[(p, round(d, 4)) for p, d in coordinates],
                         points_unrounded=coordinates, plotted_d_max=ymax),
                 ks_saturation_warning=[1.5, 2.0], ks_warning_context='empirical, varies with data and model',
                 jc_boundary_is_codon_model_ks_cap=False, example_ks_caps=[2.0, 5.0]))
    return s.save()


def duplication():
    s = SVG('06-04-gene-duplication-ohnolog-vs-tandem.svg', '重复基因的染色体位置与演化命运',
            'WGD 保留成对共线副本，局部复制则在同一位点形成可扩缩的串联阵列。', 930)
    pair(s, 668, ('Ohnolog 与 Tandem 的基因组位置', '同色与同字母标示同源关系'),
         ('从两个副本到四种常见结局', '小色块表示祖先功能或后来获得的功能'))
    positions = ((203, 267), (353, 417), (512, 576), (651, 715))
    offset = -29
    colors = (BLUE, TEAL, GOLD, BLUE)
    s.rect(84, 269, 669, 273, SKY, r=11)
    s.text(105, 305, 'WGD · 两段共线副块', 23, BLUE, weight=700)
    s.text(106, 357, '副块 1', 18, MUTED)
    s.text(106, 432, '副块 2', 18, MUTED)
    duplicated = [(a+offset, b+offset) for a, b in positions]
    for y, intervals in ((352, positions), (427, duplicated)):
        for (_, a), (b, _) in zip(((160, 160), *intervals), (*intervals, (728, 728))):
            s.line(a, y, b, y, '#B1C4D4', 2)
    for (start, end), color, letter in zip(positions, colors, 'ABCD'):
        low_start, low_end = start+offset, end+offset
        s.path(f'M {start} 366 L {end} 366 L {low_end} 413 L {low_start} 413 Z',
               'none', 0, color, opacity='.20')
        for y, a, b in ((352, start, end), (427, low_start, low_end)):
            s.rect(a, y-15, b-a, 30, color, r=3)
            center(s, (a+b)/2, y+6, letter, 17, '#FFFFFF', 700)
    s.text(103, 490, '剂量平衡有利于成对保留复合体亚基或核心转录因子。', 18, INK)
    s.text(103, 522, '只丢一侧可能打破化学计量平衡，降低适合度甚至致死。', 18, INK)

    s.rect(84, 559, 669, 235, SAND, r=11)
    s.text(105, 596, 'Tandem · 同一染色体上的相邻复制', 22, GOLD, weight=700)
    cluster = ((298, 353), (358, 413), (418, 473), (478, 533))
    for a, b in ((138, 163), (230, 298), (353, 358), (413, 418), (473, 478),
                 (533, 604), (663, 698)):
        s.line(a, 665, b, 665, '#B8AE98', 2)
    for start, end in ((163, 230), (604, 663)):
        s.rect(start, 651, end-start, 28, BLUE, r=3)
    for i, (start, end) in enumerate(cluster, 1):
        s.rect(start, 648, end-start, 34, GOLD, r=3)
        center(s, (start+end)/2, 671, f'X{i}', 17, '#FFFFFF', 700)
    s.line(cluster[0][0], 697, cluster[-1][1], 697, GOLD, 1.7)
    for x in (cluster[0][0], cluster[-1][1]):
        s.line(x, 691, x, 697, GOLD, 1.7)
    center(s, 415, 723, '同一位点的局部串联簇', 17, GOLD, 700)
    s.text(105, 763, 'NLR、P450 与嗅觉受体等家族可局部扩增或收缩。', 19, INK)

    outcomes = (
        ('保守保留', '两个副本维持祖先功能', ('AB', 'AB')),
        ('亚功能化', '两个副本分担祖先功能', ('A', 'B')),
        ('新功能化', '一个副本获得新功能', ('AB', 'C')),
        ('假基因化', '一个副本失去功能', ('AB', '')),
    )
    for i, (title, note, functions) in enumerate(outcomes):
        x0, y0 = 845+(i%2)*343, 270+(i//2)*167
        s.rect(x0, y0, 330, 147, (MINT, SKY, SAND, ROSE)[i], r=10)
        s.text(x0+18, y0+33, title, 22, (TEAL, BLUE, GOLD, TE_INK)[i], weight=700)
        s.text(x0+18, y0+64, note, 17, INK)
        for j, features in enumerate(functions):
            x = x0+20+j*149
            s.rect(x, y0+85, 141, 45, '#FFFFFF', GRID, r=6)
            center(s, x+25, y0+114, f'{j+1}', 16, MUTED, 700)
            if not features:
                s.line(x+66, y0+108, x+116, y0+108, CORAL, 2.5, dash='4 4')
            for k, symbol in enumerate(features):
                left = x+49+k*40
                color = {'A': BLUE, 'B': TEAL, 'C': GOLD}[symbol]
                s.rect(left, y0+93, 31, 29, color, r=4)
                center(s, left+15.5, y0+113, symbol, 16, '#FFFFFF', 700)
    rect_key(s, 850, 621, '祖先功能 A', BLUE)
    rect_key(s, 1018, 621, '祖先功能 B', TEAL)
    rect_key(s, 1186, 621, '新功能 C', GOLD)
    key(s, 1350, 621, '功能丢失', CORAL, '4 4')
    s.rect(845, 648, 673, 145, ROSE, r=11)
    s.text(866, 683, '短读长组装可把串联副本坍缩成一份', 21, TE_INK, weight=700)
    s.text(867, 718, '真实串联簇', 17, INK)
    track(s, 748, ((869, 914), (921, 966), (973, 1018), (1025, 1070)), GOLD, join=False)
    s.line(1112, 748, 1219, 748, MUTED, 1.6, arrow=True)
    s.text(1260, 718, '组装中少报拷贝', 17, INK)
    track(s, 748, ((1261, 1306),), GOLD, join=False)
    s.foot('WGD = 全基因组复制。四种结局以祖先具有 A、B 两项功能为例；图中拷贝数与位置为示意。')
    s.model(dict(ohnolog=dict(origin='WGD', collinear_blocks=2, ordered_homologs=list('ABCD'),
                             matched_intervals=[positions, duplicated],
                             favored_retention='dosage balance',
                             examples=['complex subunit', 'transcription factor']),
                 tandem=dict(origin='local duplication', chromosomes=1, locus_count=1,
                             examples=['NLR', 'P450', 'olfactory receptors'], example_intervals=cluster),
                 outcomes=[dict(name=name, ancestor='AB', copies=functions)
                           for name, (_, _, functions) in zip(
                               ('conserved retention', 'subfunctionalization', 'neofunctionalization',
                                'pseudogenization'), outcomes)],
                 short_read_collapse=dict(example_true_copies=len(cluster), example_assembled_copies=1)))
    return s.save()


FIGURES = (mask_repeats, braker_evidence, annotation_qc, synteny, ks_saturation, duplication)


def audit(paths, report):
    from validate_popgen_figures import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='evo-g34-preview-'))
    results = [audit_svg(path, ET.parse(path).getroot(), preview_dir=preview_dir) for path in paths]
    keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    passed = True
    for result in results:
        counts = {key: len(result[key]) for key in keys}
        passed = passed and result['xml_valid'] and not any(counts.values())
        print(f"{result['file']} xml_valid={result['xml_valid']} "
              + ' '.join(f'{key}={count}' for key, count in counts.items()))
    payload = dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir), figures=results)
    report.write_text(json.dumps(payload, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(f'Audit report: {report}\nPNG previews: {preview_dir}')
    return passed


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a JSON geometry report')
    args = parser.parse_args()
    paths = [plot() for plot in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit) else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
