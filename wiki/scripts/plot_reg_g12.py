#!/usr/bin/env python3
"""Build the six teaching SVGs for regulation and splicing chapters 01–02.

    /usr/bin/python3 scripts/plot_reg_g12.py --audit /tmp/reg-g12-audit.json
"""
from argparse import ArgumentParser
from fractions import Fraction
import json
import math
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

from plot_omics_g12 import C, ROOT, SVG as OmicsSVG, axes, card, center, key, pair, table

OUT = ROOT / '07-转录调控网络剪接与因果推断/assets'
TEAL, BLUE, CORAL, GOLD, PURPLE = (C[key] for key in ('teal', 'blue', 'coral', 'gold', 'purple'))
INK, MUTED, GRID = (C[key] for key in ('ink', 'muted', 'grid'))
MINT, SKY, ROSE, SAND = '#E8F3F0', '#EBF1F7', '#F7ECE8', '#F6F0E3'
WHITE = '#FFFFFF'


class SVG(OmicsSVG):
    def save(self):
        path = OUT / self.name
        ET.indent(self.root, space='  ')
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def soft_threshold():
    s = SVG('07-01-wgcna-signed-vs-unsigned-beta.svg', 'WGCNA 的软阈值与相关方向',
            '选幂次时兼顾无尺度拟合和连接度；邻接函数决定强负相关是否保留。', 925)
    pair(s, 658, ('扫描软阈值 β', '示意网格 β = 1–20（整数），展示 pickSoftThreshold 的选幂思路'),
         ('同一幂次下的邻接权重', '固定 β = 6，用相关系数 r 计算单条边的权重 a'))

    powers = list(range(1, 21))
    fit = [.18, .28, .36, .44, .49, .55, .61, .66, .71, .75,
           .78, .81, .83, .86, .88, .895, .903, .911, .917, .921]
    mean_k = [round(500 * .77**(power - 1), 2) for power in powers]
    threshold = .85
    first_power = next(power for power, score in zip(powers, fit) if score >= threshold)
    px, py, pw, ph = 144, 332, 540, 290
    x, y_fit = axes(s, px, py, pw, ph, (1, 5, 10, 14, 20),
                    (0, .25, .5, .75, 1), 20, 1, '软阈值幂次 β', '无尺度拟合 R²', xmin=1)
    y_k = lambda value: py + ph * (1 - value / 500)
    s.text(px + pw, py - 26, '平均连接度 ⟨k⟩', 18, BLUE, 'end')
    s.line(px + pw, py, px + pw, py + ph, BLUE)
    for tick in (0, 125, 250, 375, 500):
        y = y_k(tick)
        s.line(px + pw, y, px + pw + 6, y, BLUE)
        s.text(px + pw + 13, y + 6, tick, 17, BLUE)
    s.line(px, y_fit(threshold), px + pw, y_fit(threshold), GOLD, 1.8, dash='7 5')
    s.line(x(first_power), py, x(first_power), py + ph, MUTED, 1.4, dash='4 5')
    s.poly([(x(power), y_fit(score)) for power, score in zip(powers, fit)], TEAL, 3.6)
    s.poly([(x(power), y_k(k)) for power, k in zip(powers, mean_k)], BLUE, 3.6, stroke_dasharray='8 5')
    for power, score in zip(powers, fit):
        s.circle(x(power), y_fit(score), 3, TEAL)
    s.circle(x(first_power), y_fit(fit[first_power - 1]), 7, TEAL, WHITE, 1.8)
    key(s, 147, 273, 'R²', TEAL)
    key(s, 290, 273, '平均连接度', BLUE, '8 5')
    key(s, 503, 273, '参考 R² = 0.85', GOLD, '7 5')
    card(s, 82, 710, 672, 84, MINT, '示意中 β = 14 首次达到 R² ≥ 0.85',
         ('从达标的较小幂次中，检查平均连接度是否仍足够。',))

    beta = 6
    unsigned = lambda r: abs(r)**beta
    signed = lambda r: ((1 + r) / 2)**beta
    anchor_r = (-.9, .9)
    key(s, 900, 273, 'unsigned  |r|⁶', BLUE, '8 5')
    key(s, 1204, 273, 'signed  [(1 + r) / 2]⁶', TEAL)
    x, y = axes(s, 905, py, 562, ph, (-1, -.5, 0, .5, 1), (0, .25, .5, .75, 1),
                1, 1, '相关系数 r', '邻接权重 a', xmin=-1)
    for r in anchor_r:
        s.line(x(r), py, x(r), py + ph, MUTED, 1.2, dash='4 5')
    r_grid = [i / 100 for i in range(-100, 101)]
    for transform, color, dash in ((unsigned, BLUE, '8 5'), (signed, TEAL, None)):
        s.poly([(x(r), y(transform(r))) for r in r_grid], color, 3.6, stroke_dasharray=dash)
        for r in anchor_r:
            s.circle(x(r), y(transform(r)), 6.5, color, WHITE, 1.7)
    table(s, (846, 1032, 1268, 1518), 704, 34, ('锚点 r', 'unsigned', 'signed'),
          [('−0.9', f'{unsigned(-.9):.4f}', '1.56 × 10⁻⁸'),
           ('+0.9', f'{unsigned(.9):.4f}', f'{signed(.9):.4f}')], highlights=(0,))
    s.foot('左图扫描为示意，正文模板用 1–10 及 12–24（步长 2）。R² 读左轴，平均连接度读右轴。')
    s.model(dict(
        soft_threshold=dict(schematic=True, powers=powers, scale_free_r2=fit, mean_connectivity=mean_k,
                            r2_threshold=threshold, first_power_meeting_threshold=first_power),
        adjacency=dict(beta=beta, r_range=[-1, 1], r_grid=r_grid,
                       unsigned_formula='abs(r)^beta', signed_formula='((1+r)/2)^beta',
                       anchors=[dict(r=r, unsigned=unsigned(r), signed=signed(r)) for r in anchor_r])))
    return s.save()


def tom_and_hub():
    s = SVG('07-01-tom-clustering-and-hub-genes.svg', '从共享邻居到模块枢纽候选',
            'TOM 量化邻域重叠；模块成员度与性状相关性共同决定模块内候选基因的优先级。', 925)
    pair(s, 658, ('TOM 的四节点手算', '边宽反映邻接权重，节点 4 的三条虚线边权均为 0.05'),
         ('模块成员度与性状关联', '模块内基因示意，每点代表一个基因'))

    nodes = {1: (158, 368), 2: (459, 368), 3: (309, 512), 4: (690, 482)}
    weights = {(1, 2): .8, (1, 3): .7, (2, 3): .6, (1, 4): .05, (2, 4): .05, (3, 4): .05}
    labels = {(1, 2): (309, 353), (1, 3): (207, 470), (2, 3): (411, 471),
              (1, 4): (440, 270), (2, 4): (574, 409), (3, 4): (560, 518)}
    for edge, weight in weights.items():
        a, b = edge
        color = TEAL if b != 4 else MUTED
        if edge == (1, 4):
            s.path('M 169 355 C 258 251 653 236 687 465', color, 1.6, stroke_dasharray='5 6')
        else:
            x0, y0 = nodes[a]
            x1, y1 = nodes[b]
            margin = 17 / math.hypot(x1 - x0, y1 - y0)
            dx, dy = margin * (x1 - x0), margin * (y1 - y0)
            s.line(x0 + dx, y0 + dy, x1 - dx, y1 - dy, color, 1.4 + 8 * weight,
                   dash='5 6' if b == 4 else None)
        center(s, *labels[edge], f'{weight:g}', 18, color, 700)
    for node, (x, y) in nodes.items():
        fill, color = (MINT, TEAL) if node != 4 else (C['pale'], MUTED)
        s.rect(x - 18, y - 18, 36, 36, fill, color, r=16, stroke_width=1.8)
        center(s, x, y + 7, node, 21, color, 700)
    degrees = [round(sum(value for edge, value in weights.items() if node in edge), 2) for node in nodes]
    shared = weights[1, 3] * weights[2, 3] + weights[1, 4] * weights[2, 4]
    numerator = shared + weights[1, 2]
    denominator = min(degrees[:2]) + 1 - weights[1, 2]
    tom = numerator / denominator
    table(s, (82, 224, 357, 490, 623, 754), 552, 34, ('节点', '1', '2', '3', '4'),
          [('加权度 k', *(f'{k:.2f}' for k in degrees))])
    s.text(86, 651, f'l₁₂ = 0.70 × 0.60 + 0.05 × 0.05 = {shared:.4f}', 22, INK)
    card(s, 82, 677, 672, 134, MINT, f'TOM₁₂ = {numerator:.4f} / {denominator:.2f} = {tom:.4f}',
         (f'给定网络下共享邻居贡献 {shared:.4f}，共同增强拓扑重叠支撑。',
          '分子为 l₁₂ + a₁₂，分母为 min(k₁, k₂) + 1 − a₁₂。',
          '用 1 − TOM 做层次聚类，再动态剪枝得到模块。'))

    kme_cut, gs_cut = .8, .5
    px, py, pw, ph = 902, 327, 574, 306
    s.rect(px + pw*kme_cut, py, pw*(1-kme_cut), ph*(1-gs_cut), MINT, r=0)
    s.rect(px + pw*kme_cut, py + ph*(1-gs_cut), pw*(1-kme_cut), ph*gs_cut, SAND, r=0)
    x, y = axes(s, px, py, pw, ph, (0, .2, .4, .6, kme_cut, 1),
                (0, .25, gs_cut, .75, 1), 1, 1, '|MM| / |kME|', '|GS|')
    s.line(x(kme_cut), py, x(kme_cut), py + ph, MUTED, 1.8, dash='6 5')
    s.line(px, y(gs_cut), px + pw, y(gs_cut), MUTED, 1.8, dash='6 5')
    points = [
        ('background', MUTED, [(.07, .12), (.09, .41), (.11, .29), (.14, .54), (.16, .19),
                               (.18, .34), (.20, .42), (.22, .08), (.23, .69), (.27, .21),
                               (.30, .34), (.31, .54), (.33, .13), (.34, .42), (.37, .28),
                               (.40, .63), (.41, .39), (.45, .11), (.45, .26), (.48, .53),
                               (.50, .35), (.52, .22), (.55, .65), (.59, .45), (.60, .27),
                               (.62, .55), (.63, .17), (.66, .74), (.68, .32), (.70, .43),
                               (.73, .62), (.74, .26), (.77, .52)]),
        ('connected_low_gs', GOLD, [(.83, .22), (.85, .30), (.88, .15), (.90, .37), (.93, .23), (.96, .32)]),
        ('hub_candidate', TEAL, [(.83, .65), (.85, .77), (.87, .59), (.89, .84), (.92, .69),
                                 (.94, .90), (.96, .78), (.97, .64)]),
    ]
    for name, color, coords in points:
        for kme, gs in coords:
            s.circle(x(kme), y(gs), 4.4 if name == 'background' else 6.6, color, WHITE, 1.1)
    for start, color, label in ((850, MUTED, '左区 · 散乱背景'), (1018, GOLD, '右下 · 高连通非表型'),
                                (1266, TEAL, '右上 · 核心候选 Hub 基因')):
        s.circle(start + 7, 268, 5.6, color)
        s.text(start + 20, 275, label, 17, color, weight=700)
    card(s, 846, 711, 672, 83, SKY, '优先筛选  |kME| > 0.8 且 |GS| > 0.5',
         ('ME 为模块表达的 PC1，符号按模块整体表达方向统一对齐。',), BLUE)
    s.foot('左图为四节点邻接算例，aᵢᵢ = 0。右图阈值用于示例中的优先筛选；高 kME 与高 GS 本身只提供相关证据。')
    s.model(dict(
        tom=dict(nodes=list(nodes), edges=[dict(i=a, j=b, weight=w) for (a, b), w in weights.items()],
                 diagonal=0, k=degrees, k1=degrees[0], k2=degrees[1], l12=round(shared, 4),
                 numerator=round(numerator, 4), denominator=round(denominator, 2), tom12=tom),
        hub=dict(schematic=True, x='abs(kME)', y='abs(GS)', x_range=[0, 1], y_range=[0, 1],
                 kME_threshold=kme_cut, GS_threshold=gs_cut, comparator='>',
                 groups={name: coords for name, _, coords in points},
                 ME='PC1 aligned to module-wide expression direction')))
    return s.save()


def pearson_null_tail(n, cutoff):
    """Compute the exact two-sided Pearson-r null tail for the even n used here."""
    # The null density is proportional to (1-r²)^((n-4)/2). Integrate the
    # polynomial on [cutoff, 1] with rational arithmetic to avoid cancellation.
    degree = (n - 4) // 2
    coefficients = [Fraction((-1)**i * math.comb(degree, i), 2*i + 1) for i in range(degree + 1)]
    return float(sum(c * (1 - cutoff**(2*i + 1)) for i, c in enumerate(coefficients))
                 / sum(coefficients))


def sample_size_and_preservation():
    s = SVG('07-01-wgcna-sample-size-and-correlation-trap.svg', 'WGCNA 的三道检验：样本量、混杂与模块保守性',
            '随机抽样、选择基因和共同上游都能改变网络；独立队列检验模块能否重现。', 1020)
    pair(s, 751, ('小样本和 DEG 预筛改变构网基础', '先量化随机假相关，再比较筛选前后的度分布'),
         ('共表达的解释与外部验证', '因果方向需要独立证据，模块重现需要独立队列'))

    sample_sizes = (6, 20, 50)
    cutoff = Fraction(4, 5)
    probabilities = [pearson_null_tail(n, cutoff) for n in sample_sizes]
    probability_labels = ('5.60 × 10⁻²', '2.29 × 10⁻⁵', '3.18 × 10⁻¹²')
    s.text(83, 278, '独立正态基因对   P(|r| > 0.8)', 21, INK, weight=700)
    log_x = lambda exponent: 182 + 536 * (exponent + 13) / 13
    for n, p, label, y, color in zip(sample_sizes, probabilities, probability_labels,
                                     (335, 391, 447), (CORAL, BLUE, TEAL)):
        s.text(158, y + 6, f'N = {n}', 18, INK, 'end', 700)
        s.line(log_x(-13), y, log_x(0), y, GRID, 1.6)
        s.circle(log_x(math.log10(p)), y, 7, color, WHITE, 1.4)
        s.text(log_x(math.log10(p)) - 15 if n == 6 else log_x(math.log10(p)) + 15,
               y - 12, label, 18, color, 'end' if n == 6 else 'start', 700)
    for exponent, label in ((-12, '10⁻¹²'), (-9, '10⁻⁹'), (-6, '10⁻⁶'), (-3, '10⁻³'), (0, '1')):
        s.line(log_x(exponent), 467, log_x(exponent), 473, MUTED)
        center(s, log_x(exponent), 493, label, 17, MUTED)
    s.line(log_x(-13), 467, log_x(0), 467, MUTED)
    center(s, 450, 520, '单基因对零假设尾概率（对数刻度）', 17, MUTED)

    s.line(83, 541, 754, 541, GRID)
    s.text(83, 574, '只用 DEG 构网会重塑度分布', 21, INK, weight=700)
    key(s, 178, 607, '全转录组背景', TEAL)
    key(s, 415, 607, '仅保留 DEG', CORAL, '7 5')
    s.line(181, 632, 181, 773, MUTED)
    s.line(181, 773, 703, 773, MUTED)
    s.text(168, 658, 'log P(k)', 17, MUTED, 'end')
    s.text(703, 799, 'log k', 17, MUTED, 'end')
    degree_dist = [(0, .88), (.2, .72), (.4, .56), (.6, .41), (.8, .25), (1, .10)]
    deg_only = [(0, .26), (.2, .43), (.4, .62), (.6, .60), (.8, .39), (1, .06)]
    for points, color, dash in ((degree_dist, TEAL, None), (deg_only, CORAL, '7 5')):
        s.poly([(181 + 522*k, 773 - 138*density) for k, density in points], color, 3.6, stroke_dasharray=dash)
    s.text(83, 842, '按表达量或方差过滤，在全转录组背景中选择特征。', 19, INK)
    s.text(83, 875, '常规建议 N ≥ 15，推荐 N ≥ 20。', 19, MUTED)

    s.text(846, 278, '共同上游足以产生高权重边', 21, INK, weight=700)
    s.line(1115, 370, 1002, 430, PURPLE, 2.8, arrow=True)
    s.line(1250, 370, 1363, 430, PURPLE, 2.8, arrow=True)
    s.rect(1062, 303, 240, 63, SKY, r=11)
    center(s, 1182, 342, 'Confounder C', 23, PURPLE, 700)
    s.line(1009, 470, 1355, 470, TEAL, 9)
    for x0, label in ((928, 'A'), (1356, 'B')):
        s.rect(x0, 439, 80, 62, MINT, TEAL, r=12)
        center(s, x0 + 40, 478, label, 24, TEAL, 700)
    center(s, 1182, 446, 'WGCNA · 高权重无向边', 19, TEAL, 700)
    center(s, 1182, 535, '图中的 C 同时驱动 A 与 B；没有 A → B 直接调控。', 19, INK)

    s.line(846, 566, 1518, 566, GRID)
    s.text(846, 605, '独立队列  ·  modulePreservation()', 21, INK, weight=700)
    s.text(846, 641, '组合统计量 Z_summary 汇总网络密度和连接性的保守性。', 18, MUTED)
    bands = [('< 2', '缺乏保守证据', ROSE, CORAL),
             ('2–10', '弱至中度保守', SAND, GOLD),
             ('> 10', '强保守', MINT, TEAL)]
    for i, (bounds, label, fill, color) in enumerate(bands):
        left = 846 + 224*i
        s.rect(left, 669, 220, 107, fill, r=8)
        center(s, left + 110, 710, bounds, 26, color, 700)
        center(s, left + 110, 747, label, 19, INK)
    s.text(846, 820, '10 为边界，超过 10 才归为强保守。', 19, INK)
    s.text(846, 853, '并看 medianRank，辅助比较大小不同的模块。', 19, MUTED)
    s.foot('概率适用于一对独立、同分布正态基因表达向量。度分布曲线是概念示意；阈值带宽不代表统计量跨度。')
    s.model(dict(
        sample_size=dict(N=sample_sizes, absolute_r_cutoff=float(cutoff),
                         null='independent bivariate normal with correlation zero',
                         tail_probability=probabilities, axis='log10 probability'),
        degree_distribution=dict(schematic=True, axes=['log k', 'log P(k)'],
                                 transcriptome=degree_dist, deg_only=deg_only),
        confounding=dict(directed_edges=[['C', 'A'], ['C', 'B']],
                         wgcna_undirected_edge=['A', 'B'], direct_a_to_b=False),
        preservation=dict(metric='Z_summary', function='modulePreservation()',
                          lower_break=2, upper_break=10, bands=['<2', '2–10', '>10'],
                          band_labels=[label for _, label, _, _ in bands],
                          exact_10='boundary', auxiliary='medianRank')))
    return s.save()


def transcript(s, x, y, exons, accents, shared_junctions, color):
    """Draw one 5′ → 3′ transcript on a shared local coordinate system."""
    for (_, donor), (acceptor, _) in zip(exons, exons[1:]):
        midpoint = x + (donor + acceptor) / 2
        junction_color = MUTED if (donor, acceptor) in shared_junctions else color
        s.poly([(x + donor, y), (midpoint, y - 14), (x + acceptor, y)], junction_color, 2.2)
    for start, end in exons:
        s.rect(x + start, y - 8, end - start, 16, '#A8B7C4', r=2)
    for start, end in accents:
        s.rect(x + start, y - 8, end - start, 16, color, r=2)


def splicing_and_psi():
    s = SVG('07-02-splicing-types-and-psi-normalization.svg', '五类可变剪接与 PSI 有效长度校正',
            '外显子和剪接接点定义事件。两条路径的有效长度不同时，应比较单位长度的支持读段。', 980)
    pair(s, 710, ('五类剪接事件', '每行是同一个事件的两条路径，方向统一为 5′ → 3′'),
         ('rMATS 的外显子跳跃算例（JCEC）', '包含路径计接点和外显子体部，跳过路径只计跳接点'))

    events = [
        ('SE', '外显子跳跃',
         ([(0, 62), (160, 225), (390, 454)], [(160, 225)]),
         ([(0, 62), (390, 454)], [])),
        ('MXE', '互斥外显子',
         ([(0, 62), (118, 180), (390, 454)], [(118, 180)]),
         ([(0, 62), (264, 326), (390, 454)], [(264, 326)])),
        ('A5SS', '可变 5′ 供体',
         ([(0, 62), (140, 258), (390, 454)], [(210, 258)]),
         ([(0, 62), (140, 210), (390, 454)], [])),
        ('A3SS', '可变 3′ 受体',
         ([(0, 62), (200, 322), (390, 454)], [(200, 254)]),
         ([(0, 62), (254, 322), (390, 454)], [])),
        ('RI', '内含子滞留',
         ([(0, 62), (140, 454)], [(222, 390)]),
         ([(0, 62), (140, 222), (390, 454)], [])),
    ]
    event_models = {}
    origin = 283
    s.text(origin, 277, '5′', 17, MUTED)
    s.text(origin + 454, 277, '3′', 17, MUTED, 'end')
    s.line(origin + 34, 270, origin + 418, 270, MUTED, 1.3, arrow=True)
    for i, (event_id, name, path_one, path_two) in enumerate(events):
        top = 296 + i*103
        s.rect(81, top, 674, 95, '#F2F6F7' if i % 2 == 0 else WHITE, r=8)
        s.text(95, top + 38, event_id, 22, INK, weight=700)
        s.text(95, top + 68, name, 18, MUTED)
        first_exons, second_exons = path_one[0], path_two[0]
        first_junctions = {(a[1], b[0]) for a, b in zip(first_exons, first_exons[1:])}
        second_junctions = {(a[1], b[0]) for a, b in zip(second_exons, second_exons[1:])}
        shared = first_junctions & second_junctions
        transcript(s, origin, top + 37, *path_one, shared, TEAL)
        transcript(s, origin, top + 70, *path_two, shared, BLUE)
        event_models[event_id] = dict(path_1=first_exons, path_2=second_exons,
                                      alternative_bases_1=path_one[1], alternative_bases_2=path_two[1],
                                      constitutive_junctions=sorted(shared))
    s.rect(91, 827, 24, 13, '#A8B7C4', r=2)
    s.text(125, 840, '外显子', 17, MUTED)
    key(s, 238, 840, '共有接点', MUTED)
    key(s, 419, 840, '选择路径 1', TEAL)
    key(s, 592, 840, '选择路径 2', BLUE)

    inclusion, skipping = 40, 20
    inclusion_length, skipping_length = 200, 100
    i_density = inclusion / inclusion_length
    s_density = skipping / skipping_length
    psi = i_density / (i_density + s_density)
    naive = inclusion / (inclusion + skipping)
    table(s, (846, 1025, 1171, 1343, 1518), 273, 45, ('路径', '支持读段', '有效长度', '读段 / bp'),
          [('包含', f'I = {inclusion}', f'l_I = {inclusion_length} bp', f'{i_density:.2f}'),
           ('跳过', f'S = {skipping}', f'l_S = {skipping_length} bp', f'{s_density:.2f}')], highlights=(0, 1))
    s.text(850, 454, 'Ψ = (I / l_I) / [(I / l_I) + (S / l_S)]', 24, INK, weight=700)
    s.line(846, 476, 1518, 476, GRID)
    bar_left, bar_width = 850, 664
    for y, title, value, color, fill, equation in (
        (515, '有效长度校正', psi, TEAL, MINT,
         f'{i_density:.2f} / ({i_density:.2f} + {s_density:.2f})'),
        (632, '朴素计数比', naive, CORAL, ROSE,
         f'{inclusion} / ({inclusion} + {skipping})'),
    ):
        s.text(bar_left, y, title, 21, color, weight=700)
        s.text(bar_left + 180, y, equation, 20, INK)
        s.text(bar_left + bar_width, y, f'{value:.3f}', 31, color, 'end', 700)
        s.rect(bar_left, y + 18, bar_width, 28, fill, r=4)
        s.rect(bar_left, y + 18, bar_width * value, 28, color, r=4)
        s.text(bar_left, y + 69, '0', 17, MUTED)
        s.text(bar_left + bar_width, y + 69, '1', 17, MUTED, 'end')
    card(s, 846, 735, 672, 102, ROSE, f'未做长度校正的高估量为 +{naive - psi:.3f}',
         ('等于 +16.7 个百分点，源于包含路径拥有更大的比对窗口。',), CORAL)
    s.foot('分子结构不按比例。右图与正文使用相同的 SE 教学数值，有效长度为假设值，实际取值随事件、读长和计数模式而变。')
    s.model(dict(
        splicing=dict(strand='+', direction='5prime_to_3prime', schematic=True, events=event_models),
        psi=dict(count_mode='JCEC', effective_lengths='hypothetical teaching values',
                 I=inclusion, l_I=inclusion_length, S=skipping, l_S=skipping_length, length_unit='bp',
                 I_over_l_I=i_density, S_over_l_S=s_density, normalized=psi, naive=naive,
                 naive_minus_normalized=naive - psi, display=dict(normalized=.500, naive=.667, excess=.167))))
    return s.save()


def splicing_tools():
    s = SVG('07-02-rmats-majiq-and-dexseq-comparison.svg', '剪接分析工具的三种定量单位',
            '先确定问题是二元事件、多路径局部分叉、外显子用量，还是整条转录本的亚型比例。', 955)
    columns = [
        dict(title='经典二元事件', tools='rMATS-turbo', color=TEAL, fill=MINT,
             unit='固定模板的两条路径', types=['SE', 'MXE', 'A5SS', 'A3SS', 'RI'],
             model='logit-normal across biological replicates',
             count_modes=dict(JC='junction reads', JCEC='junction and exon-body reads'),
             max_paths_per_event=2, limitation='3+ concurrent paths split into separate tests'),
        dict(title='局部剪接变异', tools='MAJIQ / LeafCutter', color=BLUE, fill=SKY,
             unit='LSV 分叉 / 内含子切除簇', branches=3,
             models=dict(MAJIQ='LSV from a common donor or acceptor',
                         LeafCutter='intron excision cluster'),
             detects='cryptic exons', majiq_build_reference='GFF3',
             majiq_build_extension='RNA-seq evidence for unannotated splicing',
             limitation='LeafCutter is insensitive to pure intron retention'),
        dict(title='外显子用量与亚型切换', tools='DEXSeq / SUPPA2', color=PURPLE, fill='#F0ECF4',
             unit='外显子计数箱 / 转录本比例',
             models=dict(DEXSeq='negative binomial condition-by-exon interaction',
                         SUPPA2='relative isoform usage from transcript TPM',
                         IsoformSwitchAnalyzeR='NMD and protein domain consequence annotation'),
             limitation='transcript estimates depend on reference transcriptome completeness'),
    ]
    sections = [
        (
            ('支持读段', 'JC 只计跨接点读段。', 'JCEC 还计外显子内部读段。'),
            ('重复间建模', 'logit-normal 描述生物学重复间变异。', '通过似然比检验比较组间包含率。'),
            ('使用边界', '依赖固定的五类事件模板。', '同一位点出现 3+ 条路径时容易拆分失真。'),
        ),
        (
            ('剪接图与切除簇', 'MAJIQ 量化共享供体或受体的 LSV。', 'LeafCutter 聚类共享剪接位点的内含子。'),
            ('MAJIQ build · 未注释剪接', '需 GFF3 参考注释初始化剪接图，', '再用 RNA-seq 证据扩展未注释路径。'),
            ('使用边界', 'LeafCutter 对纯内含子滞留 RI 不敏感。', '可用 IRFinder-S 补充该类事件。'),
        ),
        (
            ('DEXSeq · 外显子计数箱', '相对基因体用量拟合负二项模型，', '检验条件 × 外显子交互。'),
            ('SUPPA2 · 转录本丰度', '由转录本 TPM 推算亚型比例。', '结果依赖参考转录组的完整性。'),
            ('IsoformSwitchAnalyzeR', '评估亚型切换的功能后果，', '包括 NMD 与蛋白结构域丢失。'),
        ),
    ]
    for i, (col, entries) in enumerate(zip(columns, sections)):
        left = 48 + i*508
        color, fill = col['color'], col['fill']
        s.panel(left, 158, 488, 689, 'ABC'[i], col['title'], col['tools'])
        s.rect(left + 24, 264, 440, 151, fill, r=10)
        center(s, left + 244, 295, col['unit'], 19, color, 700)
        x = left + 47
        if i == 0:
            transcript(s, x, 337, [(0, 57), (167, 224), (334, 391)], [(167, 224)], set(), color)
            transcript(s, x, 381, [(0, 57), (334, 391)], [], set(), BLUE)
        elif i == 1:
            donor_x, donor_y = x + 60, 365
            for y in (325, 360, 395):
                s.path(f'M {donor_x} {donor_y} Q {x+156} {y-12} {x+290} {y}', color, 2.7)
                s.rect(x + 290, y - 8, 100, 16, color, r=3)
            s.rect(x, donor_y - 9, 60, 18, BLUE, r=3)
        else:
            s.line(x + 50, 350, x + 340, 350, MUTED, 2)
            for start, end, accent in ((0, 70, False), (113, 169, False), (169, 223, True),
                                       (223, 273, False), (326, 391, False)):
                s.rect(x + start + 2, 340, end - start - 4, 20, color if accent else '#A8B7C4', r=2)
            center(s, x + 196, 394, 'Exon bin', 17, color, 700)
        for j, (heading, *lines) in enumerate(entries):
            y = 457 + j*130
            if j:
                s.line(left + 24, y - 32, left + 464, y - 32, GRID)
            s.text(left + 25, y, heading, 21, color, weight=700)
            for k, line in enumerate(lines):
                s.text(left + 25, y + 34 + k*29, line, 18, INK)
    s.foot('三栏分别以事件、局部剪接结构或外显子及转录本为单位。跨工具汇报时应标明分母和定量单位。')
    s.model(dict(columns=columns, diagram=dict(schematic=True, rmats_paths=2, majiq_branches=3,
                                              dexseq_highlight='exon bin')))
    return s.save()


def binomial_pmf(n, k, p, rho):
    """Binomial or beta-binomial null mass at k successes."""
    if rho == 0:
        return math.comb(n, k) * p**k * (1 - p)**(n - k)
    concentration = 1 / rho - 1
    alpha = p * concentration
    beta = (1 - p) * concentration
    log_beta = lambda a, b: math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    return math.comb(n, k) * math.exp(log_beta(k + alpha, n - k + beta) - log_beta(alpha, beta))


def ase_wasp():
    s = SVG('07-02-ase-ref-bias-wasp-and-betabinomial.svg', 'ASE 的两类偏差：参考比对偏好与过离散',
            'WASP 处理单条读段的等位比对不对称；Beta-二项模型处理计数的额外波动。', 1010)
    pair(s, 739, ('WASP 等位翻转与重比对', '杂合 Ref / Alt 位点，无真实失衡的参考偏倚示意'),
         ('同一计数，不同零假设方差', '过滤后读段算例  N = 100，Ref = 60，Alt = 40'))

    raw_ref, filtered_ref = .54, .50
    bar_left, bar_width = 86, 664
    key(s, 91, 270, 'Ref', BLUE)
    key(s, 220, 270, 'Alt', TEAL)
    for y, label, fraction in ((315, '原始比对', raw_ref), (815, '过滤后（示意）', filtered_ref)):
        s.text(bar_left, y, label, 20, INK, weight=700)
        s.text(bar_left + bar_width, y, f'Ref 比例 {fraction:.2f}', 22, BLUE, 'end', 700)
        s.rect(bar_left, y + 13, bar_width*fraction, 21, BLUE, r=0)
        s.rect(bar_left + bar_width*fraction, y + 13, bar_width*(1 - fraction), 21, TEAL, r=0)

    steps = [
        ('覆盖已知杂合 SNP 的读段', ('保留原始比对，生成 Ref ↔ Alt 翻转副本。',), SKY, BLUE),
        ('将翻转副本比对回同一参考',
         ('STAR 比较外显子对齐块数、读段与基因组起点及块长。',), SAND, GOLD),
    ]
    for i, (title, lines, fill, color) in enumerate(steps):
        top = 383 + i*130
        s.line(418, top - 23, 418, top - 4, MUTED, 1.6, arrow=True)
        card(s, 86, top, 664, 99, fill, title, lines, color)
    s.line(418, 614, 418, 630, MUTED, 1.6)
    s.line(248, 630, 588, 630, MUTED, 1.6)
    for x0 in (248, 588):
        s.line(x0, 630, x0, 648, MUTED, 1.6, arrow=True)
    card(s, 86, 655, 324, 99, MINT, '保留：vW:i:1',
         ('各版本唯一且对齐块等效。',), TEAL)
    card(s, 426, 655, 324, 99, ROSE, '剔除：比对不对称',
         ('多比对、未比对或对齐块改变。',), CORAL)
    s.line(248, 756, 248, 780, MUTED, 1.6, arrow=True)

    n, ref, p0 = 100, 60, .5
    observed = ref/n
    px, py, pw, ph = 921, 340, 546, 269
    x, y = axes(s, px, py, pw, ph, (0, .2, .4, .6, .8, 1), (0, .025, .05, .075, .1),
                1, .1, '参考等位比例  Ref / N', '概率质量  P(Ref = k)')
    s.line(x(observed), py, x(observed), py + ph, MUTED, 1.6, dash='5 5')
    s.text(x(observed) + 10, py - 8, '观测 0.60', 18, MUTED, weight=700)
    rows = []
    distributions = {}
    for i, (name, rho, color, dash) in enumerate((
        ('二项', 0, BLUE, '8 5'), ('Beta-二项', .05, TEAL, None)
    )):
        inflation = 1 + (n - 1)*rho
        se = math.sqrt(p0 * (1 - p0) / n * inflation)
        z = (observed - p0) / se
        pmf = [binomial_pmf(n, k, p0, rho) for k in range(n + 1)]
        # Both null distributions are symmetric around N/2; include the observed tails.
        p = math.fsum(mass for k, mass in enumerate(pmf) if abs(2*k - n) >= abs(2*ref - n))
        s.poly([(x(k/n), y(mass)) for k, mass in enumerate(pmf)], color, 3.5, stroke_dasharray=dash)
        s.circle(x(observed), y(pmf[ref]), 5.2, color, WHITE, 1.4)
        key(s, 900 + i*243, 275, f'{name}  ρ = {rho:g}', color, dash)
        rows.append((name, f'{rho:g}', f'{se:.4f}', f'{z:.2f}', f'{p:.5f}'))
        distributions['binomial' if i == 0 else 'beta_binomial'] = dict(
            rho=rho, variance_inflation=inflation, SE=se, Z=z, p_exact_two_sided=p, pmf=pmf)
    beta_binomial = distributions['beta_binomial']
    shape = p0 * (1 / beta_binomial['rho'] - 1)
    beta_binomial.update(alpha=shape, beta=shape)
    table(s, (846, 1003, 1090, 1200, 1291, 1518), 695, 43,
          ('零假设模型', 'ρ', 'SE', 'Z', '精确双侧 P'), rows, highlights=(1,))
    s.text(850, 861, f'Beta-二项 α = β = {shape:g}，方差是二项模型的 5.95 倍。', 20, TEAL, weight=700)
    s.foot('左、右为两个独立示例。右图曲线连接离散概率质量，精确 P 为 Ref ≤ 40 与 Ref ≥ 60 的概率之和。')
    s.model(dict(
        wasp=dict(schematic=True, ref_fraction_before=raw_ref, ref_fraction_after=filtered_ref,
                  flip='Ref ↔ Alt', remap='same reference', pass_tag='vW:i:1',
                  retain='all versions map uniquely with equivalent STAR exon alignment blocks',
                  compared_block_fields=['read start', 'genome start', 'length'],
                  reject=['multimapping', 'changed alignment blocks', 'unmapped']),
        overdispersion=dict(N=n, ref=ref, alt=n - ref, p0=p0, observed_ref_fraction=observed,
                            test='exact two-sided tail under each symmetric null',
                            reference_counts=list(range(n + 1)), **distributions)))
    return s.save()


FIGURES = (soft_threshold, tom_and_hub, sample_size_and_preservation,
           splicing_and_psi, splicing_tools, ase_wasp)


def audit(paths, report):
    from validate_popgen_figures import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='reg-g12-preview-'))
    results = [audit_svg(path, ET.parse(path).getroot(), preview_dir=preview_dir) for path in paths]
    issue_keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    report.write_text(json.dumps(dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir),
                                      figures=results), ensure_ascii=False, indent=2) + '\n',
                      encoding='utf-8')
    success = True
    for result in results:
        counts = {key: len(result[key]) for key in issue_keys}
        print(f"{result['file']} xml_valid={result['xml_valid']} "
              + ' '.join(f'{key}={count}' for key, count in counts.items()))
        success &= result['xml_valid'] and not any(counts.values())
    print(f'PNG previews: {preview_dir}')
    return success


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render the SVGs to PNG and write the geometry audit report')
    args = parser.parse_args()
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit) else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
