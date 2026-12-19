#!/usr/bin/env python3
"""Build six editable teaching SVGs for omics chapters 05 and 06.

Generate with Python 3.10+. The optional rendered audit requires system Python
with PyGObject, librsvg and cairo:
    /usr/bin/python3 scripts/plot_omics_g56.py --audit /tmp/audit_omics56.json
"""
from argparse import ArgumentParser
import json
from math import exp, log, prod, sqrt
from pathlib import Path
from statistics import stdev, variance
import tempfile
import xml.etree.ElementTree as ET

from plot_popgen_figures import C, ROOT, SVG as PopgenSVG, axes

OUT = ROOT / '04-转录组与多组学定量/assets'
TEAL, BLUE, CORAL, GOLD = (C[key] for key in ('teal', 'blue', 'coral', 'gold'))
INK, MUTED, GRID = (C[key] for key in ('ink', 'muted', 'grid'))
MINT, SKY, ROSE, SAND = '#E8F3F0', '#EBF1F7', '#F7ECE8', '#F6F0E3'

LEFT, RIGHT, BODY = 86, 850, 664


class SVG(PopgenSVG):
    def save(self):
        # PopgenSVG.save targets the population-genetics assets directory.
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def panels(s, left, right):
    for x, letter, (title, subtitle) in ((48, 'A', left), (812, 'B', right)):
        s.panel(x, 158, 740, s.h - 273, letter, title, subtitle)


def center(s, x, y, label, size=20, color=INK, weight=400):
    return s.text(x, y, label, size, color, 'middle', weight)


def heading(s, x, y, label, color=INK):
    return s.text(x, y, label, 23, color, weight=700)


def subscript(text, label, tail=None):
    span = ET.SubElement(text, 'tspan', {'baseline-shift': 'sub', 'font-size': '72%'})
    span.text, span.tail = label, tail


def note(s, x, y, width, fill, title, lines, color=TEAL):
    s.rect(x, y, width, 61 + 31*len(lines), fill, r=12)
    heading(s, x+21, y+35, title, color)
    for i, line in enumerate(lines):
        s.text(x+21, y+67+31*i, line, 19)


def epigenomics():
    s = SVG('04-05-epigenomics-peaks-and-methylation-bb.svg',
            '表观基因组｜共同坐标与覆盖分母',
            'ATAC / ChIP / CUT&Tag 比较共同区间的片段计数；甲基化推断保留甲基化读数与总覆盖', 1090)
    panels(s, ('共同峰计数｜独立检峰的阈值错觉', '同一个微弱位点，在两组中刚好落在检峰阈值两侧'),
           ('甲基化｜同为 0.50，精度相差 5 倍', '比较二项抽样精度；生物学供体间还存在额外变异'))

    peak_q, threshold, counts = (.049, .051), .05, (21, 20)
    heading(s, LEFT, 290, '独立 Call Peak｜峰集交叠示意', CORAL)
    for cx, fill, col in ((340, SKY, BLUE), (476, MINT, TEAL)):
        s.circle(cx, 416, 100, fill, col, 2).set('fill-opacity', '.65')
    s.circle(303, 416, 9, CORAL)
    for cx, label, q, status, color in ((270, 'A', peak_q[0], '检出峰', BLUE),
                                         (541, 'B', peak_q[1], '未检出峰', TEAL)):
        center(s, cx, 554, f'{label}   q = {q:.3f}  ·  {status}', 20, color, 700)
    s.text(LEFT, 590, '红点为该位点｜MACS2 示例阈值 q = 0.05', 18, MUTED)
    s.line(LEFT, 613, LEFT+BODY, 613)
    heading(s, LEFT, 655, 'Consensus Peaks｜回到同一坐标数片段', TEAL)
    count_x, count_y = axes(s, 157, 718, 542, 112, (), (0, 10, 20), 2.55, 25,
                           '同一基因组区间', '组内平均片段计数', xmin=.45)
    for i, (value, color) in enumerate(zip(counts, (BLUE, TEAL)), 1):
        s.rect(count_x(i)-46, count_y(value), 92, count_y(0)-count_y(value), color, r=0)
        center(s, count_x(i), count_y(value)+28, value, 22, 'white', 700)
        center(s, count_x(i), 861, 'A' if i == 1 else 'B', 19, color, 700)
    s.text(LEFT, 942, '21 vs 20｜均值接近；差异检验用 DiffBind / DESeq2。', 19, TEAL, weight=700)

    coverage = ((2, 4), (50, 100))
    rates = [m/n for m, n in coverage]
    ses = [sqrt(p*(1-p)/n) for p, (_, n) in zip(rates, coverage)]
    intervals = [(p-1.96*se, p+1.96*se) for p, se in zip(rates, ses)]
    heading(s, RIGHT, 290, '覆盖度决定误差条宽度', BLUE)
    x, y = axes(s, 1011, 352, 440, 235, (0, .25, .5, .75, 1), (), 1, 3,
                '甲基化比例', '95% Wald 近似区间')
    for row, ((m, n), p, se, (lo, hi), color) in enumerate(
        zip(coverage, rates, ses, intervals, (BLUE, TEAL)), 1
    ):
        yy = y(3.25-row)
        s.text(RIGHT, yy+7, f'{m}/{n}', 23, color, weight=700)
        s.line(x(lo), yy, x(hi), yy, color, 4)
        for bound in (lo, hi):
            s.line(x(bound), yy-9, x(bound), yy+9, color, 3)
        s.circle(x(p), yy, 8, color, 'white', 2)
        center(s, x(p), yy-26, f'[{lo:.2f}, {hi:.2f}]   ·   SE = {se:.2f}', 19, color, 700)
    note(s, RIGHT, 691, BODY, MINT, 'Beta-binomial｜计数过离散',
         ['Var(m) = np(1−p)[1 + (n−1)ρ]', 'DSS Beta-binomial：更深覆盖无法替代独立供体。'])
    note(s, RIGHT, 833, BODY, SAND, 'DMP 单位点 → DMR 区域',
         ['半段 +0.3、半段 −0.3，区域均值为 0。'], GOLD)
    s.foot('教学算例｜小覆盖下 Wald 区间仅用于说明精度差异；共同峰计数仍须按重复、尺度和设计建模。')
    s.model(dict(peak_q=peak_q, peak_q_threshold=threshold, consensus_mean_counts=counts,
                 methylated_and_coverage=coverage, rates=rates, binomial_se=ses, se_ratio=ses[0]/ses[1],
                 wald95=[tuple(round(v, 2) for v in interval) for interval in intervals],
                 dmr_half_deltas=(.3, -.3), dmr_mean_delta=0))
    return s.save()


def proteomics_metabolomics():
    s = SVG('04-05-proteomics-fdr-missingness-and-metabolomics.svg',
            '蛋白质组与代谢组｜鉴定、缺失和权重',
            '鉴定错误会跨层累积；检测限、特征缩放和监督投影会改变下游推断', 1185)
    panels(s, ('蛋白质组｜分层 FDR 与缺失机制', 'PSM → 肽段 → 蛋白组，每一层均需独立控制 FDR'),
           ('代谢组｜特征冗余、缩放与监督投影', 'Feature（m/z @ RT）可来自同一分子的加合离子、同位素或碎片'))

    heading(s, LEFT, 287, '少数假 PSM 可落入不同的新假蛋白', CORAL)
    for x, name in ((157, 'PSM'), (407, '肽段'), (660, '蛋白组')):
        center(s, x, 332, name, 19, MUTED, 700)
    for i, y in enumerate((373, 395, 417, 441, 466, 491, 524, 557)):
        end = (384, 384, 418, 407, 451, 469, 524, 557)[i]
        col = BLUE if i < 6 else CORAL
        s.line(169, y, 395, end, col, 1.9)
        s.circle(157, y, 6, col)
    for y, end in ((384, 398), (407, 398), (418, 398), (451, 459), (469, 459),
                   (524, 524), (557, 557)):
        col = BLUE if y < 500 else CORAL
        s.circle(407, y, 6, col)
        s.line(419, y, 648, end, col, 1.9)
    for y in (398, 459, 524, 557):
        s.circle(660, y, 9, BLUE if y < 500 else CORAL)
    s.text(LEFT, 598, '蓝：真匹配重复聚集    红：2 个假匹配 → 2 个新假蛋白', 19, INK)
    s.text(LEFT, 626, '聚合后蛋白层 FDR 可高于 PSM 层，须独立控制。', 18, CORAL, weight=700)
    s.line(LEFT, 647, LEFT+BODY, 647)
    heading(s, LEFT, 682, 'MNAR 左截尾｜低丰度更易落入缺失区', BLUE)
    baseline, lod = 830, 300
    s.rect(112, 735, lod-112, baseline-735, ROSE, r=0)
    s.line(112, baseline, 716, baseline, MUTED, 1.5, arrow=True)
    s.line(lod, 724, lod, baseline, CORAL, 2, dash='6 4')
    s.poly([(x, baseline-105*exp(-.5*((x-364)/105)**2)) for x in range(119, 713, 4)], BLUE, 3)
    center(s, 199, 714, '低于检测限', 17, CORAL)
    center(s, lod, 863, '示意检测限', 17, CORAL)
    s.text(623, 863, '丰度', 17, MUTED)
    note(s, LEFT, 902, BODY, ROSE, '统一填 0.001 可制造虚高倍数',
         ['区分随机漏采与左截尾；删除缺失也可抬高低丰度组均值。',
          '用 MSstats 或分层模型表达运行/供体效应，按机制处理缺失。'], CORAL)

    samples = ((1, 1000), (2, 1100), (3, 1200))
    sds = tuple(stdev(col) for col in zip(*samples))
    deltas = tuple(end-start for start, end in zip(samples[0], samples[-1]))
    scaled = (deltas, tuple(d/s for d, s in zip(deltas, sds)),
              tuple(d/sqrt(s) for d, s in zip(deltas, sds)))
    heading(s, RIGHT, 286, '原始尺度 → UV → Pareto', BLUE)
    s.text(RIGHT, 326, '(1, 1000)  →  (2, 1100)  →  (3, 1200)', 22, weight=700)
    for i, (label, (d1, d2), fill) in enumerate(zip(
        ('原始尺度', 'UV ÷ SD', 'Pareto ÷ √SD'), scaled, (SKY, MINT, SAND)
    )):
        y = 365+56*i
        s.rect(RIGHT, y, BODY, 47, fill, r=8)
        s.text(RIGHT+19, y+31, label, 20, weight=700)
        center(s, 1290, y+31, f'端点 Δ = ({d1:g}, {d2:g})', 21, INK)
    s.text(RIGHT, 561, '样本 SD = (1, 100)；UV 等权，Pareto 保留部分尺度差。', 19, MUTED)
    s.line(RIGHT, 590, RIGHT+BODY, 590)
    heading(s, RIGHT, 631, 'PLS-DA / OPLS-DA｜p ≫ n 的训练分群', CORAL)
    s.text(RIGHT, 671, '每组 6 个样本时，纯噪声也可呈现清晰分群（示意）。', 19, MUTED)
    s.line(927, 839, 1441, 839, GRID, 2)
    s.line(927, 706, 927, 839, GRID, 2)
    scores = (((-2.2, .3), (-1.9, .6), (-1.6, .2), (-1.4, .8), (-1.1, .5), (-.8, .4)),
              ((.7, .5), (1.1, .3), (1.4, .8), (1.6, .4), (1.9, .6), (2.2, .3)))
    for group, col in zip(scores, (BLUE, CORAL)):
        for u, v in group:
            s.circle(1184+94*u, 836-140*v, 7, col)
    center(s, 1184, 872, '监督得分（示意）', 17, MUTED)
    note(s, RIGHT, 900, BODY, MINT, '验证｜交叉验证 Q² + 置换检验',
         ['复查单变量多重校正 FDR；按 MSI 等级报告鉴定置信度。'])
    equation = s.text(RIGHT, 1038, 'dM/dt = v', 18)
    subscript(equation, 'in', ' − v')
    subscript(equation, 'out', '   ｜   池浓度稳定时，流入与流出仍可同时增大。')
    s.foot('连线与监督投影为机制示意；代谢端点位移由正文三个样本直接计算。')
    s.model(dict(false_psm=2, new_false_proteins=2, target_decoy=dict(target=100, decoy=2, ratio=.02),
                 fixed_imputation=.001, metabolite_samples=samples, sample_sd=sds,
                 endpoint_delta=dict(zip(('raw', 'UV', 'Pareto'), scaled)),
                 plot_scores_schematic=scores, samples_per_group=6, pool_balance='dM/dt = vin - vout'))
    return s.save()


def microbiome():
    s = SVG('04-05-microbiome-closure-clr-and-distances.svg',
            '微生物组｜封闭组成需要匹配的距离',
            '在总和固定的单纯形里，某个类群的比例由其他类群共同决定', 1090)
    panels(s, ('封闭组成｜B 的绝对量不变，比例下降', '比较绝对量、比例和以几何均值为参照的 CLR'),
           ('距离几何｜先匹配输入，再检查离散度', '同一组组成可用不同距离；质心重合也可能出现显著结果'))

    counts = ((10, 10), (20, 10))
    props = [tuple(v/sum(row) for v in row) for row in counts]
    geomeans = [sqrt(prod(row)) for row in counts]
    clr = [tuple(log(v/g) for v in row) for row, g in zip(counts, geomeans)]
    for x0, label, rows, ymax, marks in (
        (LEFT, '绝对量', counts, 33, (0, 10, 20, 30)),
        (440, '组成比例', props, 1.1, (0, .5, 1)),
    ):
        xx, yy = axes(s, x0+63, 328, 230, 221, (), marks, 1.55, ymax, '样本', label, xmin=-.55)
        for i, (a, b) in enumerate(rows):
            for top, base, col, val in ((a, 0, TEAL, a), (a+b, a, BLUE, b)):
                s.rect(xx(i)-34, yy(top), 68, yy(base)-yy(top), col, r=0)
                formatted = str(val) if rows is counts else ('0.50' if i == 0 else f'{val:.3f}')
                label_y = yy((top+base)/2)+6
                if rows is counts and val == 20:
                    label_y -= 18  # Keep the label off the 10-count gridline.
                center(s, xx(i), label_y, formatted, 18, 'white', 700)
            center(s, xx(i), 580, ('原始', '处理')[i], 18, MUTED)
    for x0, label, color in ((248, '类群 A', TEAL), (437, '类群 B', BLUE)):
        s.rect(x0, 646, 17, 17, color, r=3)
        s.text(x0+27, 661, label, 19, color, weight=700)
    note(s, LEFT, 698, BODY, MINT, 'CLR｜clr(xⱼ) = ln[xⱼ / g(x)]',
         ['(10, 10) → (0, 0)                     g = 10',
          f'(20, 10) → ({clr[1][0]:+.4f}, {clr[1][1]:+.4f})      g = √200 ≈ {geomeans[1]:.4f}',
          'B 的负值表示低于该样本的几何均值。'])

    bray_curtis = sum(abs(a-b) for a, b in zip(*props))/sum(map(sum, props))
    aitchison = sqrt(sum((a-b)**2 for a, b in zip(*clr)))
    note(s, RIGHT, 276, BODY, SKY, '非负组成 → Bray–Curtis',
         ['(0.5, 0.5) vs (2/3, 1/3)',
          f'(1/6 + 1/6) / 2 = 1/6 ≈ {bray_curtis:.4f}'], BLUE)
    note(s, RIGHT, 419, BODY, MINT, '带正负号的 CLR → 欧氏 Aitchison',
         ['Bray–Curtis 要求非负输入；CLR 请用欧氏距离。'])
    heading(s, RIGHT, 578, 'PERMANOVA｜两组共享质心，离散度不同', CORAL)
    centroid = (1182, 745)
    tight = ((-34, -10), (34, 10), (-19, 22), (19, -22), (-5, -29), (5, 29))
    broad = ((-214, -19), (214, 19), (-152, 61), (152, -61), (-93, -63), (93, 63))
    s.line(927, centroid[1], 1437, centroid[1], GRID, 1.5)
    s.line(centroid[0], 658, centroid[0], 832, GRID, 1.5)
    for points, color in ((broad, CORAL), (tight, TEAL)):
        for dx, dy in points:
            s.circle(centroid[0]+dx, centroid[1]+dy, 7, color)
    s.line(1174, 745, 1190, 745, INK, 2.3)
    s.line(1182, 737, 1182, 753, INK, 2.3)
    for x0, label, color in ((975, '紧簇', TEAL), (1131, '共享质心 +', INK), (1339, '分散组', CORAL)):
        s.text(x0, 861, label, 19, color, weight=700)
    s.text(RIGHT, 924, '用 betadisper 检查组内离散度，结合 PERMANOVA 解读。', 19, weight=700)
    s.foot('闭合组成满足 Σpⱼ = 1；CLR 算例均为正丰度。散点为等质心示意，未用于计算检验 P 值。')
    s.model(dict(absolute_counts=counts, proportions=props, geometric_means=geomeans, clr=clr,
                 bray_curtis=bray_curtis, aitchison=aitchison, dispersion_offsets=(tight, broad),
                 dispersion_centroid=(0, 0)))
    return s.save()


def kinetics_pairing():
    s = SVG('04-06-multiomics-kinetics-and-pairing.svg',
            '跨组学相关｜动力学、可靠度与配对粒度',
            'RNA 和蛋白可由同一生理过程驱动，却表现出不同的丰度与相关性', 1070)
    panels(s, ('动力学稳态与相关性衰减', '翻译与降解共同决定蛋白丰度；独立测量误差削弱相关'),
           ('样本配对天梯｜从独立队列到同一细胞', '实际共同测量的物理单位限定可做的推断'))
    s.rect(LEFT, 275, BODY, 92, SKY, r=12)
    equation = heading(s, LEFT+21, 310, 'dP/dt = kₜR − k', BLUE)
    subscript(equation, 'd', 'P    →    P* = kₜR / k')
    subscript(equation, 'd')
    s.text(LEFT+21, 342, 'kₜ 固定；RNA 与降解速率同倍变化时，稳态蛋白不变。', 19)
    r_fold, kd_fold = 2, 2
    p_fold = r_fold/kd_fold
    for i, (label, value, fill, col) in enumerate((
        ('RNA  R', f'{r_fold}×', SKY, BLUE), ('降解  k', f'{kd_fold}×', ROSE, CORAL),
        ('稳态蛋白  P*', f'{p_fold:.1f}×', MINT, TEAL),
    )):
        x = LEFT+225*i
        s.rect(x, 391, 214, 108, fill, r=11)
        factor_label = center(s, x+107, 428, label, 18, col, 700)
        if label == '降解  k':
            subscript(factor_label, 'd')
        center(s, x+107, 475, value, 31, col, 700)
    s.line(LEFT, 534, LEFT+BODY, 534)
    reliability, true = (.25, .64), 1.0
    observed = true*sqrt(prod(reliability))
    equation = heading(s, LEFT, 575, 'ρ', TEAL)
    subscript(equation, 'obs', ' = ρ')
    subscript(equation, 'true', ' × √(r₁r₂)')
    s.text(LEFT, 620, f'RNA  r₁ = {reliability[0]:.2f}     蛋白  r₂ = {reliability[1]:.2f}', 21, MUTED)
    for y, label, value, fill, label_value in (
        (677, '真实相关', true, BLUE, f'{true:.1f}'),
        (753, '观测相关', observed, TEAL, f'{observed:.2f}'),
    ):
        s.text(LEFT, y+27, label, 20, fill, weight=700)
        s.rect(226, y, 437*value, 38, fill, r=5)
        s.text(226+437*value+13, y+28, label_value, 23, fill, weight=700)
    s.text(LEFT, 871, '√(0.25 × 0.64) = 0.40', 26, TEAL, weight=700)
    s.text(LEFT, 916, '这里假定两层测量误差相互独立。', 18, MUTED)

    levels = [
        ('无配对队列', '通路或 QTL 共定位 / SMR 间接桥接；禁止按行拼接。', SAND, GOLD),
        ('同供体异器官 / 体液', '按供体配对，分析跨器官的生理协同。', SKY, BLUE),
        ('同组织混合分装', '比较组织层平均响应；核查细胞组成混杂。', SKY, BLUE),
        ('同细胞多组学 Multiome', '按条码关联同细胞信号；稀疏缺测需谨慎解读。', MINT, TEAL),
    ]
    s.line(864, 320, 864, 883, MUTED, 2, arrow=True)
    for i, (label, detail, fill, col) in enumerate(levels, 1):
        y = 275+158*(i-1)
        s.circle(864, y+46, 7, col)
        note(s, 893, y, 621, fill, f'{i}  {label}', [detail], col)
    s.foot('动力学采用稳态教学模型；可靠度例按独立测量误差计算。跨组学样本先核查配对键与测量层级。')
    s.model(dict(fold=dict(R=r_fold, k_t=1, k_d=kd_fold, P_star=p_fold),
                 reliability=reliability, rho_true=true, rho_obs=observed,
                 pairing_low_to_high=[row[0] for row in levels]))
    return s.save()


def mofa_integration():
    s = SVG('04-06-early-mid-late-and-mofa-factors.svg',
            '跨组学整合｜共享因子与多块权重',
            '因子分数和载荷重建各视图；不同整合阶段保留的跨组学信息不同', 1130)
    panels(s, ('MOFA2｜用一个因子重建两个视图', 'Y⁽ᵐ⁾ = Z (W⁽ᵐ⁾)ᵀ + E⁽ᵐ⁾    ｜    三个样本，以下取 E⁽ᵐ⁾ = 0'),
           ('Early / Intermediate / Late', '整合阶段决定信息何时汇合，特征维数影响块权重'))
    z = (-1, 0, 1)
    rna, prot = (2, 1), (3, -1)
    reconstructed = [[value*w for w in rna+prot] for value in z]
    heading(s, LEFT, 286, '因子分数 × 视图载荷', TEAL)
    s.text(LEFT, 327, 'z = (−1, 0, +1)ᵀ    RNA = (2, 1)ᵀ    蛋白 = (3, −1)ᵀ', 21, weight=700)
    xs = (133, 226, 338, 451, 578, 696)
    for x, label in zip(xs, ('样本', 'z', 'RNA_1', 'RNA_2', 'Prot_1', 'Prot_2')):
        center(s, x, 391, label, 19, MUTED, 700)
    for i, (sample, factor, values) in enumerate(zip('ABC', z, reconstructed)):
        y = 415+54*i
        s.rect(LEFT, y, BODY, 46, '#F0F4F6', r=8)
        center(s, xs[0], y+31, sample, 21, INK, 700)
        for x, value in zip(xs[1:], (factor, *values)):
            if value:
                s.rect(x-43, y, 86, 46, MINT if value > 0 else ROSE, r=8)
            label = f'{value:+d}'.replace('-', '−') if value else '0'
            center(s, x, y+31, label, 21, TEAL if value > 0 else CORAL if value < 0 else MUTED, 700)
    note(s, LEFT, 606, BODY, MINT, '同时反转 z 和 W，重建保持不变',
         ['(−Z)(−W)ᵀ = ZWᵀ；因子轴的正负方向可整体翻转。'])
    z_variance, cov_loadings = variance(z), (2, -3)
    cov = prod(cov_loadings)*z_variance
    note(s, LEFT, 757, BODY, SAND, '另一个载荷例｜共同因子诱导负协方差',
         [f'Var(z) = {z_variance:g}，载荷 +2 与 −3 → Cov = 2 × (−3) × 1 = −{abs(cov):g}',
          '细胞组成等共享因素即可产生负关联。'], GOLD)

    feature_counts = (100, 2)
    total_variance = feature_counts  # Each feature has unit variance.
    ratio = total_variance[0]/total_variance[1]
    heading(s, RIGHT, 286, 'Early｜先拼接，再建模', BLUE)
    s.text(RIGHT, 326, '逐特征 Z-score 后，总方差仍随特征数累加。', 19)
    for y, label, value, col in ((355, 'RNA', total_variance[0], BLUE),
                                  (413, '代谢', total_variance[1], GOLD)):
        s.text(RIGHT, y+24, label, 20, col, weight=700)
        s.rect(962, y, 4.6*value, 34, col, r=3)
        s.text(962+4.6*value+17, y+25, str(value), 20, col, weight=700)
    s.text(RIGHT, 488, f'100 个 RNA 特征 vs 2 个代谢特征 → 总方差相差 {ratio:g} 倍', 19, BLUE, weight=700)
    note(s, RIGHT, 535, BODY, MINT, 'Intermediate｜用 MOFA2 学共享与特异因子',
         ['scale_views 仅按视图全局 SD 缩放，不抵消特征数差。',
          '特征数悬殊时须控制特征数或配权重（如 weight_views）。'])
    note(s, RIGHT, 697, BODY, SKY, 'Late｜各块独立建模，最后融合结果',
         ['汇总各层预测或筛选结果；跨块协方差未参与联合建模。'], BLUE)
    s.text(RIGHT, 876, '因子诊断｜对照批次、性别、细胞比例和表型。', 20, weight=700)
    s.foot('重建与块方差均为手算示例；−6 来自另一个载荷设定。关联的因果解释需要独立证据。')
    s.model(dict(z=z, rna_loadings=rna, protein_loadings=prot, reconstruction=reconstructed,
                 sign_flipped_z=[-v for v in z], sign_flipped_loadings=[-v for v in rna+prot],
                 cov_example=dict(z_sample_variance=z_variance, loadings=cov_loadings, covariance=cov),
                 feature_counts=feature_counts, feature_variance=1, block_total_variance=total_variance,
                 block_variance_ratio=ratio, scale_views=True))
    return s.save()


def diablo_roadmap():
    s = SVG('04-06-diablo-leakage-and-omics-roadmap.svg',
            '多组学验证闭环｜从供体分组到独立复核',
            'DIABLO 同时利用跨组学相关和类别标签；评估必须隔离外层测试供体', 1320)
    panels(s, ('DIABLO｜严格嵌套供体分组 CV', '同一供体的多组织、重复时点样本整组进入同一折'),
           ('专题四｜工具选型与独立验证', '先按测量对象选分析路线，再确定独立生物学复核'))
    n, top_degs, top_proteins, k, auc = 40, 50, 20, 5, .99
    note(s, LEFT, 275, BODY, ROSE, '泄漏路径｜外层测试标签提前参与筛选',
         [f'全 {n} 例 → Top {top_degs} DEG + Top {top_proteins} 蛋白 → {k} 折 CV',
          f'反复挑种子和超参数 → 虚高 AUC = {auc:.2f}（正文示例）'], CORAL)
    heading(s, LEFT, 463, '严格流程｜先按供体切分外层折', TEAL)
    s.rect(LEFT, 496, 424, 466, MINT, TEAL, r=14)
    s.rect(532, 496, 218, 260, SKY, BLUE, r=14)
    s.text(108, 534, '外层训练供体', 22, TEAL, weight=700)
    s.text(554, 534, '外层测试供体', 22, BLUE, weight=700)
    s.text(554, 582, '整组留出', 19, BLUE, weight=700)
    s.text(554, 622, '仅应用训练参数', 18)
    s.text(554, 656, '预测一次', 18)
    s.text(554, 704, '计算样本外 AUC', 18, BLUE, weight=700)
    s.rect(106, 561, 384, 203, 'white', GRID, r=10)
    s.text(123, 598, '内层分组 CV｜每个内层训练折', 19, TEAL, weight=700)
    for i, label in enumerate((
        '拟合填补、均值/SD 缩放和潜空间', '筛选特征；验证折只应用训练参数', '用内层验证表现选 keepX 等超参数',
    )):
        s.text(123, 641+38*i, label, 18)
    s.line(297, 779, 297, 801, TEAL, 2, arrow=True)
    s.text(108, 840, '完整外层训练折｜按选定设置重拟合', 20, TEAL, weight=700)
    s.text(108, 883, '重估填补/缩放与特征筛选，再训练模型', 18)
    s.path('M 479 913 L 641 913 L 641 777', BLUE, 2, marker_end='url(#arrow)')
    note(s, LEFT, 991, BODY, SKY, '汇总外层留出预测',
         ['报告样本外表现，并核查各外层折的特征入选稳定性。'], BLUE)

    heading(s, RIGHT, 276, '按测量对象选分析分支', BLUE)
    s.rect(RIGHT, 307, BODY, 58, SKY, r=9)
    center(s, 1182, 345, '定量矩阵与独立生物学单位', 21, BLUE, 700)
    s.path('M 1182 371 L 1182 384 L 868 384 L 868 868', MUTED, 1.8)
    routes = (
        ('Bulk RNA', ['Salmon / tximport → DESeq2（VST / apeglm）', 'fgsea 做通路；ORA 使用实测背景。'], SKY, BLUE),
        ('单细胞｜供体推断', ['CellBender / 逐通道 Doublet / Leiden', '原始 UMI → Pseudobulk；Milo 检验局部差异丰度。'], SKY, BLUE),
        ('非转录组定量', ['DiffBind / DSS / MSstats / ANCOM-BC2', '核查甲基化覆盖、蛋白分层 FDR 与菌群组成。'], SAND, GOLD),
        ('跨层潜变量整合', ['MOFA2（均衡特征筛选与权重）或嵌套 DIABLO', '核对配对粒度与混杂因素。'], MINT, TEAL),
    )
    for i, (title, lines, fill, col) in enumerate(routes):
        y = 405+140*i
        note(s, 906, y, 555, fill, title, lines, col)
        s.line(868, y+43, 896, y+43, MUTED, 1.8, arrow=True)
        s.line(1468, y+43, 1498, y+43, MUTED, 1.8)
    s.path('M 1498 448 L 1498 970 L 1182 970 L 1182 991', MUTED, 1.8, marker_end='url(#arrow)')
    efficiency = (90, 110)
    note(s, RIGHT, 1002, BODY, MINT, '新采独立供体｜RT-qPCR 验证',
         [f'标准曲线核查扩增效率 {efficiency[0]}–{efficiency[1]}%。',
          'GeNorm / NormFinder 核查内参；引物区段匹配目标转录本。',
          '按分子终点选择 RT-qPCR、Western blot 或靶向 MRM。'])
    s.foot('泄漏 AUC 为正文警示示例。独立验证队列用于检验生物学结果能否复现。')
    s.model(dict(leakage=dict(donors=n, top_deg=top_degs, top_proteins=top_proteins, folds=k, auc=auc),
                 nested_cv=dict(grouping='donor', fit_preprocessing_on_training_only=True,
                                outer_test_predictions_per_fold=1),
                 qpcr=dict(independent_donors=True, efficiency_percent=efficiency,
                           validate_reference_stability=True, align_transcript_region=True)))
    return s.save()


FIGURES = (epigenomics, proteomics_metabolomics, microbiome, kinetics_pairing,
           mofa_integration, diablo_roadmap)


def audit(paths, report):
    from validate_popgen_figures import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='omics56-preview-'))
    results = [audit_svg(path, ET.parse(path).getroot(), preview_dir=preview_dir) for path in paths]
    issue_keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    totals = {key: sum(len(result[key]) for result in results) for key in issue_keys}
    xml_valid = sum(result['xml_valid'] for result in results)
    payload = dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir),
                   xml_valid=xml_valid, figures=results, totals=totals)
    report.write_text(json.dumps(payload, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(dict(xml_valid=xml_valid, **totals)))
    return xml_valid == len(FIGURES) and not any(totals.values())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='write a rendered SVG geometry audit to this JSON file')
    args = parser.parse_args()
    paths = [plot() for plot in FIGURES]
    for path in paths:
        root = ET.parse(path).getroot()
        print(f'{path.name}  {root.get("width")}×{root.get("height")}')
    return 1 if args.audit and not audit(paths, args.audit) else 0


if __name__ == '__main__':
    raise SystemExit(main())
