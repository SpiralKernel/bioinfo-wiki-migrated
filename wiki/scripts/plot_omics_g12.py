#!/usr/bin/env python3
"""Build and optionally audit the six teaching SVGs for Omics chapters 01–02.

    /usr/bin/python3 scripts/plot_omics_g12.py --audit /tmp/audit_omics12.json
"""
from argparse import ArgumentParser
from fractions import Fraction
import json
import math
from pathlib import Path
from statistics import median, stdev
import tempfile
import xml.etree.ElementTree as ET

from plot_popgen_figures import C, ROOT, SVG as PopgenSVG, axes

OUT = ROOT / '04-转录组与多组学定量/assets'
TEAL, BLUE, CORAL, GOLD = (C[key] for key in ('teal', 'blue', 'coral', 'gold'))
INK, MUTED, GRID = (C[key] for key in ('ink', 'muted', 'grid'))
MINT, SKY, ROSE, SAND = '#E8F3F0', '#EBF1F7', '#F7ECE8', '#F6F0E3'


class SVG(PopgenSVG):
    def save(self):
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def center(s, x, y, label, size=20, color=INK, weight=400):
    s.text(x, y, label, size, color, 'middle', weight)


def pair(s, height, left, right):
    for x, letter, (title, subtitle) in zip((48, 812), 'AB', (left, right)):
        s.panel(x, 158, 740, height, letter, title, subtitle)


def card(s, x, y, w, h, fill, title, lines, color=TEAL):
    s.rect(x, y, w, h, fill, r=12)
    s.text(x + 20, y + 33, title, 22, color, weight=700)
    for i, label in enumerate(lines):
        s.text(x + 20, y + 65 + i*30, label, 18, INK)


def table(s, edges, top, row_height, headers, rows, color=BLUE, highlights=()):
    width = edges[-1] - edges[0]
    for i, row in enumerate((headers, *rows)):
        y = top + i*row_height
        fill = SKY if i == 0 else MINT if i - 1 in highlights else ('#F2F6F7' if i % 2 else '#FAFCFC')
        s.rect(edges[0], y, width, row_height-2, fill, r=5)
        for j, value in enumerate(row):
            center(s, (edges[j]+edges[j+1])/2, y + row_height/2 + 6, value,
                   18, color if i == 0 else INK, 700 if i == 0 or j == 0 else 400)


def key(s, x, y, label, color, dash=None):
    s.line(x, y-6, x+27, y-6, color, 3.5, dash=dash)
    s.text(x+38, y, label, 18, color, weight=700)


def y_tick_marks(s, x, y, ticks):
    for tick in ticks:
        py = y(tick)
        s.line(x-6, py, x, py, MUTED)
        s.text(x-14, py+6, f'{tick:g}', 17, MUTED, 'end')


def log_axes(s, x, y, w, h, xticks, yticks, xlim, ylim, xlabel, ylabel, *, log_y=False):
    """Map base-10 coordinates while labeling ticks on the original scale."""
    xloglim = tuple(map(math.log10, xlim))
    ylimits = tuple(map(math.log10, ylim)) if log_y else ylim
    X, Y = axes(s, x, y, w, h, (), (), xloglim[1], ylimits[1], xlabel, ylabel,
                xmin=xloglim[0], ymin=ylimits[0])
    for tick in xticks:
        px = X(math.log10(tick))
        s.line(px, y+h, px, y+h+6, MUTED)
        center(s, px, y+h+29, f'{tick:,g}', 17, MUTED)
    for tick in yticks:
        py = Y(math.log10(tick) if log_y else tick)
        s.line(x, py, x+w, py, GRID)
        s.text(x-14, py+6, f'{tick:,g}', 17, MUTED, 'end')
    return lambda value: X(math.log10(value)), (lambda value: Y(math.log10(value))) if log_y else Y


def tpm_cpm():
    s = SVG('04-01-tpm-cpm-and-composition-bias.svg', '从读段计数到可比较的表达量',
            '基因长度影响同一样本内的丰度比较，文库组成影响跨样本的倍数估计', 925)
    pair(s, 667, ('CPM 与 TPM 的长度校正', '单个样本，共 4,000 reads'),
         ('相同总计数下的组成偏差', '两样本均为 800 reads，比较 B / A'))
    genes = ('X', 'Y', 'Z')
    lengths, reads = (1, 5, 2), (1000, 1000, 2000)
    rpk = [read/length for read, length in zip(reads, lengths)]
    cpm = [read/sum(reads)*1e6 for read in reads]
    tpm = [value/sum(rpk)*1e6 for value in rpk]
    table(s, (82, 152, 260, 374, 474, 606, 753), 269, 49,
          ('基因', '长度 / kb', 'reads', 'RPK', 'CPM', 'TPM'),
          [(g, length, f'{read:,}', f'{rate:,.0f}', f'{c:,.0f}', f'{t:,.1f}')
           for g, length, read, rate, c, t in zip(genes, lengths, reads, rpk, cpm, tpm)],
          highlights=(0, 1))
    s.text(85, 509, 'CPM = reads / 4,000 × 10⁶', 23, BLUE, weight=700)
    s.text(85, 555, 'TPM = (reads / 有效长度) / 2,200 × 10⁶', 23, TEAL, weight=700)
    s.text(85, 601, '按本例的长度校正，X : Y 从 1 : 1 恢复为 5 : 1。', 21, INK)
    card(s, 82, 657, 672, 127, ROSE, 'sum(TPM) = 10⁶  ·  封闭总和',
         ('个别基因占比升高会挤压其他基因的相对份额。', 'DESeq2 差异检验禁止直接输入 TPM。'), CORAL)

    counts = ((200, 100), (200, 100), (200, 100), (200, 500))
    geom = [math.sqrt(a*b) for a, b in counts]
    ratios = [[value/g for value in row] for row, g in zip(counts, geom)]
    factors = [median(col) for col in zip(*ratios)]
    normalized = [[value/factor for value, factor in zip(row, factors)] for row in counts]
    naive_fc = [b/a for a, b in counts]
    restored_fc = [b/a for a, b in normalized]
    idx = (0, 3)
    table(s, (845, 948, 1022, 1096, 1235, 1410, 1518), 269, 51,
          ('基因', 'A', 'B', '总和缩放', '归一化 A / B', '还原倍数'),
          [(label, *counts[i], f'{naive_fc[i]:.1f}×',
            ' / '.join(f'{n:.2f}' for n in normalized[i]), f'{restored_fc[i]:.0f}×')
           for label, i in zip(('G1–G3 各', 'G4'), idx)], highlights=(0, 1))
    s.text(849, 454, '原始计数 A = (200, 200, 200, 200)', 20, INK)
    s.text(849, 490, '原始计数 B = (100, 100, 100, 500)', 20, INK)
    s.text(849, 545, '跨样本几何均值  g = (141.42, 141.42, 141.42, 316.23)', 19, MUTED)
    s.text(849, 586, '各样本取 reads / g 的中位数，再以该因子除原始计数。', 20, INK)
    card(s, 845, 642, 673, 142, MINT, 'DESeq2  median-of-ratios',
         (f'大小因子  s_A = {factors[0]:.4f}，s_B = {factors[1]:.4f}',
          '以多数稳定基因为参照，恢复 G1–G3 的 1× 与 G4 的 5×。'))
    s.foot('两组均为手算例。归一化计数可用于展示；负二项检验使用计数及其归一化偏移量。')
    s.model(dict(genes=genes, length_kb=lengths, reads=reads, total_reads=sum(reads), rpk=rpk,
                 cpm=cpm, tpm=tpm, tpm_sum=sum(tpm), samples=['A', 'B'], counts=counts,
                 library_totals=list(map(sum, zip(*counts))), geometric_means=geom,
                 ratios=ratios, size_factors=factors, normalized=normalized,
                 total_scaling_fc=naive_fc, restored_fc=restored_fc))
    return s.save()


def nb_dispersion():
    s = SVG('04-01-nb-dispersion-and-cv2.svg', '负二项离散度决定深测序的收益',
            '均值相同时，离散度越大，方差越大。提高深度只能减小相对变异中的抽样项。', 965)
    pair(s, 711, ('均值–方差曲线', 'Var(Y) = μ + αμ²，双对数坐标'),
         ('测序深度与相对变异下限', '固定 α = 0.10，横轴为对数刻度'))
    mus = [10**(1+i/60) for i in range(121)]
    xticks = (10, 30, 100, 300, 1000)
    x, y = log_axes(s, 157, 343, 560, 312, xticks, (10, 100, 1000, 10000, 100000),
                    (10, 1000), (8, 160000), '平均计数 μ', '方差 Var(Y)', log_y=True)
    s.line(x(100), 344, x(100), 655, MUTED, 1.5, dash='4 5')
    series = []
    for j, (a, name, color, dash) in enumerate((
        (0, 'Poisson α = 0', MUTED, '3 5'),
        (.01, 'NB α = 0.01', BLUE, '9 5'),
        (.10, 'NB α = 0.10', CORAL, None),
    )):
        v = 100 + a*100**2
        series.append(dict(alpha=a, variance_at_100=v, sd_at_100=math.sqrt(v)))
        key(s, 88+j*226, 278, name, color, dash)
        s.poly([(x(mu), y(mu+a*mu**2)) for mu in mus], color, 3.4, stroke_dasharray=dash)
        s.circle(x(100), y(v), 6, color, 'white', 1.6)
        left = 83+j*226
        s.rect(left, 747, 219, 82, (C['pale'], SKY, ROSE)[j], r=10)
        center(s, left+109, 779, f'方差 {v:,.0f}', 21, color, 700)
        sd = f'{math.sqrt(v):.1f}' if a else '10'
        center(s, left+109, 810, f'SD = {sd}', 19, INK)
    center(s, 418, 854, '标注对应 μ = 100', 17, MUTED)

    x, y = log_axes(s, 917, 343, 560, 312, xticks, (.30, .35, .40, .45),
                    (10, 1000), (.29, .47), '平均计数 μ', '相对标准差 CV')
    a = .10
    floor = math.sqrt(a)
    s.line(x(10), y(floor), x(1000), y(floor), GOLD, 2, dash='8 5')
    s.poly([(x(mu), y(math.sqrt(1/mu+a))) for mu in mus], TEAL, 4)
    for mu, side in ((10, 1), (1000, -1)):
        cv = math.sqrt(1/mu+a)
        s.circle(x(mu), y(cv), 7, TEAL, 'white', 1.8)
        s.text(x(mu)+side*16, y(cv)-13, f'{cv:.3f}', 20, TEAL,
               'start' if side > 0 else 'end', 700)
    s.text(1080, y(floor)+24, f'下限 √α ≈ {floor:.3f}', 20, GOLD, weight=700)
    card(s, 851, 747, 667, 107, MINT, 'CV² = 1/μ + α',
         ('增加测序深度不能替代独立生物学重复。',))
    s.foot('曲线由 Poisson 与负二项（NB2）均值–方差公式直接计算。右图纵轴为 CV，平方后才得到 CV²。')
    s.model(dict(mu_range=[10, 1000], variance_anchor_mu=100, variance_series=series,
                 cv_alpha=a, cv_at_10=math.sqrt(1/10+a), cv_at_1000=math.sqrt(1/1000+a),
                 cv_limit=floor))
    return s.save()


def vst_pca():
    s = SVG('04-01-vst-rlog-and-pca-traps.svg', '方差稳定变换与样本探索',
            '原始计数、高低表达基因的变换结果，以及 PCA 和热图的读图边界', 1045)
    pair(s, 784, ('原始 counts、log₂(K+1) 与 VST', '同一 NB2 模型下的基因行 SD 趋势（理论近似）'),
         ('三种常见误读', '在样本探索中分别核对变换参数、特征筛选与颜色尺度'))
    alpha = .01
    means = [10**(-1+i/45) for i in range(181)]
    raw_sd = [math.sqrt(mu+alpha*mu**2) for mu in means]
    log_sd = [sd / ((mu+1)*math.log(2)) for mu, sd in zip(means, raw_sd)]
    vst_sd = math.sqrt(alpha)/math.log(2)
    xticks = (.1, 1, 10, 100, 1000)
    key(s, 148, 278, '原始 counts', CORAL)
    x, y = log_axes(s, 151, 338, 564, 162, xticks, (.3, 1, 3, 10, 30, 100),
                    (.1, 1000), (.22, 140), '基因平均计数 μ（低 → 中 → 高）', '原始行 SD · 对数刻度',
                    log_y=True)
    s.poly([(x(mu), y(sd)) for mu, sd in zip(means, raw_sd)], CORAL, 3.6)
    key(s, 148, 622, 'log₂(K+1)', BLUE, '8 5')
    key(s, 393, 622, 'VST（高端对齐 log₂ 尺度）', TEAL)
    x, y = log_axes(s, 151, 682, 564, 146, xticks, (0, .2, .4, .6, .8),
                    (.1, 1000), (0, .84), '基因平均计数 μ（低 → 中 → 高）', '变换后行 SD')
    s.poly([(x(mu), y(sd)) for mu, sd in zip(means, log_sd)], BLUE, 3.6, stroke_dasharray='8 5')
    s.line(x(means[0]), y(vst_sd), x(means[-1]), y(vst_sd), TEAL, 3.6)

    card(s, 847, 269, 670, 135, SKY, '01   blind = FALSE',
         ('按设计估计或沿用均值–离散度趋势，避免强处理效应抬高趋势。',
          '变换矩阵仍保留处理、批次和供体效应。'), BLUE)
    card(s, 847, 421, 670, 135, ROSE, '02   避免用 DEG 子集做 PCA',
         ('按组间差异挑基因后再用 PCA 展示分组，会形成循环论证。',
          '质控可在保留基因中按整体变异筛选，避开差异检验结果。'), CORAL)
    s.rect(847, 573, 670, 329, MINT, r=12)
    s.text(867, 609, '03   逐行 Z-score 表示行内相对偏离', 22, TEAL, weight=700)
    heatmap = [(10, 12), (10000, 20000)]
    zscores = [[(value-sum(row)/len(row))/stdev(row) for value in row] for row in heatmap]
    for x0, text in ((1001, '原始表达'), (1361, '逐行 Z-score')):
        center(s, x0, 652, text, 18, MUTED)
    for i, (row, z) in enumerate(zip(heatmap, zscores)):
        top = 668+i*58
        for j, (value, score) in enumerate(zip(row, z)):
            x0 = 877+j*125
            s.rect(x0, top, 121, 47, 'white', r=6)
            center(s, x0+60, top+31, f'{value:,}', 21, INK, 700)
            x1 = 1237+j*125
            fill, color = (SKY, BLUE) if score < 0 else (ROSE, CORAL)
            s.rect(x1, top, 121, 47, fill, r=6)
            center(s, x1+60, top+31, f'{score:+.2f}', 21, color, 700)
    s.text(867, 828, '两行显示相同的蓝红对比，原始表达和变化幅度相差很大。', 19, INK)
    s.text(867, 870, 'rlog 在低计数端正则化样本效应，也可用于探索。', 18, TEAL, weight=700)
    s.foot('左图固定 α = 0.01，按 SD[h(K)] ≈ |h′(μ)|·SD(K) 计算，极低均值处仅作趋势示意。右图按样本 SD 做行标准化。')
    s.model(dict(alpha=alpha, means=means, raw_sd=raw_sd, log2p1_sd=log_sd, vst_sd=vst_sd,
                 heatmap_values=heatmap, row_zscores=zscores,
                 blind=False))
    return s.save()


def design_contrast():
    s = SVG('04-02-design-matrix-and-interaction-contrast.svg', '配对设计与交互对比中的协方差',
            '供体内比较共享基线，复合对比的标准误取决于系数之间的协方差', 1050)
    pair(s, 783, ('配对设计  ~ donor + condition', '以供体 A、对照 C 为参考，三位供体的处理效应均为 2×'),
         ('交互设计  ~ sex * condition', '女性 F 与对照 C 为参考，比较各性别内的处理效应'))
    control, treated = (20, 100, 50), (40, 200, 100)
    x, y = axes(s, 156, 311, 543, 225, (), (), 1, 215,
                '同一供体内比较 C 与 T', '表达量（算例单位）')
    y_tick_marks(s, 156, y, (0, 50, 100, 150, 200))
    for condition, xpos in (('对照 C', 0.22), ('处理 T', .78)):
        center(s, x(xpos), 567, condition, 19, INK, 700)
    for donor, c, t, color, dash in zip('ABC', control, treated, (TEAL, BLUE, GOLD), (None, '9 5', '3 5')):
        left, right = x(.22), x(.78)
        s.line(left, y(c), right, y(t), color, 3, dash=dash)
        s.circle(left, y(c), 6.5, color, 'white')
        s.circle(right, y(t), 6.5, color, 'white')
        s.text(left-16, y(c)+6, f'{donor}   {c}', 18, color, 'end', 700)
        s.text(right+16, y(t)+6, f'{t}', 18, color, weight=700)
    betas = [math.log2(control[0]), *(math.log2(c/control[0]) for c in control[1:]),
             math.log2(treated[0]/control[0])]
    s.text(86, 648, f'β₀ ≈ {betas[0]:.2f}     β_B ≈ {betas[1]:.2f}     β_C ≈ {betas[2]:.2f}', 21, MUTED)
    s.text(86, 682, f'共同处理效应   β_T = log₂(2) = {betas[3]:.1f}', 23, TEAL, weight=700)
    variance, cov = 100, 80
    independent, paired = 2*variance, 2*variance-2*cov
    s.text(86, 734, '差值方差 Var(D) 的独立算例', 22, INK, weight=700)
    for i, (label, value, color) in enumerate((('独立组', independent, CORAL), ('供体内配对', paired, TEAL))):
        by = 759+i*49
        s.text(86, by+21, label, 19, color, weight=700)
        s.rect(238, by, value*1.95, 27, color, r=4)
        s.text(252+value*1.95, by+21, value, 20, color, weight=700)
    s.text(86, 894, f'Var(D) = {variance} + {variance} − 2 × {cov} = {paired}', 22, TEAL, weight=700)

    expression = ((10, 20), (20, 80))
    female, male = [math.log2(t/c) for c, t in expression]
    interaction = male-female
    s.text(847, 281, '格内为表达量 q，括号内为 log₂ q 的模型项。', 19, MUTED)
    table(s, (846, 951, 1129, 1518), 304, 70,
          ('性别', '对照 C', '处理 T'),
          (('女性 F', '10  (β₀)', '20  (β₀ + β_T)'),
           ('男性 M', '20  (β₀ + β_M)', '80  (β₀ + β_M + β_T + β_MT)')),
          highlights=(1,))
    s.text(847, 558, f'女性   β_T = {female:.0f}（{2**female:.0f}×）', 22, BLUE, weight=700)
    s.text(1108, 558, f'男性   β_T + β_MT = {male:.0f}（{2**male:.0f}×）', 22, TEAL, weight=700)
    s.text(847, 604, f'交互   β_MT = {interaction:.0f}，处理倍数之比 = 4 / 2 = {2**interaction:.0f}×', 23, INK, weight=700)
    s.line(846, 628, 1518, 628, GRID)
    v_t, v_mt, cov_beta = .04, .09, -.02
    se = math.sqrt(v_t+v_mt+2*cov_beta)
    uncorrelated_se = math.sqrt(v_t+v_mt)
    card(s, 846, 650, 672, 153, MINT, '男性复合对比   c = (0, 0, 1, 1)ᵀ',
         ('Var(θ̂) = cᵀ V c，系数按 β₀、β_M、β_T、β_MT 排列。',
          f'SE = √[0.04 + 0.09 + 2(−0.02)] = {se:.2f}'))
    card(s, 846, 817, 672, 97, ROSE, '省略协方差会算错标准误',
         (f'把协方差当成 0 会得到 √0.13 ≈ {uncorrelated_se:.3f}。',), CORAL)
    s.foot('左侧表达量与方差分别来自独立教学例。一个供体的一对样本代表一个独立生物学单位。')
    matrix = [[1, int(i == 1), int(i == 2), condition] for i in range(3) for condition in (0, 1)]
    s.model(dict(donors=list('ABC'), control=control, treated=treated, paired_design_matrix=matrix,
                 paired_beta=betas, state_variance=variance, paired_covariance=cov,
                 var_paired=paired, var_independent=independent, interaction_expression=expression,
                 female_lfc=female, male_lfc=male, interaction_lfc=interaction, ratio_of_ratios=2**interaction,
                 male_contrast=[0, 0, 1, 1], contrast_covariance=[[v_t, cov_beta], [cov_beta, v_mt]],
                 male_se=se, se_ignoring_covariance=uncorrelated_se))
    return s.save()


def shrinkage_threshold():
    s = SVG('04-02-apeglm-shrinkage-and-lfc-threshold.svg', 'LFC 收缩与效应阈值检验',
            '收缩估计的幅度取决于数据精度。检验能否超过 2 倍时，需要对照区间零假设。', 1030)
    pair(s, 765, ('正态收缩算例与 apeglm 重尾先验', '共同的未收缩估计 b = 3.0，正态先验方差 τ² = 1'),
         ('阈值检验  H₀: |β| ≤ 1', '点为未收缩估计，横线为近似 95% Wald 区间'))
    tau2, b = 1, 3.0
    ses = (2.0, .25)
    means = [tau2*b/(tau2+se**2) for se in ses]
    sds = [math.sqrt(tau2*se**2/(tau2+se**2)) for se in ses]
    table(s, (83, 255, 379, 550, 752), 269, 50,
          ('基因', '抽样 SE', '后验均值', '后验 SD'),
          [('高噪音', f'{ses[0]:.1f}', f'{means[0]:.2f}', f'{sds[0]:.3f}'),
           ('高精度', f'{ses[1]:.2f}', f'{means[1]:.3f}', f'{sds[1]:.3f}')],
          highlights=(0, 1))
    key(s, 92, 464, '正态  N(0, 1)', BLUE, '8 5')
    key(s, 363, 464, 'Cauchy  位置 0、尺度 1', TEAL)
    x, y = axes(s, 149, 530, 566, 184, (-5, -3, -1, 0, 1, 3, 5), (-6, -4, -2, 0),
                5, .15, '先验效应 β（log₂FC）', 'log₁₀ 先验密度', xmin=-5, ymin=-6.2)
    effects = [i/20 for i in range(-100, 101)]
    s.poly([(x(e), y((-e**2/2-math.log(2*math.pi)/2)/math.log(10))) for e in effects],
           BLUE, 3.2, stroke_dasharray='8 5')
    s.poly([(x(e), y(-math.log10(math.pi*(1+e**2)))) for e in effects], TEAL, 3.6)
    card(s, 83, 808, 670, 93, SAND, '普通 Wald P 值沿用未收缩的 MLE',
         ('使用未收缩估计及其抽样 SE 计算 Wald 统计量。',), GOLD)

    estimates = (1.2, .5, 2.0)
    test_ses = (.5, .1, .2)
    intervals = [(value-1.96*se, value+1.96*se) for value, se in zip(estimates, test_ses)]
    threshold = 1
    xlim = (-1.4, 2.6)
    # Place the null band behind the intervals on the same horizontal scale.
    x_left, plot_top, plot_width, plot_height = 951, 326, 530, 297
    x_threshold = x_left + plot_width*(-threshold-xlim[0])/(xlim[1]-xlim[0])
    band_width = plot_width*(2*threshold)/(xlim[1]-xlim[0])
    s.rect(x_threshold, plot_top, band_width, plot_height, SAND, r=0)
    x, _ = axes(s, x_left, plot_top, plot_width, plot_height, (-1, 0, 1, 2), (),
                xlim[1], 1, '未收缩效应 β̂（log₂FC）', '估计 ± SE 与 95% 区间', xmin=xlim[0])
    for boundary in (-threshold, 0, threshold):
        s.line(x(boundary), plot_top, x(boundary), plot_top+plot_height, MUTED, 1.3, dash='5 5')
    for i, (name, color, estimate, se, (lower, upper)) in enumerate(zip(
        'ABC', (CORAL, BLUE, TEAL), estimates, test_ses, intervals,
    )):
        yy = 390+i*84
        s.text(882, yy+6, name, 23, color, weight=700)
        s.line(x(lower), yy, x(upper), yy, color, 3.4)
        for end in (lower, upper):
            s.line(x(end), yy-8, x(end), yy+8, color, 2)
        s.circle(x(estimate), yy, 7, color, 'white', 1.7)
        center(s, x(2.04), yy-18, f'{estimate:.1f} ± {se:.1f}   [{lower:.2f}, {upper:.2f}]',
               17, color, 700)
    for i, (label, color) in enumerate((
        ('A   拒绝 β = 0，超过 1 的证据不足（0.4 SE）', CORAL),
        ('B   显著偏离 0，95% 区间完全落在阈值带内', BLUE),
        ('C   超过 +1 边界 5.0 SE，支持大于 2 倍', TEAL),
    )):
        s.text(852, 724+i*37, label, 19, color, weight=700)
    card(s, 846, 818, 672, 83, SAND, '阈值带 [−1, +1] 对应 0.5× 至 2×',
         ('上升 50% 对应 log₂(1.5) ≈ 0.585。',), GOLD)
    s.foot('左表为正态似然与正态先验的解析结果。重尾曲线展示 apeglm 所用的先验族，尺度 1 用于示意。')
    s.model(dict(mle=b, prior_variance=tau2, normal_sampling_se=ses, normal_posterior_mean=means,
                 normal_posterior_sd=sds, cauchy_location=0, cauchy_scale=1, threshold=threshold,
                 threshold_band=[-threshold, threshold], estimates=estimates, test_ses=test_ses,
                 wald95=intervals, z_above_positive_boundary=[(e-threshold)/se for e, se in zip(estimates, test_ses)],
                 lfc_50pct=math.log2(1.5)))
    return s.save()


def ora_gsea():
    s = SVG('04-02-ora-background-and-gsea-walk.svg', '通路富集：背景全集与全排序游走',
            'ORA 对入围列表检验重叠，GSEA 沿带符号的全基因排序累积命中和未命中步长', 1050)
    pair(s, 783, ('ORA  超几何检验与背景宇宙', 'N 为可进入候选列表的背景基因数，K 为其中的通路成员数'),
         ('GSEA  8 基因不加权示例', '命中 +1/3，未命中 −1/5。由排序起点的 0 开始累积。'))
    N, K, n, k = 20, 5, 4, 3
    expected = n*K/N
    fold = k/expected
    numerator = sum(math.comb(K, hit)*math.comb(N-K, n-hit) for hit in range(k, min(K, n)+1))
    denominator = math.comb(N, n)
    p = numerator/denominator
    table(s, (83, 263, 418, 564, 752), 272, 51,
          ('筛选结果', '通路内', '通路外', '合计'),
          (('入围', f'k = {k}', n-k, f'n = {n}'),
           ('未入围', K-k, N-K-n+k, N-n),
           ('合计', f'K = {K}', N-K, f'N = {N}')), highlights=(0,))
    card(s, 83, 498, 670, 132, SKY, f'单侧精确 P(X ≥ {k}) = {numerator}/{denominator} ≈ {p:.4f}',
         (f'随机期望重叠  nK/N = {expected:.0f} 个',
          f'富集倍数  k / (nK/N) = {fold:.1f}×'), BLUE)
    backgrounds = (13000, 22000)
    for j, (bg, title, fill, color) in enumerate(zip(
        backgrounds, ('当前组织实测并进入检验', '误用全基因组注释'), (MINT, ROSE), (TEAL, CORAL),
    )):
        left = 83+j*343
        s.rect(left, 661, 327, 101, fill, r=10)
        s.text(left+17, 698, f'{bg:,}', 28, color, weight=700)
        s.text(left+17, 735, title, 19, color, weight=700)
    s.text(86, 810, '若 K、n、k 固定，增大 N 会压低期望重叠并夸大显著性。', 19, INK)
    s.text(86, 853, '实际分析需在有效背景中重新统计 K，再计算超几何 P。', 19, MUTED)
    s.text(86, 894, '背景与候选列表须统一基因 ID 并去重。', 18, MUTED)

    ranks = (1, 2, 6)
    hit_step, miss_step = Fraction(1, len(ranks)), -Fraction(1, 8-len(ranks))
    running = [Fraction(0)]
    for rank in range(1, 9):
        running.append(running[-1]+(hit_step if rank in ranks else miss_step))
    es = max(running)
    peak_rank = running.index(es)
    leading = [rank for rank in ranks if rank <= peak_rank]
    x, y = axes(s, 924, 339, 559, 288, range(9), (), 8.25, .84,
                '全基因排序名次（0 为起点）', '运行富集分数', xmin=-.2, ymin=-.07)
    y_tick_marks(s, 924, y, (0, .2, .4, .6, .8))
    s.line(x(0), y(0), x(8), y(0), MUTED, 1.2, dash='5 5')
    s.poly([(x(i), y(float(value))) for i, value in enumerate(running)], BLUE, 3.8)
    label_offsets = ((-20, -19), (0, -23), (10, -23), (9, -23),
                     (-5, -35), (0, -22), (10, -23), (12, -20))
    for i, value in enumerate(running):
        color = TEAL if i in ranks else BLUE
        s.circle(x(i), y(float(value)), 7 if i in ranks else 5.5,
                 color if i in ranks else 'white', 'white' if i in ranks else color, 2)
        if i:
            dx, dy = label_offsets[i-1]
            label = f'{float(value):.3f}' if value else '0'
            center(s, x(i)+dx, y(float(value))+dy, label, 18, color, 700)
    s.text(x(peak_rank)+36, y(float(es))-26, 'ES 峰值', 19, TEAL, weight=700)
    s.line(x(1)-19, 719, x(peak_rank)+19, 719, TEAL, 2.5)
    for edge in (x(1)-19, x(peak_rank)+19):
        s.line(edge, 712, edge, 725, TEAL, 2.5)
    s.text(x(peak_rank)+35, 726, 'Leading Edge：峰值以前及峰值处的命中（1、2）', 18, TEAL, weight=700)
    card(s, 846, 765, 672, 136, MINT, 'NES  标准化富集分数',
         ('用置换零分布标准化 ES，便于比较不同大小的基因集。',
          '第 6 名也是通路成员，位于本例的前沿子集之外。'))
    s.foot('ORA 背景规模示例说明分母偏差。GSEA 曲线以精确分数计算，逐步显示值四舍五入至三位小数。')
    s.model(dict(ora=dict(N=N, K=K, n=n, k=k, rows=[[k, n-k], [K-k, N-K-n+k]],
                          expected_overlap=expected, enrichment_fold=fold, numerator=numerator,
                          denominator=denominator, p_value=p, background_sizes=backgrounds),
                 gsea=dict(n_genes=len(running)-1, hit_ranks=ranks, hit_step=float(hit_step),
                           miss_step=float(miss_step), start=0, running_scores=list(map(float, running[1:])),
                           peak_rank=peak_rank, es=float(es), leading_edge=leading)))
    return s.save()


FIGURES = (tpm_cpm, nb_dispersion, vst_pca, design_contrast, shrinkage_threshold, ora_gsea)


def audit(paths, report):
    from validate_popgen_figures import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='omics12-preview-'))
    results = [audit_svg(path, ET.parse(path).getroot(), preview_dir=preview_dir) for path in paths]
    issue_keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    totals = {key: sum(len(result[key]) for result in results) for key in issue_keys}
    xml_valid = sum(result['xml_valid'] for result in results)
    payload = dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir),
                   xml_valid=xml_valid, figures=results, totals=totals)
    report.write_text(json.dumps(payload, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(f'xml_valid={xml_valid} ' + ' '.join(f'{key}={value}' for key, value in totals.items()))
    return xml_valid == len(FIGURES) and not any(totals.values())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='run the rendered SVG validator and write its JSON report')
    args = parser.parse_args()
    paths = [plot() for plot in FIGURES]
    for path in paths:
        print(path.name)
    return 1 if args.audit and not audit(paths, args.audit) else 0


if __name__ == '__main__':
    raise SystemExit(main())
