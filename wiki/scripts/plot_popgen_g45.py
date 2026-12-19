#!/usr/bin/env python3
"""Generate the six chapter 02-04/05 teaching SVGs from any directory.

The numerical examples are calculated below. Unmeasured profiles and
genealogies are marked as schematics. No third-party packages are needed.
"""

import math
from decimal import Decimal, ROUND_HALF_UP

from plot_popgen_figures import C, SVG, axes, tajima


TEAL_WASH = '#E7F2F0'
CORAL_WASH = '#F7EBE7'
BLUE_WASH = '#E9F0F7'


def save(s, model):
    s.model(model)
    return s.save()


def swatch(s, x, y, label, color, dash=None):
    s.line(x, y - 6, x + 29, y - 6, color, 3.5, dash=dash)
    s.text(x + 39, y, label, 18, color)


def gaussian(x, center=0, sigma=1):
    return math.exp(-0.5 * ((x - center) / sigma) ** 2)


def fst_estimators():
    s = SVG('02-04-fst-estimators-and-window-bias.svg', 'FST 的频率尺度与窗口汇总',
            '基线杂合度影响比值；保留抽样负值，并按位点分母加权汇总', 1000)
    s.panel(48, 158, 740, 735, 'A', '基线频率与有限样本', '等权 Wright–Nei 定义｜两例均为 |Δp| = 0.20')
    s.panel(812, 158, 740, 735, 'B', '同一窗口的两种汇总', '双等位 Hudson 算例｜拷贝数 n₁ = n₂ = 8')

    frequency_examples = []
    for i, (p, q) in enumerate(((.1, .3), (.4, .6))):
        mean = (p + q) / 2
        hs, ht = p * (1 - p) + q * (1 - q), 2 * mean * (1 - mean)
        fst = (ht - hs) / ht
        frequency_examples.append(dict(p=[p, q], hs=hs, ht=ht, fst=fst))
        x = 86 + 345 * i
        color = (C['teal'], C['blue'])[i]
        s.rect(x, 269, 322, 128, (TEAL_WASH, BLUE_WASH)[i], r=11)
        s.text(x + 18, 303, f'(p₁, p₂) = ({p:.2f}, {q:.2f})', 21, color, weight=700)
        s.text(x + 18, 338, f'Hₛ = {hs:.2f}    Hₜ = {ht:.2f}', 18)
        s.text(x + 18, 375, f'FST = {fst:.4f}', 25, color, weight=700)

    s.line(86, 424, 750, 424)
    s.text(86, 465, '真实 FST = 0 时的 Hudson 窗口估计', 22, weight=700)
    s.text(86, 499, '以对称曲线示意零附近的波动', 18, C['muted'])
    left, center, right, baseline = 108, 418, 728, 700
    curve = [(left + i * (right - left) / 120,
              baseline - 147 * gaussian((i - 60) / 20)) for i in range(121)]
    negative = [(left, baseline), *curve[:61], (center, baseline)]
    s.path('M ' + ' L '.join(f'{x:.3f},{y:.3f}' for x, y in negative) + ' Z',
           'none', 0, '#EDD0C8')
    s.poly(curve, C['blue'], 3.5)
    s.line(left, baseline, right, baseline, C['muted'])
    s.line(center, 540, center, baseline + 5, C['muted'], dash='5 5')
    s.text(center, 729, '0', 19, anchor='middle')
    s.text(259, 729, '负估计', 18, C['coral'], 'middle')
    s.text(577, 729, '正估计', 18, C['blue'], 'middle')
    s.line(262, 758, 412, 758, C['coral'], 2, arrow=True)
    s.text(86, 816, '把阴影中的负值移到 0，正值照常保留', 20)
    s.text(86, 854, '截零后的平均值向上偏移', 22, C['coral'], weight=700)

    n1 = n2 = 8
    frequencies = [(0.25, 0.75), (0.125, 0.125)]
    sites = []
    for p, q in frequencies:
        numerator = (p - q)**2 - p * (1 - p) / (n1 - 1) - q * (1 - q) / (n2 - 1)
        denominator = p * (1 - q) + q * (1 - p)
        sites.append((numerator, denominator))
    nums, dens = zip(*sites)
    ratios = [n / d for n, d in sites]
    ratio_sum = sum(nums) / sum(dens)
    mean_ratio = sum(ratios) / len(sites)
    columns = (885, 1027, 1179, 1311, 1448)
    for x, label in zip(columns, ('位点', '(p₁, p₂)', '分子 Nᵢ', '分母 Dᵢ', '单点 FST')):
        s.text(x, 308, label, 19, C['muted'], 'middle')
    s.line(850, 326, 1514, 326)
    for i, ((p, q), (n, d), ratio) in enumerate(zip(frequencies, sites, ratios), 1):
        y = 334 + 67 * (i - 1)
        s.rect(850, y, 664, 59, '#EDF2F5', r=7)
        # Display the exact half-way value −0.03125 as −0.0313, as in the task list.
        rounded_n = Decimal(n).quantize(Decimal('0.0001'), rounding=ROUND_HALF_UP)
        values = (str(i), f'({p:g}, {q:g})', f'{rounded_n:.4f}', f'{d:.4f}', f'{ratio:+.4f}')
        for x, value in zip(columns, values):
            s.text(x, y + 38, value.replace('-', '−'), 22, anchor='middle', weight=600)
    for y, title, expression, color, fill in [
        (510, 'Ratio of sums｜先求和，再相除',
         f'{sum(nums):.4f} / {sum(dens):.4f} ≈ {ratio_sum:.4f}', C['teal'], TEAL_WASH),
        (672, 'Mean of ratios｜对单点比值等权平均',
         f'({ratios[0]:.4f} − {abs(ratios[1]):.4f}) / 2 ≈ {mean_ratio:.4f}', C['coral'], CORAL_WASH),
    ]:
        s.rect(850, y, 664, 131, fill, r=12)
        s.text(874, y + 40, title, 21, color, weight=700)
        s.text(874, y + 94, expression, 31, color, weight=700)
    s.text(850, 852, '等权平均使小分母位点的负值对窗口结果影响更大。', 20)
    s.foot('Hudson 抽样曲线仅示意截零偏倚；实际分布可偏斜。窗口估计使用各位点的原始分子与分母。')
    return save(s, dict(frequency_examples=frequency_examples, sample_allele_counts=[n1, n2],
                        allele_frequencies=frequencies, sites=sites,
                        ratio_of_sums=ratio_sum, mean_of_ratios=mean_ratio))


def fst_scenarios():
    s = SVG('02-04-fst-dxy-pi-four-scenarios.svg', '同一个 FST 峰，可以来自不同演化过程',
            '对齐 π、相对分化 FST 与绝对分化 dXY；浅色竖带标出同一候选窗口', 1040)
    swatch(s, 211, 177, 'πX（群体 X）', C['teal'])
    swatch(s, 475, 177, 'πY（群体 Y）', C['blue'], '8 5')
    swatch(s, 740, 177, '基因组背景（π 取两群均值）', C['muted'], '3 5')
    scenarios = [
        ('近期搭便车', 'X 受选', (-5.9, 0, 0), .17, 'πX 谷，FST 峰', 'dXY 基本持平'),
        ('生殖隔离岛', '持续基因流下的屏障', (-5.7, -5.9, 5.3), .18, '两群 π 均下降', 'FST 与 dXY 同步升高'),
        ('背景选择伪岛', '低重组 / BGS', (-6.8, -7.3, -5.6), .25, 'π 双谷，FST 高峰', 'dXY 常正常或偏低'),
        ('适应性基因渗入', 'X 受体，Y 供体', (1.2, 0, -3.25), .17, '受体 π 局部升高', '与供体的 dXY、FST 降低'),
    ]
    rows = [
        (319, '群内 π', 0, 10, [0, 5, 10], C['teal']),
        (491, '相对 FST', 0, 1, [0, .5, 1], C['coral']),
        (663, '绝对 dXY', 0, 18, [0, 9, 18], C['purple']),
    ]
    s.text(54, 247, '每位点差异', 18, C['muted'], weight=700)
    s.text(54, 275, 'π、dXY × 10⁻³', 18, C['muted'])
    baseline = (7.7, 8.3, 12)
    pi_x, pi_y, dxy = baseline
    mean_pi = (pi_x + pi_y) / 2
    references = (mean_pi, 1 - mean_pi / dxy, dxy)
    for y, label, lo, hi, ticks, color in rows:
        s.text(54, y + 40, label, 19, color, weight=700)
        for tick in ticks:
            yy = y + 103 * (hi - tick) / (hi - lo)
            s.text(177, yy + 6, f'{tick:g}', 16, C['muted'], 'end')

    for j, (title, sub, effects, sigma, note1, note2) in enumerate(scenarios):
        x = 194 + 342 * j
        s.panel(x, 211, 332, 727, 'ABCD'[j], title, sub)
        x0, x1 = x + 22, x + 310
        mid = (x0 + x1) / 2
        s.rect(mid - 32, 315, 64, 455, '#ECF2F4', r=4)
        values = []
        for i in range(101):
            distance = 2 * i / 100 - 1
            px, py, dxy = (b + a * gaussian(distance, sigma=sigma) for b, a in zip(baseline, effects))
            values.append((px, py, 1 - (px + py) / (2 * dxy), dxy))
        for ri, (y, _, lo, hi, ticks, _) in enumerate(rows):
            def y_pos(v):
                return y + 103 * (hi - v) / (hi - lo)

            for tick in ticks:
                s.line(x0, y_pos(tick), x1, y_pos(tick), C['grid'])
            s.line(x0, y_pos(references[ri]), x1, y_pos(references[ri]), '#8B9BA8', 1.4, '3 5')
            series = (((0, C['teal'], None), (1, C['blue'], '8 5')),
                      ((2, C['coral'], None),), ((3, C['purple'], None),))[ri]
            for col, color, dash in series:
                s.poly([(x0 + (x1 - x0) * i / 100, y_pos(v[col])) for i, v in enumerate(values)],
                       color, 3, stroke_dasharray=dash)
        s.line(x0, 808, x1, 808, C['muted'], arrow=True)
        s.text(mid, 841, '染色体坐标', 17, C['muted'], 'middle')
        s.text(x + 22, 883, note1, 19, weight=700)
        s.text(x + 22, 913, note2, 18, C['purple'], weight=600)
    s.foot('机制示意。每条 FST 曲线按 1 − (πX + πY) / (2dXY) 计算；渗入情境的群间比较固定为受体 X 与供体 Y。')
    return save(s, dict(background_pi_x_pi_y_dxy_milli=baseline,
                 scenarios=[dict(name=row[0], effects_milli=row[2], sigma=row[3]) for row in scenarios]))


def ibd_roh():
    s = SVG('02-04-ibd-grm-and-roh-coalescence.svg', '从共享拷贝到近交片段',
            'IBD 追踪同祖共享；GRM 衡量群体中心化后的关系；ROH 反映个体内同祖纯合', 1260)
    s.panel(48, 158, 1504, 417, 'A', '两类一级亲属的 IBD 与中心化 GRM')
    s.panel(48, 597, 1504, 558, 'B', 'ROH 的遗传长度定年与物理区间并集')
    s.line(798, 237, 798, 543)
    s.line(798, 675, 798, 1118)
    colors = ('#A2AEB9', C['teal'], C['purple'])
    s.text(85, 257, '同祖共享的拷贝数', 21, weight=700)
    for k, color in enumerate(colors):
        swatch(s, 88 + 202 * k, 297, f'IBD{k} · {k} 条', color)
    segments = [(0, .125), (1, .25), (2, .125), (0, .125), (2, .125), (1, .25)]
    for y, label, pieces in [(343, '亲子', [(1, 1)]), (437, '全同胞', segments)]:
        s.text(88, y + 27, label, 21, weight=700)
        x = 193
        for state, fraction in pieces:
            width = 550 * fraction
            s.rect(x, y, width, 36, colors[state], '#FFFFFF', r=3)
            x += width
    s.text(193, 406, 'IBD1 = 100%', 19, C['teal'])
    s.text(193, 505, '期望：IBD0 25% / IBD1 50% / IBD2 25%', 19)

    s.text(838, 257, 'VanRaden GRM：按位点减去群体均值', 21, weight=700)
    s.text(838, 297, 'Mᵢⱼ = mᵢⱼ − 2pⱼ；以下示例 p = 0.5', 19)
    mid = 1168
    s.line(906, 372, 1430, 372, C['muted'])
    for x, label, color in [(916, 'm = 0', C['blue']), (mid, '2p = 1', C['muted']), (1420, 'm = 2', C['coral'])]:
        s.line(x, 363, x, 381, color, 2)
        s.text(x, 344, label, 19, color, 'middle', 600)
    s.line(mid - 8, 405, 916, 405, C['blue'], 2, arrow=True)
    s.line(mid + 8, 405, 1420, 405, C['coral'], 2, arrow=True)
    s.text(1036, 437, '−1', 20, C['blue'], 'middle', 700)
    s.text(1298, 437, '+1', 20, C['coral'], 'middle', 700)
    s.text(838, 475, '同向偏差 → 正乘积；反向偏差 → 负乘积', 20)
    s.text(838, 509, 'G = MMᵀ / Σⱼ 2pⱼ(1 − pⱼ)', 20, weight=600)
    s.text(838, 541, '跨位点累加得到的 Gᵢₖ 可正可负，取决于参考频率。', 18, C['muted'])

    s.text(85, 700, 'E[L] ≈ 100 / (2g) cM', 23, C['teal'], weight=700)
    ages = [5, 25, 100]
    lengths = [50 / g for g in ages]
    x, y = axes(s, 147, 780, 568, 201, [], [0, 2, 4, 6, 8, 10], math.log10(110), 11.3,
                '距共同祖先的代数 g（对数刻度）', '期望长度（cM）', xmin=math.log10(4))
    s.poly([(x(math.log10(g)), y(50 / g)) for g in (4.5 + i * 105.5 / 300 for i in range(301))], C['teal'], 3)
    for g, length in zip(ages, lengths):
        xx = x(math.log10(g))
        s.circle(xx, y(length), 5, C['teal'], '#FFFFFF')
        s.line(xx, 981, xx, 987, C['muted'])
        s.text(xx, 1011, g, 17, C['muted'], 'middle')
        s.text(xx + (15 if g < 100 else -14), y(length) - 10, f'{length:g} cM',
               19, C['teal'], 'start' if g < 100 else 'end', 700)
    s.text(85, 1104, '遗传长度是期望值。物理长度换算依赖局部重组率。', 18, C['muted'])

    s.text(838, 700, '10 Mb 可评估常染色体', 22, weight=700)
    s.text(838, 735, '三条原始记录', 18, C['muted'])
    intervals = [(1, 4), (3, 5), (8, 9)]
    union = [intervals[0]]
    for start, end in intervals[1:]:
        if start <= union[-1][1]:
            union[-1] = (union[-1][0], max(end, union[-1][1]))
        else:
            union.append((start, end))
    distance = lambda mb: 1060 + 44 * mb
    for i, (start, end) in enumerate(intervals):
        yy = 748 + 39 * i
        s.text(848, yy + 18, f'[{start}, {end})', 18)
        s.rect(distance(start), yy, 44 * (end - start), 23, C['blue'], r=4)
    s.text(848, 894, '合并后的并集', 18, C['teal'], weight=700)
    for start, end in union:
        s.rect(distance(start), 877, 44 * (end - start), 25, C['teal'], r=4)
    s.line(distance(0), 923, distance(10), 923, C['muted'])
    for mb in (0, 1, 3, 4, 5, 8, 9, 10):
        xx = distance(mb)
        s.line(xx, 923, xx, 931, C['muted'])
        s.text(xx, 954, mb, 16, C['muted'], 'middle')
    s.text(848, 952, '物理坐标（Mb）', 17, C['muted'])
    covered = sum(b - a for a, b in union)
    raw = sum(b - a for a, b in intervals)
    s.rect(838, 981, 676, 126, TEAL_WASH, r=12)
    s.text(860, 1022, f'并集 {covered} Mb → F(ROH) = {covered} / 10 = {covered/10:.2f}',
           25, C['teal'], weight=700)
    s.text(860, 1075, f'直接累加得 {raw} Mb，重复计算了重叠的 {raw-covered} Mb。', 19, C['coral'])
    s.foot('IBD 条带为无近交一级亲属的教学示例；全同胞的比例是期望。F(ROH) 的分母只计可评估常染色体。')
    return save(s, dict(sibling_segments=segments, age_generations=ages, expected_cm=lengths,
                 intervals_mb=intervals, union_mb=union, callable_mb=10,
                 raw_length_mb=raw, union_length_mb=covered, f_roh=covered / 10))


def genealogy(s, x, y, w, h, tree, accent):
    """Draw a schematic tree with eight evenly spaced present-day haplotypes."""
    tips = iter(x + w * i / 7 for i in range(8))

    def draw(node):
        if node is None:
            xx = next(tips)
            s.circle(xx, y + h, 3.5, C['muted'])
            return xx, y + h, 1
        depth, highlighted, *children = node
        py = y + h * (1 - depth)
        positions = [draw(child) for child in children]
        px = (positions[0][0] + positions[-1][0]) / 2
        color = accent if highlighted else C['muted']
        for cx, cy, count in positions:
            s.path(f'M {px:.3f},{py:.3f} H {cx:.3f} V {cy:.3f}', color,
                   1.25 + .65 * count)
        return px, py, sum(count for _, _, count in positions)

    draw(tree)


def sweep_signatures():
    s = SVG('02-05-sweep-signatures-and-confounders.svg', '五种演化模式的联合指纹',
            '在同一列读取局部多样性、极化位点频率谱与单倍型谱系', 1130)
    pair = (.14, False, None, None)
    shallow_pair = (.08, False, None, None)
    cases = [
        ('中性参照', '常量群体大小', C['blue'], 0, .2,
         [42, 21, 14, 10.5, 8.4, 7, 6, 5.25, 4.67],
         (.59, False, (.31, False, None, pair, None), (.41, False, pair, pair)),
         '无集中谷', '低频衍生较多', '分支深浅交错'),
        ('硬扫荡', '单一优势背景', C['coral'], -.83, .16,
         [56, 23, 11, 6, 5, 6, 10, 18, 31],
         (.43, True, (.18, True, (.07, True, None, None, None),
                      (.10, True, None, None, None, None)), None),
         '窄而深的多样性谷', '低频与高频端过剩', '近期单簇主导'),
        ('软扫荡', '多个优势背景', C['teal'], -.29, .21,
         [41, 24, 19, 19, 19, 15, 12, 9, 8],
         (.65, True, (.20, True, pair, pair), None, (.21, True, None, pair)),
         '较浅的多样性谷', '中频背景得以保留', '近期多个簇共存'),
        ('平衡选择', '维持古老分歧', C['purple'], .68, .18,
         [24, 17, 21, 37, 54, 41, 25, 14, 8],
         (1, True, (.33, True, pair, pair), (.39, True, pair, pair)),
         '多样性局部升高', '中频衍生位点富集', '两个深分支长期共存'),
        ('背景选择', 'BGS / 低重组', C['gold'], -.65, .40,
         [47, 19, 11, 8, 6, 5, 4, 3, 3],
         (.30, False, (.19, False, shallow_pair, shallow_pair),
          (.20, False, shallow_pair, shallow_pair)),
         '宽谷，对应低重组区', '可略偏向低频端', '浅系谱，无优势大簇'),
    ]
    s.text(52, 357, '局部多样性', 20, weight=700)
    s.text(52, 388, 'π / 杂合率', 18, C['muted'])
    s.text(52, 596, '极化 SFS', 20, weight=700)
    s.text(52, 627, '相对位点数', 18, C['muted'])
    s.text(52, 813, '单倍型树', 20, weight=700)
    s.line(63, 931, 63, 853, C['muted'], 1.5, arrow=True)
    s.text(80, 875, '向过去', 16, C['muted'])
    s.text(80, 939, '现在', 16, C['muted'])

    for i, (name, sub, color, change, spread, counts, tree, diversity, spectrum, clades) in enumerate(cases):
        x = 188 + 274 * i
        s.panel(x, 158, 266, 872, 'ABCDE'[i], name, sub)
        left, width = x + 24, 218
        center = left + width / 2
        s.rect(center - 28, 282, 56, 138, '#EDF2F5', r=4)
        baseline = 367
        s.line(left, baseline, left + width, baseline, '#91A0AC', 1.4, '4 5')
        s.poly([(left + width * j / 100,
                 baseline - 78 * (change * gaussian(2 * j / 100 - 1, sigma=spread)
                                  + .022 * math.sin(j / 4)))
                for j in range(101)], color, 3)
        s.line(left, 458, left + width, 458, C['muted'], arrow=True)
        s.text(center, 486, '染色体坐标', 16, C['muted'], 'middle')
        s.text(center, 519, diversity, 17, color, 'middle', 600)
        s.line(left, 682, left + width, 682, C['muted'])
        s.line(left, 682, left, 553, C['muted'])
        p = [(left + width * (k + 1) / 10, 682 - 2.15 * count)
             for k, count in enumerate(counts)]
        s.poly(p, color, 2.8)
        for xx, yy in p:
            s.circle(xx, yy, 3.2, color)
        s.text(left, 709, '0', 15, C['muted'], 'middle')
        s.text(center, 709, '衍生频率', 16, C['muted'], 'middle')
        s.text(left + width, 709, '1', 15, C['muted'], 'middle')
        s.text(center, 750, spectrum, 17, color, 'middle', 600)
        genealogy(s, left + 10, 790, width - 20, 159, tree, color)
        s.text(center, 999, clades, 17, color, 'middle', 600)
    s.foot('所有形状均为机制示意。树枝粗细示意后代样本数；背景选择与扫荡信号可重叠，判读需结合重组与群体历史。')
    return save(s, dict(schematic=True, modes=[dict(mode=row[0], sfs=row[5], tree=row[6]) for row in cases]))


def tajima_clr():
    s = SVG('02-05-sfs-tajima-d-and-clr.svg', 'Tajima’s D 的手算与 CLR 的背景模型',
            '相同样本数与分离位点数下，频率构成决定 D；扩张也能使全基因组频谱偏向稀有变异', 1110)
    s.panel(48, 158, 740, 854, 'A', '相同 S，不同频谱', 'n = 8 条单倍型，S = 5 个分离位点；折叠 SFS')
    s.panel(812, 158, 740, 854, 'B', '从统一阈值到经验频谱', '群体扩张与局部扫荡的形状示意')

    n = 8
    spectra = [[5, 0, 0, 0], [0, 0, 3, 2]]
    stats = [tajima(counts, n) for counts in spectra]
    theta = stats[0]['theta_total']
    sd = (stats[0]['pi_total'] - theta) / stats[0]['D']
    s.text(86, 284, f'a₁ = 1 + … + 1/7 = {5/theta:.4f}；θW = 5 / a₁ = {theta:.4f}', 20)
    s.text(86, 323, f'D = (π − θW) / SD，两个窗口共用 SD = {sd:.4f}', 20)

    for i, (counts, result, color, title) in enumerate(zip(
            spectra, stats, (C['coral'], C['teal']), ('5 个单例位点', '5 个中频位点'))):
        x0 = 119 + i * 345
        s.text(x0 + 135, 384, title, 22, color, 'middle', 700)
        x, y = axes(s, x0, 444, 270, 226, [1, 2, 3, 4], [0, 1, 2, 3, 4, 5], 4.6, 5.7,
                    '次要等位计数 k', '位点数', xmin=.4)
        for k, count in enumerate(counts, 1):
            if count:
                s.rect(x(k) - 19, y(count), 38, y(0) - y(count), color, r=3)
        s.rect(x0 - 28, 773, 315, 185, (CORAL_WASH, TEAL_WASH)[i], r=11)
        pi = result['pi_total']
        pi_formula = '5 × 14 / 56' if i == 0 else '(3 × 30 + 2 × 32) / 56'
        s.text(x0 - 10, 816, f'π = {pi_formula}', 19)
        s.text(x0 - 10, 854, f'π = {pi:.2f}；π − θW = {(pi-theta):+.4f}', 18)
        s.text(x0 - 10, 920, f'D = {result["D"]:+.3f}', 34, color, weight=700)

    s.text(852, 286, '扩张使全基因组的 D 分布左移', 22, weight=700)
    swatch(s, 853, 333, '扩张背景', C['coral'])
    swatch(s, 1082, 333, '恒定大小参照', C['blue'], '7 5')
    x0, length, base = 876, 614, 504
    axis = lambda d: x0 + length * (d + 3.4) / 6
    for mean, color, dash in [(-1.2, C['coral'], None), (0, C['blue'], '7 5')]:
        s.poly([(x0 + length * i / 150, base - 123 * gaussian(-3.4 + 6 * i / 150, mean, .63))
                for i in range(151)], color, 3.2, stroke_dasharray=dash)
    s.line(x0, base, x0 + length, base, C['muted'], arrow=True)
    for value, caption, color in [(-2, '−2 阈值', C['muted']), (-1.2, '−1.2', C['coral']), (0, '0', C['blue'])]:
        s.line(axis(value), 375 if value == -2 else 391, axis(value), base + 4, color, 1.3, '4 6')
        s.text(axis(value), 537, caption, 18, color, 'middle')
    s.text(1514, 537, 'Tajima’s D', 18, C['muted'], 'end')
    s.text(852, 577, '同一固定阈值，在不同群体历史下对应不同尾部比例。', 18, C['muted'])
    s.line(852, 600, 1512, 600)
    s.text(852, 641, 'SweepFinder2 以全基因组经验 SFS 为零背景', 21, weight=700)
    s.text(852, 680, 'CLR 比较局部扫荡模型与经验频谱背景的似然。', 18)
    s.text(852, 722, 'CLR（示意）', 18, C['muted'])
    s.text(1287, 722, '局部候选峰', 18, C['coral'], weight=700)
    plot_left, plot_width, plot_base = 875, 618, 879
    s.rect(plot_left + .66 * plot_width, 741, .098 * plot_width, 138, CORAL_WASH, r=4)
    s.poly([(plot_left + plot_width * i / 180,
             plot_base - 12 - 10 * math.sin(i / 5)**2 - 103 * gaussian(i / 180, .71, .019))
            for i in range(181)], C['coral'], 3)
    s.line(plot_left, 749, plot_left, plot_base, C['muted'])
    s.line(plot_left, plot_base, plot_left + plot_width, plot_base, C['muted'], arrow=True)
    s.text(plot_left + plot_width / 2, 913, '染色体坐标', 18, C['muted'], 'middle')
    s.text(852, 969, '共享的频谱偏移纳入背景；局部偏离仍可能有混杂。', 18, C['muted'])
    s.foot('左图 π 和 θW 都按窗口合计。右图为概念示意，峰的显著性需结合匹配的零模型与基因组背景评估。')
    return save(s, dict(n=n, folded_sfs=spectra, results=stats, sd=sd, expansion_mean=-1.2))


def pbs_tree():
    s = SVG('02-05-pbs-three-pop-tree.svg', 'PBS 将成对分化分解到三条群体分支',
            '把 FST 变换到 T 尺度，再用三组成对距离求解目标群、近缘对照和外群', 1000)
    s.panel(48, 158, 558, 743, 'A', 'Cavalli–Sforza 变换', 'T = −ln(1 − FST)，随 FST 增加而变陡')
    s.panel(630, 158, 922, 743, 'B', '无根三叉的有符号分解', '在可加模型中，成对距离等于两支之和')

    fst = (.20, .30, .10)
    ab, ac, bc = t = tuple(-math.log1p(-f) for f in fst)
    branches = ((ab + ac - bc) / 2, (ab + bc - ac) / 2, (ac + bc - ab) / 2)
    x, y = axes(s, 125, 328, 416, 264, [0, .2, .4, .6, .8], [0, .5, 1, 1.5],
                .8, 1.75, '成对 FST', '变换后距离 T')
    s.poly([(x(i / 250), y(-math.log1p(-i / 250))) for i in range(201)], C['blue'], 3.5)
    for i, (pair, f, distance) in enumerate(zip(('AB', 'AC', 'BC'), fst, t)):
        col = (C['blue'], C['coral'], C['teal'])[i]
        s.circle(x(f), y(distance), 5.5, col, '#FFFFFF', 1.4)
        yy = 691 + 57 * i
        s.rect(84, yy, 487, 47, (BLUE_WASH, CORAL_WASH, TEAL_WASH)[i], r=8)
        s.text(105, yy + 31, f'{pair}     FST = {f:.2f}    →    T = {distance:.4f}', 20, col, weight=700)

    cx, cy, scale = 1007, 473, 1450
    angles = (-24, 208, 102)
    positive_colors = (C['coral'], C['muted'], C['teal'])
    for i, (value, angle, color) in enumerate(zip(branches, angles, positive_colors)):
        ux, uy = math.cos(math.radians(angle)), math.sin(math.radians(angle))
        ex, ey = cx + abs(value) * scale * ux, cy + abs(value) * scale * uy
        if value < 0:
            # Short dashed guide runs from the nominal B side back to the junction.
            s.path(f'M {ex:.3f},{ey:.3f} L {cx:.3f},{cy:.3f}', color, 2,
                   stroke_dasharray='3 2', marker_end='url(#arrow)')
            s.circle(ex, ey, 3.8, '#FAFCFC', color, 1.3)
            tx, ty = 931, 419
            s.text(tx, ty, 'B · 近缘对照群', 20, color, 'end', 700)
            s.text(tx, ty + 35, f'PBS = {value:.4f}（反向虚线）', 18, color, 'end')
        else:
            s.line(cx, cy, ex, ey, color, (8, 0, 4)[i])
            s.circle(ex, ey, 7, color)
            tx, ty = ((ex + 22, ey - 4) if i == 0 else (ex + 20, ey - 8))
            s.text(tx, ty, ('A · 目标适应群' if i == 0 else 'C · 远缘外群'), 21, color, weight=700)
            s.text(tx, ty + 36, f'PBS = {value:.4f}', 23, color, weight=700)
    s.circle(cx, cy, 5, C['ink'])
    s.text(657, 296, 'T_AB = L_A + L_B', 18, C['muted'])
    s.text(657, 331, 'T_AC = L_A + L_C', 18, C['muted'])
    s.text(657, 366, 'T_BC = L_B + L_C', 18, C['muted'])
    s.line(682, 573, 682 + .05 * scale, 573, C['muted'], 2)
    s.line(682, 567, 682, 579, C['muted'])
    s.line(682 + .05 * scale, 567, 682 + .05 * scale, 579, C['muted'])
    s.text(683, 607, '0.05 T 单位', 17, C['muted'])
    s.rect(655, 698, 871, 150, CORAL_WASH, r=12)
    s.text(677, 740, 'PBS_A = (T_AB + T_AC − T_BC) / 2', 22, C['coral'], weight=700)
    s.text(677, 784, f'({ab:.4f} + {ac:.4f} − {bc:.4f}) / 2 ≈ {branches[0]:.4f}',
           25, C['coral'], weight=700)
    s.text(677, 824, '本例 T_AC > T_AB + T_BC，因此 B 的解为负值。', 18)
    s.foot('正支长度与反向虚线的幅度使用同一比例尺。负解表明该组距离无法画成三支均为非负的可加树。')
    return save(s, dict(pairs=['AB', 'AC', 'BC'], fst=fst, transformed=t,
                 pbs=branches, branch_scale_px_per_t=scale))


def main():
    return [fst_estimators(), fst_scenarios(), ibd_roh(), sweep_signatures(), tajima_clr(), pbs_tree()]


if __name__ == '__main__':
    for entry in main():
        print(f'{entry["file"]}  {entry["width"]}×{entry["height"]}')
