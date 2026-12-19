#!/usr/bin/env python3
"""Generate the six chapter 02-02 and 02-03 teaching SVGs with the stdlib."""
import math
import random

from plot_popgen_figures import C, SVG, axes

TEAL, BLUE, CORAL, GOLD = (C[k] for k in ('teal', 'blue', 'coral', 'gold'))
INK, MUTED, GRID = (C[k] for k in ('ink', 'muted', 'grid'))
MINT, MIST, BLUSH, SAND = '#EAF3F1', '#EDF2F7', '#F7EDE9', '#F5F0E6'


def legend(s, x, y, label, color, dash=None):
    s.line(x, y-7, x+30, y-7, color, 4, dash)
    s.text(x+42, y, label, 18)


def note(s, x, y, w, lines, fill=MINT, color=TEAL):
    s.rect(x, y, w, 31+34*len(lines), fill, r=12)
    for i, label in enumerate(lines):
        s.text(x+20, y+35+34*i, label, 20 if i == 0 else 18,
               color if i == 0 else INK, weight=700 if i == 0 else 400)


def haplotype_stats(haplotypes):
    ab, a_only, b_only, _ = haplotypes
    p_a, p_b = ab+a_only, ab+b_only
    d = ab-p_a*p_b
    bound = (min(p_a*(1-p_b), (1-p_a)*p_b) if d >= 0
             else min(p_a*p_b, (1-p_a)*(1-p_b)))
    r = d/math.sqrt(p_a*(1-p_a)*p_b*(1-p_b))
    return dict(p_a=p_a, p_b=p_b, d=d, bound=bound, dprime=abs(d)/bound, r=r, r2=r*r)


def ld_metrics():
    s = SVG('02-02-ld-metrics-d-r2-dprime.svg', '同一个 LD，回答不同的问题',
            'D 衡量偏离独立的幅度，D′ 衡量逼近频率上限的程度，r² 衡量线性代理能力', 970)
    s.panel(48, 158, 740, 710, 'A', '相同的单倍型类别，两套边际频率',
            '两组均按 A/a 与 B/b 编码，所有柱共享同一频率轴')
    groups = [(0.40, 0.10, 0.10, 0.40), (0.10, 0.00, 0.40, 0.50)]
    stats = [haplotype_stats(group) for group in groups]
    for x, color, name in [(104, TEAL, '均衡频率'), (376, CORAL, '频率悬殊')]:
        legend(s, x, 287, name, color)
    X, Y = axes(s, 124, 350, 607, 218, [], [0, .1, .2, .3, .4, .5],
                4.5, .55, '单倍型', '频率', xmin=.5)
    # Keep tick labels and bar annotations clear of full-width gridlines.
    for line in s.root.findall('line'):
        if line.get('x1') == '124' and line.get('x2') == '731' and line.get('y1') != '568.0':
            line.set('x1', '117')
            line.set('x2', '124')
    for i, label in enumerate(('AB', 'Ab', 'aB', 'ab'), 1):
        s.text(X(i), 597, label, 18, anchor='middle', weight=700)
        for group, color, offset in zip(groups, (TEAL, CORAL), (-31, 31)):
            v = group[i-1]
            xx = X(i)+offset
            if v:
                s.rect(xx-22, Y(v), 44, Y(0)-Y(v), color, r=4)
            else:
                s.line(xx-16, Y(0)-2, xx+16, Y(0)-2, color, 3)
            s.text(xx, Y(v)-12, f'{v:.2f}', 16, INK, 'middle', 600)
    for i, (m, color) in enumerate(zip(stats, (TEAL, CORAL))):
        y = 679+50*i
        s.text(87, y, f'p(A) = {m["p_a"]:.2f}    p(B) = {m["p_b"]:.2f}', 19, color, weight=700)
        s.text(362, y, f'D = {m["d"]:.2f}    D′ = {m["dprime"]:.2f}    r = {m["r"]:+.3f}    r² = {m["r2"]:.3f}',
               19, color, weight=700)
    note(s, 86, 761, 664, ['Ab = 0，使 D 达到上限 0.05',
                          'A 总伴随 B，但 P(A | B) = 0.10 / 0.50 = 20%'], BLUSH, CORAL)

    s.panel(812, 158, 740, 710, 'B', '同一个双杂合，两种可能相位',
            '未分相二倍体基因型只记录各位点的剂量')
    s.rect(1030, 274, 304, 72, MIST, r=12)
    s.text(1182, 319, 'AaBb    0/1 + 0/1', 25, INK, 'middle', 700)
    for x, title, haplotypes, fill, color in [
        (850, '顺式相合', ('AB', 'ab'), MINT, TEAL),
        (1196, '反式排斥', ('Ab', 'aB'), BLUSH, CORAL),
    ]:
        cx = x+154
        s.path(f'M 1182 347 V 374 H {cx} V 402', MUTED, 2, marker_end='url(#arrow)')
        s.rect(x, 415, 308, 224, fill, r=14)
        s.text(cx, 455, title+'  '+ '/'.join(haplotypes), 22, color, 'middle', 700)
        for j, pair in enumerate(haplotypes):
            y = 516+76*j
            for start, end in ((60, 64), (118, 190), (244, 248)):
                s.line(x+start, y, x+end, y, MUTED, 6)
            for k, allele in enumerate(pair):
                px = x+91+126*k
                s.rect(px-25, y-24, 50, 48, INK if allele.isupper() else '#DCE5EB', r=9)
                s.text(px, y+8, allele, 24, 'white' if allele.isupper() else INK, 'middle', 700)
    note(s, 850, 689, 664, ['精细定位要核对带符号的 r',
                           '翻转 B → b 会翻转 D 和 r；r² 保持不变。',
                           '让 LD 矩阵与 GWAS 效应等位编码对齐。'])
    s.foot('左图为单倍型频率算例；右图为单个个体的相位。D′ 取绝对值，剂量相关与单倍型相关的计算口径见正文。')
    s.model(dict(haplotypes=groups, metrics=stats, p_a_given_b=groups[1][0]/stats[1]['p_b'],
                 phases=[['AB', 'ab'], ['Ab', 'aB']]))
    return s.save()


def recombination():
    s = SVG('02-02-recombination-and-admixture-ld.svg', '重组拆散 LD，群体混合产生 LD',
            '两种机制分别改变同一群体内的关联与合并样本中的祖源共变', 1070)
    s.panel(48, 158, 740, 806, 'A', '重组衰减｜相同世代，不同重组率',
            '边际频率固定；实线为 Dₜ/D₀，虚线为 r²ₜ/r²₀')
    rates = (.005, .01, .05)
    for x, c, color in zip((102, 328, 543), rates, (TEAL, BLUE, CORAL)):
        legend(s, x, 285, f'c = {c:g}', color)
    X, Y = axes(s, 127, 349, 586, 295, [0, 25, 50, 75, 100], [0, .25, .5, .75, 1],
                100, 1, '时间 t（代）', '初始 LD 的保留比例')
    series = []
    for c, color in zip(rates, (TEAL, BLUE, CORAL)):
        d = [(1-c)**t for t in range(101)]
        r2 = [(1-c)**(2*t) for t in range(101)]
        for values, dash in ((d, None), (r2, '8 7')):
            s.poly([(X(t), Y(v)) for t, v in enumerate(values)], color, 3, stroke_dasharray=dash)
        series.append(dict(c=c, d=d, r2=r2))
    for key in ('d', 'r2'):
        s.circle(X(100), Y(series[1][key][-1]), 5, BLUE, 'white', 1.5)
    s.text(86, 754, f'c = 0.01，100 代后保留  D：{series[1]["d"][-1]:.3f}    r²：{series[1]["r2"][-1]:.1%}',
           21, BLUE, weight=700)
    s.text(86, 794, '同一遗传图距 ΔcM，在物理染色体上的跨度（示意）', 18, weight=600)
    for x, label, span, color in [(93, '热点｜短物理跨度', 67, CORAL),
                                  (432, '倒位冷点｜长物理跨度', 232, TEAL)]:
        s.line(x, 855, x+270, 855, '#A7B7C1', 7)
        center = x+135
        s.line(center-span/2, 855, center+span/2, 855, color, 9)
        for end in (center-span/2, center+span/2):
            s.line(end, 841, end, 870, color, 2)
        s.text(center, 919, label, 19, anchor='middle')

    s.panel(812, 158, 740, 806, 'B', '等权合并｜独立位点也能共变',
            '每个来源内部 A 与 B 独立；合并时保留来源身份的配子频率')
    p = (.9, .1)
    for i, (source, x, fill, color) in enumerate(zip(p, (850, 1196), (MINT, MIST), (TEAL, BLUE)), 1):
        s.rect(x, 284, 309, 156, fill, r=12)
        s.text(x+154, 321, f'来源 {i}（50%）', 22, color, 'middle', 700)
        s.text(x+154, 370, f'p(A) = p(B) = {source:.1f}', 22, anchor='middle')
        s.text(x+154, 412, f'p(AB) = {source**2:.2f}    D = 0', 20, anchor='middle')
        s.path(f'M {x+154} 452 V 478 H 1182', MUTED, 2)
    s.line(1182, 478, 1182, 514, MUTED, 2, arrow=True)
    mixed_ab = sum(v*v/2 for v in p)
    mixed_a = sum(p)/2
    d = mixed_ab-mixed_a*mixed_a
    r2 = (d/(mixed_a*(1-mixed_a)))**2
    s.rect(850, 530, 664, 240, MIST, r=14)
    s.text(877, 579, '混合配子库（t = 0）', 23, BLUE, weight=700)
    s.text(877, 632, f'p(AB) = ½ × 0.81 + ½ × 0.01 = {mixed_ab:.2f}', 23)
    s.text(877, 681, f'p(A) = p(B) = {mixed_a:.2f}     D = {mixed_ab:.2f} − 0.25 = {d:.2f}', 22)
    s.text(877, 735, f'r² = {d:.2f}² / 0.5⁴ = {r2:.4f}', 27, TEAL, weight=700)
    note(s, 850, 805, 664, ['跨染色体也可出现高 LD',
                           '两个等位的频率随来源共同变化，合并后出现祖源共变。'], SAND, GOLD)
    s.foot('Dₜ/D₀ = (1−c)ᵗ；r²ₜ/r²₀ = [(1−c)ᵗ]²。右图为来源配子库加权合并；染色体标尺为示意。')
    s.model(dict(curves=series, source_frequencies=p, weights=[.5,.5], mixed_ab=mixed_ab,
                 mixed_marginal=mixed_a, d=d, r2=r2))
    return s.save()


def decay_and_selection():
    s = SVG('02-02-ld-decay-pruning-vs-clumping.svg', '比较 LD 衰减，再按分析目标去冗余',
            '抽样会抬高远距离背景；剪枝与聚类在同一张 LD 网络上使用不同的保留规则', 1230)
    s.panel(48, 158, 1504, 485, 'A', '同一条生物衰减曲线，不同的抽样底线',
            'N 为二倍体个体数；虚线为示意中的近似抽样底线 1/(2N)')
    specs = [(100, 49, TEAL, None, '野生 / 大有效群'),
             (100, 157, BLUE, '13 6', '近交 / 瓶颈群'),
             (10, 49, CORAL, '5 6', '同一野生群（减样）')]
    X, Y = axes(s, 120, 303, 995, 242, [0, 100, 200, 300, 400, 500], [0, .1, .2, .3, .4],
                500, .4, '位点间物理距离（kb）', '平均 r²')
    curves = []
    for n, scale, color, dash, label in specs:
        floor = 1/(2*n)
        values = [floor+(1-floor)*.34*math.exp(-x/scale) for x in range(501)]
        s.poly([(X(x), Y(v)) for x, v in enumerate(values)], color, 3, stroke_dasharray=dash)
        curves.append(dict(n=n, scale_kb=scale, floor=floor, r2=values))
    for floor, color in ((.005, TEAL), (.05, CORAL)):
        s.line(X(230), Y(floor), X(500), Y(floor), color, 1.4, '3 5')
    for i, (n, _, color, dash, label) in enumerate(specs):
        legend(s, 1160, 324+54*i, f'{label}  N = {n}', color, dash)
    note(s, 1157, 472, 355, ['N = 100：底线 ≈ 0.005',
                            'N = 10：底线 ≈ 0.05'], BLUSH, CORAL)

    s.panel(48, 670, 1504, 465, 'B', '同一窗口三个位点，阈值 r² > 0.5',
            '两条实边超阈值；虚边低于阈值。右侧 P 值为关联算例。')
    nodes = {'A':(133, 933), 'B':(301, 801), 'C':(469, 933)}
    edges = [('A','B',.64), ('B','C',.64), ('A','C',.36)]
    for a, b, value in edges:
        x, y = nodes[a]
        u, v = nodes[b]
        length = math.hypot(u-x, v-y)
        dx, dy = 30*(u-x)/length, 30*(v-y)/length
        s.line(x+dx, y+dy, u-dx, v-dy, TEAL if value>.5 else MUTED, 3,
               None if value>.5 else '8 6')
    for x, y, value in [(183, 855, edges[0][2]), (419, 855, edges[1][2]), (301, 974, edges[2][2])]:
        s.text(x, y, f'{value:.2f}', 20, anchor='middle', weight=600)
    for label, (x, y) in nodes.items():
        s.rect(x-24, y-23, 48, 46, INK, r=9)
        s.text(x, y+8, label, 22, 'white', 'middle', 700)

    s.line(520, 786, 520, 1090, GRID)
    s.line(1003, 786, 1003, 1090, GRID)
    s.text(558, 818, 'Pruning｜无表型剪枝', 24, TEAL, weight=700)
    s.text(558, 870, '先保留 B → 删除 A 和 C', 21)
    s.text(558, 920, '先保留 A → 删除 B，C 可保留', 21)
    note(s, 557, 967, 413, ['保留 B：1 个  /  保留 A、C：2 个',
                            '选择顺序影响最终保留集合。'])
    s.text(1040, 818, 'Clumping｜按 GWAS P 值聚类', 24, BLUE, weight=700)
    pvalues = {'A': 1e-5, 'B': 1e-9, 'C': 1e-4}
    s.text(1040, 870, 'P(A) = 10⁻⁵    P(B) = 10⁻⁹    P(C) = 10⁻⁴', 19)
    s.text(1040, 920, '按 P 值先取 B 为 Lead SNP', 21)
    note(s, 1039, 967, 474, ['B 领衔，A 和 C 归入 B 的信号簇',
                             '两者与 B 均满足距离和 r² 门槛。'], MIST, BLUE)
    s.foot('衰减为指数教学曲线，野生群两条曲线共用生物衰减尺度。跨群比较应尽量匹配样本量与 MAF 分布。')
    s.model(dict(curves=curves, biological_amplitude=.34, threshold=.5, edges=edges,
                 pvalues=pvalues, prune=[['B'],['A','C']], lead=min(pvalues,key=pvalues.get),
                 clump=['A','B','C']))
    return s.save()


def balanced_offsets(n, seed, elongation):
    """Point cloud with exactly zero offset mean, even for uneven sample sizes."""
    rng = random.Random(seed)
    points = []
    for _ in range(n//2):
        u = rng.uniform(-1, 1)
        v = rng.uniform(-1, 1)
        x, y = .38*u+.20*v, elongation*u+.13*v
        points.extend(((x, y), (-x, -y)))
    return points


def pca_cloud(n, center, seed, elongation):
    return [(center+x, y) for x, y in balanced_offsets(n, seed, elongation)]


def fit_plane(points):
    mx, my = [sum(coords)/len(points) for coords in zip(*points)]
    centered = [(x-mx, y-my) for x, y in points]
    xx = sum(x*x for x, _ in centered)
    yy = sum(y*y for _, y in centered)
    xy = sum(x*y for x, y in centered)
    angle = math.atan2(2*xy, xx-yy)/2
    return (mx, my), angle


def coordinates(point, mean, angle):
    x, y = point[0]-mean[0], point[1]-mean[1]
    return x*math.cos(angle)+y*math.sin(angle), -x*math.sin(angle)+y*math.cos(angle)


def diamond(s, x, y, r, color):
    s.path(f'M {x} {y-r} L {x+r} {y} L {x} {y+r} L {x-r} {y} Z',
           color, 2.4, 'white')


def pca():
    s = SVG('02-03-pca-svd-and-distortion-traps.svg', 'PCA 的主轴来自数据，也会被数据拉偏',
            '区分标准化期望与主成分得分，用载荷定位异常，并用固定参考基底比较新样本', 1260)
    s.panel(48, 158, 740, 458, 'A', '标准化与 SVD｜从剂量到坐标',
            '两群等量，合并位点频率 p = 0.50，二项标准差 √0.5')
    s.text(85, 297, 'Z = U Σ Vᵀ', 33, INK, weight=700)
    s.text(85, 344, 'UΣ 给出样本得分；V 给出 SNP 载荷。', 22)
    standard = [(2*p-1)/math.sqrt(.5) for p in (.8, .2)]
    s.text(419, 386, '单个位点上的标准化期望 E[Z]', 19, MUTED, 'middle')
    s.line(118, 468, 715, 468, MUTED, 2, arrow=True)
    s.line(419, 454, 419, 481, MUTED, 1.5)
    s.text(419, 513, '0', 17, MUTED, 'middle')
    for name, p, value, color in zip(('PopA', 'PopB'), (.8, .2), standard, (TEAL, BLUE)):
        x = 419+243*value
        s.text(x, 434, f'{name}   p = {p:.1f}', 19, color, 'middle', 700)
        s.circle(x, 468, 8, color, 'white', 2)
        s.text(x, 516, f'{value:+.4f}', 23, color, 'middle', 700)
    s.text(85, 573, '整条 PC 轴可翻转；对应的得分与载荷同时改变符号。', 19)

    s.panel(812, 158, 740, 458, 'B', '局部倒位｜高 LD 可主导 PC1',
            '未剪枝示意：倒位核型分成三带，同时在 SNP 载荷上形成局部峰')
    rng = random.Random(72)
    s.line(865, 480, 1130, 480, MUTED, arrow=True)
    s.line(865, 480, 865, 324, MUTED, arrow=True)
    s.text(862, 302, 'PC2', 17, MUTED)
    s.text(1138, 487, 'PC1', 17, MUTED)
    for i, (genotype, color) in enumerate(zip(('AA', 'AB', 'BB'), (TEAL, GOLD, CORAL))):
        x = 915+77*i
        for _ in range(20):
            s.circle(x+rng.uniform(-12, 12), rng.uniform(334, 455), 3.4, color)
        s.text(x, 522, genotype, 19, anchor='middle', weight=700)
    left, right, top, bottom = 1200, 1501, 334, 480
    interval = (42, 57)
    xp = lambda mb: left+(right-left)*mb/100
    s.rect(xp(interval[0]), top, xp(interval[1])-xp(interval[0]), bottom-top, BLUSH, r=0)
    s.text((xp(42)+xp(57))/2, 319, '15 Mb', 18, INK, 'middle', 700)
    s.line(left, bottom, right, bottom, MUTED)
    s.line(left, top, left, bottom, MUTED)
    s.text(left, 302, '|V|', 17, MUTED)
    s.text(left, 508, '0', 16, MUTED, 'middle')
    s.text(right, 508, '100', 16, MUTED, 'middle')
    s.text((left+right)/2, 529, '染色体位置（Mb）', 17, MUTED, 'middle')
    raw = [.03+.16*rng.random() + (.74*rng.random()+.30 if 42 <= k <= 57 else 0) for k in range(101)]
    norm = math.sqrt(sum(a*a for a in raw))
    loadings = [a/norm for a in raw]
    for mb, loading in enumerate(loadings):
        s.circle(xp(mb), bottom-7-128*loading/max(loadings), 2.7,
                 CORAL if interval[0] <= mb <= interval[1] else BLUE)
    s.text(850, 573, '检查局部载荷峰，排除高 LD 区间后重算。', 19)

    s.panel(48, 642, 740, 514, 'C', '失衡采样｜90 个 PopA + 10 个 PopB',
            '在同一个二维特征空间中比较中心与 PC1 方向')
    test_a = pca_cloud(90, 1, 830, 1.53)
    test_b = pca_cloud(10, -1, 43, .25)
    ref_a = pca_cloud(10, 1, 27, 1.53)
    ref_b = pca_cloud(10, -1, 43, .25)
    ref_mean, ref_angle = fit_plane(ref_a+ref_b)
    mean, angle = fit_plane(test_a+test_b)
    cx, cy, scale = 387, 919, 108
    px = lambda x: cx+scale*x
    py = lambda y: cy-scale*y
    for origin, direction, color, dash in [(ref_mean, ref_angle, MUTED, '7 7'), (mean, angle, CORAL, None)]:
        endpoints = [(px(origin[0]+u*math.cos(direction)), py(origin[1]+u*math.sin(direction)))
                     for u in (-1.9, 1.9)]
        s.line(*endpoints[0], *endpoints[1], color, 2.4, dash, arrow=True)
    s.line(px(0), 1068, px(.8), 1068, MUTED, 1.8, arrow=True)
    for points, color in [(test_a, TEAL), (test_b, BLUE)]:
        for x, y in points:
            s.circle(px(x), py(y), 3.5, color)
    for origin, color in [(ref_mean, MUTED), (mean, CORAL)]:
        diamond(s, px(origin[0]), py(origin[1]), 8, color)
    legend(s, 86, 774, '均衡参考 PC1', MUTED, '7 7')
    legend(s, 309, 774, '失衡重算 PC1', CORAL)
    s.text(85, 1121, f'重心 x：{round(ref_mean[0], 1)+0.0:.1f} → {mean[0]:.1f}；例中 PC1 转动 {math.degrees(angle-ref_angle):.1f}°', 21,
           CORAL, weight=700)

    s.panel(812, 642, 740, 514, 'D', '参考投影｜新样本沿固定基底落点',
            '均衡参考样本拟合中心和载荷；新样本复用同一标准化与轴')
    cx, cy = 1174, 917
    s.line(px(-2.38), py(0), px(2.62), py(0), MUTED, arrow=True)
    s.line(px(0), py(-1.52), px(0), py(1.34), MUTED, arrow=True)
    s.text(px(2.48), py(-.34), 'PC1', 17, MUTED)
    s.text(px(.16), py(.97), 'PC2', 17, MUTED)
    for points, color in ((ref_a, TEAL), (ref_b, BLUE)):
        for point in points:
            u, v = coordinates(point, ref_mean, ref_angle)
            s.circle(px(u), py(v), 4.4, color, 'white', 1.2)
    new = [(1.19, .69), (.86, -.83), (-.93, .28), (-1.32, -.31)]
    projected = [coordinates(point, ref_mean, ref_angle) for point in new]
    for u, v in projected:
        diamond(s, px(u), py(v), 7, CORAL)
    s.circle(855, 767, 5, TEAL)
    s.text(873, 774, '参考 PopA', 18)
    s.circle(1009, 767, 5, BLUE)
    s.text(1027, 774, '参考 PopB', 18)
    diamond(s, 1163, 767, 6, CORAL)
    s.text(1180, 774, '新样本 / 古样本的投影示意', 18)
    s.text(850, 1121, '新增样本只计算得分，不改变参考轴。', 21, TEAL, weight=700)
    s.foot('A 为单个位点算例；B 为合成诊断图；C、D 的主轴与投影由图中合成点计算。古 DNA 投影还需检查缺失及收缩偏差。')
    s.model(dict(standardized_expectations=standard, inversion_mb=interval, loadings=loadings,
                 unbalanced=[test_a,test_b], reference=[ref_a,ref_b], means=[mean,ref_mean],
                 angles=[angle,ref_angle], new_points=new, projected=projected))
    return s.save()


def segments(s, x, y, w, h, fractions, colors, vertical=False):
    """Stack unit fractions along x, or bottom-to-top along y for ancestry bars."""
    offset = 0
    for fraction, color in zip(fractions, colors):
        if fraction > 0:
            if vertical:
                s.rect(x, y+h*(1-offset-fraction), w, fraction*h, color, r=0)
            else:
                s.rect(x+w*offset, y, fraction*w, h, color, r=0)
        offset += fraction


def admixture():
    s = SVG('02-03-admixture-q-f-and-k-pitfalls.svg', '祖源条形图画的是模型成分',
            '区分全基因组祖源权重 q、各成分的位点频率 f，以及同一 Q 背后的染色体片段', 1210)
    s.panel(48, 158, 1504, 369, 'A', '用 q 加权 f，得到个体在该位点的期望频率',
            '两成分算例；每个个体的 q 之和为 1')
    q, f = (.25, .75), (.80, .20)
    p = sum(a*b for a, b in zip(q, f))
    s.text(95, 306, '个体 i 的祖源权重 q', 22, weight=700)
    segments(s, 95, 347, 336, 35, q, (TEAL, BLUE))
    for x, t in [(137, f'{q[0]:.2f}'), (305, f'{q[1]:.2f}')]:
        s.text(x, 419, t, 21, anchor='middle', weight=700)
    s.line(457, 365, 499, 365, MUTED, 2, arrow=True)
    s.text(530, 306, '位点 j 的成分频率 f', 22, weight=700)
    for i, (val, color) in enumerate(zip(f, (TEAL, BLUE)), 1):
        y = 330+60*(i-1)
        s.text(532, y+22, f'成分 {i}', 18)
        s.rect(602, y, 176, 29, MIST, r=4)
        s.rect(602, y, 176*val, 29, color, r=4)
        s.text(798, y+22, f'{val:.2f}', 18, weight=700)
    s.line(871, 365, 914, 365, MUTED, 2, arrow=True)
    s.rect(947, 279, 556, 209, MINT, r=13)
    s.text(974, 322, 'pᵢⱼ = Σₖ qᵢₖ fₖⱼ', 24, TEAL, weight=700)
    s.text(974, 369, f'{q[0]:.2f} × {f[0]:.2f} + {q[1]:.2f} × {f[1]:.2f} = {p:.2f}', 24, weight=700)
    s.text(974, 414, f'E[G] = 2p = {2*p:.2f}     H = 2p(1−p) = {2*p*(1-p):.3f}', 21)
    s.text(974, 454, 'H 按两份配子独立抽取计算。', 18, MUTED)

    s.panel(48, 552, 1504, 550, 'B', '解读条形图｜三个常见误区',
            '每根细柱表示一个个体；相同颜色的比较需先对齐成分标签')
    s.line(556, 663, 556, 1064, GRID)
    s.line(1039, 663, 1039, 1064, GRID)
    s.text(86, 690, '标签置换｜同一个 K = 3', 23, weight=700)
    s.text(580, 690, '连续地理梯度｜K = 2 示意', 23, weight=700)
    s.text(1063, 690, '瓶颈漂变与局部祖源', 23, weight=700)
    run = [(1,0,0), (.8,.2,0), (.7,.1,.2), (.2,.8,0), (.05,.9,.05), (.1,.75,.15),
           (.05,.25,.70), (0,.05,.95), (.05,.15,.8)]
    permutation = (2, 0, 1)
    for y, label, order in [(735, '运行 1', (0,1,2)), (858, '运行 2', permutation)]:
        s.text(87, y+39, label, 18)
        for i, values in enumerate(run):
            segments(s, 167+i*39, y, 36, 73, [values[k] for k in order], (TEAL, BLUE, GOLD), True)
    s.text(86, 983, '同一批个体，颜色随标签置换。', 19)
    s.text(86, 1027, '比较独立运行前先统一标签。', 19, TEAL, weight=700)

    q_gradient = [i/16 for i in range(17)]
    for i, v in enumerate(q_gradient):
        segments(s, 597+i*23, 741, 21, 190, (1-v,v), (TEAL, BLUE), True)
    s.line(601, 947, 980, 947, MUTED, 1.8, arrow=True)
    s.text(789, 982, '地理位置（按顺序排列）', 18, MUTED, 'middle')
    s.text(580, 1027, '渐变可由距离隔离（IBD）形成。', 19, TEAL, weight=700)
    s.text(580, 1062, 'CV 误差衡量预测表现；K 受模型与采样影响。', 17)

    for i, v in enumerate([.2, .32, .45, .32, .57, .7, .69, .53]):
        segments(s, 1064+i*21, 732, 19, 47, (v,1-v), (TEAL, BLUE), True)
    for i in range(4):
        segments(s, 1255+i*20, 732, 18, 47, (1,), (GOLD,), True)
    s.text(1352, 763, 'q = 100%', 19, weight=700)
    s.text(1063, 818, '强漂变的小群可单独占一个成分。', 18)
    s.line(1063, 839, 1507, 839, GRID)
    s.text(1063, 873, '同为 Q = 50/50，两条同源染色体', 19, weight=700)
    mosaic = ((.12,.22,.14,.16,.24,.12), (.18,.12,.20,.19,.12,.19))
    for y, label, tracts, colors in [
        (900, '刚杂交 F1', ((1,), (1,)), ((TEAL,), (BLUE,))),
        (983, '10 代后示意', mosaic, ((TEAL,BLUE)*3, (BLUE,TEAL)*3)),
    ]:
        s.text(1063, y+29, label, 18)
        for i, (row, palette) in enumerate(zip(tracts, colors)):
            segments(s, 1199, y+22*i, 304, 15, row, palette)
    s.foot('条形图和染色体片段均为教学示意。按个体读 q，按染色体片段读局部祖源；相同的全局 Q 可以来自不同的重组历史。')
    s.model(dict(q=q, f=f, p=p, expected_dose=2*p, heterozygosity=2*p*(1-p),
                 run=run, permutation=permutation, gradient=q_gradient, mosaic=mosaic))
    return s.save()


def low_depth():
    s = SVG('02-03-low-depth-gl-vs-hardcall.svg', '低深度先保留似然，再选择分析路线',
            '真实杂合位点只读到单侧等位的概率，取决于该位点实际覆盖的读段数', 979)
    s.panel(48, 158, 740, 717, 'A', '杂合抽样漏检｜读段深度的二项模型',
            '无偏、独立的 A/G 抽样；d ≥ 1，纵轴用对数刻度')
    probabilities = [2.0**(1-d) for d in range(1,31)]
    X, Y = axes(s, 153, 344, 560, 307, [2, 4, 10, 20, 30],
                [-9, -6, -3, 0], 30, 0, '位点实际深度 d（读段数）',
                '只读到一种等位的概率', xmin=1, ymin=-9)
    tick_labels = {'-9':'10⁻⁹', '-6':'10⁻⁶', '-3':'10⁻³', '0':'1'}
    for t in s.root.findall('text'):
        if t.get('x') == '138' and t.text in tick_labels:
            t.text = tick_labels[t.text]
    s.poly([(X(d), Y(math.log10(v))) for d, v in enumerate(probabilities, 1)], TEAL, 3.7)
    for d in (2, 4, 10, 30):
        yy = Y(math.log10(probabilities[d-1]))
        s.circle(X(d), yy, 6, TEAL, 'white', 1.8)
    s.text(490, 316, 'P = 2 × 0.5ᵈ', 23, TEAL, weight=700)
    for x, d, value in [(88,2,f'{probabilities[1]:.1%}'), (252,4,f'{probabilities[3]:.1%}'),
                        (416,10,f'{probabilities[9]:.2%}'), (580,30,'≈ 0%')]:
        s.rect(x, 755, 147, 85, MINT, r=11)
        s.text(x+73, 784, f'{d}×', 19, TEAL, 'middle', 700)
        s.text(x+73, 818, value, 25, INK, 'middle', 700)

    s.panel(812, 158, 740, 717, 'B', '2×–5× 数据｜按任务分流',
            '以比对文件为共同输入；基因型似然保留读段对各基因型的支持')
    s.rect(848, 277, 665, 53, MIST, r=11)
    s.text(1180, 312, 'BAM 比对与质量控制', 23, INK, 'middle', 700)
    s.line(1180, 337, 1180, 364, MUTED, 2, arrow=True)
    note(s, 848, 376, 665, ['先硬分型 → 低深度 VCF',
                           '单侧读段容易产生假纯合，PCA 可能按深度分层。'], BLUSH, CORAL)
    s.line(849, 489, 1513, 489, GRID)
    s.text(848, 528, '从 BAM 运行 ANGSD，按任务选择输出', 22, TEAL, weight=700)
    s.path('M 1180 543 V 563 H 1005 V 586', TEAL, 2, marker_end='url(#arrTeal)')
    s.path('M 1180 563 H 1354 V 586', TEAL, 2, marker_end='url(#arrTeal)')
    note(s, 848, 597, 317, ['结构与祖源', '多态位点：-doGlf 2',
                           'Beagle 格式的基因型似然', 'PCAngsd / NGSadmix'], MINT, TEAL)
    note(s, 1182, 597, 331, ['全位点多样性', '独立全位点运行：-doSaf 1',
                            'realSFS → SFS / π'], MIST, BLUE)
    s.text(1183, 791, '全位点路线不设以下筛选', 18, CORAL, weight=700)
    s.text(1183, 826, '-SNP_pval    -minMaf', 19, CORAL, weight=700)
    s.foot('30× 的概率约为 1.86 × 10⁻⁹。曲线给出单侧抽样概率；实际硬分型错误率还取决于质量、过滤与调用规则。')
    s.model(dict(depth=list(range(1,31)), single_allele_probability=probabilities))
    return s.save()


FIGURES = (ld_metrics, recombination, decay_and_selection, pca, admixture, low_depth)

def main():
    return [plot() for plot in FIGURES]


if __name__ == '__main__':
    main()
