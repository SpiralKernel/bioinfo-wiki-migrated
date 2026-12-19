#!/usr/bin/env python3
"""Build the six Wiki teaching SVGs for GWAS chapters 05 and 06.

Generate with any Python 3.10+. For the optional rendered audit use system Python
with PyGObject, librsvg and cairo:
    /usr/bin/python3 scripts/plot_gwas_g56.py --audit /tmp/audit_gwas56.json
"""
from argparse import ArgumentParser
import json
import math
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

from plot_popgen_figures import C, ROOT, SVG as PopgenSVG, axes

OUT = ROOT / '03-GWAS与Post-GWAS/assets'
TEAL, BLUE, CORAL, GOLD = (C[key] for key in ('teal', 'blue', 'coral', 'gold'))
INK, MUTED, GRID = (C[key] for key in ('ink', 'muted', 'grid'))
MINT, SKY, ROSE, SAND = '#E8F3F0', '#EBF1F7', '#F7ECE8', '#F6F0E3'


class SVG(PopgenSVG):
    def save(self):
        # PopgenSVG.save targets the population-genetics asset directory.
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def heading(s, x, y, label, color=INK):
    s.text(x, y, label, 23, color, weight=700)


def center(s, x, y, label, size=20, color=INK, weight=400):
    return s.text(x, y, label, size, color, 'middle', weight)


def subscript(text, label, tail):
    span = ET.SubElement(text, 'tspan', {'baseline-shift': 'sub', 'font-size': '72%'})
    span.text, span.tail = label, tail


def card(s, x, y, w, h, fill, lines):
    s.rect(x, y, w, h, fill, r=12)
    for offset, label, size, color, weight in lines:
        s.text(x+22, y+offset, label, size, color, weight=weight)


def node(s, x, y, label, color, fill, w=90):
    s.rect(x-w/2, y-25, w, 50, fill, r=10)
    center(s, x, y+7, label, 22, color, 700)


def eqtl_sqtl():
    s = SVG('03-05-eqtl-sqtl-and-cell-composition.svg',
            '分子 QTL｜表达量、剪接比例与细胞组成',
            '基因型关联的读法取决于分子表型的尺度，也取决于组织样本测到了什么', 1170)
    s.panel(48, 158, 1504, 510, 'A', '同一基因型剂量，两类分子表型')
    s.line(800, 231, 800, 637)
    heading(s, 86, 259, 'eQTL｜每份效应等位基因的斜率', BLUE)
    heading(s, 839, 259, 'sQTL｜接缝比例改变，总读数恒定', TEAL)
    beta, mean0 = 0.4, 2.0
    genotypes = (0, 1, 2)
    expression = [mean0 + beta*g for g in genotypes]
    x, y = axes(s, 150, 328, 560, 172, genotypes, (2.0, 2.4, 2.8), 2.2, 2.95,
                '效应等位基因剂量', 'log₂ 表达量', xmin=-.2, ymin=1.85)
    s.poly([(x(g), y(e)) for g, e in zip(genotypes, expression)], BLUE, 4)
    for g, e in zip(genotypes, expression):
        s.circle(x(g), y(e), 8, BLUE, 'white', 2)
    card(s, 86, 583, 660, 65, SKY, [
        (26, f'log₂ 表达量：β = {beta:.1f}，每份等位基因对应 {2**beta:.2f}×', 19, BLUE, 700),
        (51, 'RINT 表达量：β 表示秩逆正态分数差', 18, MUTED, 400),
    ])

    counts = [(20, 80), (50, 50), (80, 20)]
    x, y = axes(s, 909, 328, 560, 172, genotypes, (0, 50, 100), 2.6, 106,
                '效应等位基因剂量', '接缝读数（reads）', xmin=-.6)
    for g, (j1, j2) in zip(genotypes, counts):
        s.rect(x(g)-47, y(j1), 94, y(0)-y(j1), TEAL, r=0)
        s.rect(x(g)-47, y(j1+j2), 94, y(j1)-y(j1+j2), BLUE, r=0)
        for count, level in [(j1, j1/2), (j2, j1+j2/2)]:
            center(s, x(g), y(level)+6, count, 17, 'white', 700)
    s.rect(1242, 288, 16, 16, TEAL, r=3)
    s.text(1267, 302, 'J1', 17, TEAL, weight=700)
    s.rect(1320, 288, 16, 16, BLUE, r=3)
    s.text(1345, 302, 'J2', 17, BLUE, weight=700)
    card(s, 839, 583, 660, 65, MINT, [
        (26, 'J1 / (J1 + J2)     0.20  →  0.50  →  0.80', 19, TEAL, 700),
        (51, '每个基因型的接缝总读数均为 100', 18, MUTED, 400),
    ])

    s.panel(48, 694, 1504, 369, 'B', 'Bulk eQTL｜两条路径都可改变组织均值')
    s.line(800, 773, 800, 941)
    for x0, label, col, fill, variable, fixed in [
        (86, '路径 A｜细胞内表达调控', TEAL, MINT, 'A 型细胞表达改变', '细胞比例 c 固定'),
        (839, '路径 B｜细胞组成效应', CORAL, ROSE, 'A 型比例 c 改变', '两类细胞各自的表达固定'),
    ]:
        heading(s, x0, 805, label, col)
        for dx, label, width in [(61, '基因型', 122), (328, variable, 217), (599, 'Bulk 均值', 124)]:
            node(s, x0+dx, 862, label, col, fill, width)
        s.line(x0+131, 862, x0+208, 862, MUTED, 2, arrow=True)
        s.line(x0+448, 862, x0+526, 862, MUTED, 2, arrow=True)
        center(s, x0+328, 925, fixed, 20, MUTED)
    s.rect(391, 959, 818, 71, SKY, r=13)
    formula = center(s, 800, 1003, '混合表达均值  y = c·e', 26, BLUE, 700)
    subscript(formula, 'A', ' + (1 − c)·e')
    subscript(formula, 'B', None)
    s.foot('接缝读数为教学计数。路径 B 可形成真实的 Bulk 关联，但细胞内表达在模型中保持不变。')
    s.model(dict(beta=beta, fold=2**beta, expression=expression, junction_counts=counts))
    return s.save()


def coloc():
    s = SVG('03-05-coloc-h0-h4-and-susie.svg', '共定位｜先看总体后验，再拆多重信号',
            '经典 coloc 枚举区域假说；coloc.susie 比较两个研究的信号分量', 1120)
    s.panel(48, 158, 740, 855, 'A', '五个互斥假说的后验概率',
            '0.90 可以是条件比例，也可以是三个后验概率之和')
    s.panel(812, 158, 740, 855, 'B', 'GWAS 有两个峰，eQTL 只匹配次峰',
            '共享分量可能被更强的非共享峰掩盖')
    post = [.40, .25, .25, .01, .09]
    x, y = axes(s, 139, 317, 588, 275, (), (0, .1, .2, .3, .4), 4.55, .46,
                '', '后验概率', xmin=-.55)
    # Use two text rows in place of the generic x-axis title.
    s.root.remove(s.root.findall('text')[-1])
    for i, (p, sub, col) in enumerate(zip(
        post, ('均无关联', '仅性状 1', '仅性状 2', '两个变异', '共享变异'),
        (BLUE, BLUE, BLUE, GOLD, TEAL),
    )):
        s.rect(x(i)-30, y(p), 60, y(0)-y(p), col, r=0)
        center(s, x(i), y(p)-13, f'{p:.2f}', 21, col, 700)
        center(s, x(i), 626, f'H{i}', 21, INK, 700)
        center(s, x(i), 656, sub, 17, MUTED)
    conditional = post[4]/sum(post[3:])
    card(s, 87, 699, 662, 201, ROSE, [
        (40, '先问分母包含哪些假说', 21, CORAL, 700),
        (88, f'条件比例   H4 / (H3 + H4) = {conditional:.2f}', 27, CORAL, 700),
        (131, f'总体共享后验   PP.H4 = {post[4]:.2f}', 27, TEAL, 700),
        (172, f'至少一方无关联   H0 + H1 + H2 = {sum(post[:3]):.2f}', 20, INK, 500),
    ])
    s.text(90, 952, 'H3 与 H4 都以两种性状存在区域关联为前提。', 19, MUTED)

    peak_a, peak_b = 1041, 1328
    for xpos, letter, col in [(peak_a, 'A', GOLD), (peak_b, 'B', TEAL)]:
        center(s, xpos, 303, letter, 21, col, 700)
        s.line(xpos, 315, xpos, 635, col, 1.5, dash='5 6')

    for label, base, peaks in [
        ('GWAS', 453, [(peak_a, 108, GOLD), (peak_b, 66, TEAL)]),
        ('eQTL', 627, [(peak_b, 97, TEAL)]),
    ]:
        s.text(850, base-46, label, 20, INK, weight=700)
        s.line(970, base, 1497, base, GRID, 1.5)
        for px, height, col in peaks:
            pts = [(k, base-height*math.exp(-.5*((k-px)/24)**2)) for k in range(px-65, px+66, 2)]
            s.poly(pts, col, 3)
            s.circle(px, base-height, 5, col)
    s.text(1493, 659, '区域位置', 17, MUTED, 'end')
    card(s, 850, 699, 664, 93, ROSE, [
        (34, '单信号 coloc：A 主导 GWAS 证据', 22, CORAL, 700),
        (68, 'A 与 eQTL 的 B 不同，本例可能得到高 PP.H3。', 19, INK, 400),
    ])
    card(s, 850, 813, 664, 157, MINT, [
        (36, 'coloc.susie：拆分信号后逐对比较', 22, TEAL, 700),
        (76, 'GWAS A × eQTL B   →   支持不同变异（H3）', 20, INK, 400),
        (117, 'GWAS B × eQTL B   →   支持共享变异（高 PP.H4）', 20, TEAL, 700),
    ])
    s.foot('左为正文手算后验。右为信号示意；逐对后验取决于区域证据、匹配的有符号 LD 和先验。')
    s.model(dict(posterior=post, both_associated=sum(post[3:]), conditional_h4=conditional))
    return s.save()


def causal_paths():
    s = SVG('03-05-smr-heidi-vs-twas-causality.svg', '共享变异与表达介导是两个问题',
            '用三种因果结构读懂 coloc、SMR + HEIDI 与 TWAS 的证据边界', 1100)
    s.panel(48, 158, 1504, 409, 'A', '相似的区域关联可由三种路径产生',
            'G：遗传变异   ｜   E：表达   ｜   Y：性状')
    for i, (title, fill, col, note) in enumerate([
        ('① 垂直多效／表达介导', MINT, TEAL, '同一变异经表达影响性状'),
        ('② 水平多效／独立效应', SKY, BLUE, '同一变异通过独立路径影响两者'),
        ('③ LD 连锁／不同变异', ROSE, CORAL, '两个相关变异分别驱动表达和性状'),
    ]):
        x = 80 + 488*i
        s.rect(x, 272, 464, 259, fill, r=13)
        heading(s, x+22, 310, title, col)
        center(s, x+232, 506, note, 18, MUTED)
    x = 80
    for dx, label in [(76, 'G'), (232, 'E'), (388, 'Y')]:
        node(s, x+dx, 406, label, TEAL, 'white', 70)
    for dx in (76, 232):
        s.line(x+dx+43, 406, x+dx+111, 406, MUTED, 2.1, arrow=True)
    x = 568
    node(s, x+105, 406, 'G', BLUE, 'white', 70)
    for yy, label in [(362, 'E'), (451, 'Y')]:
        node(s, x+358, yy, label, BLUE, 'white', 70)
        s.line(x+150, 406, x+310, yy, MUTED, 2.1, arrow=True)
    x = 1056
    for dx, top, bottom in [(110, 'G₁', 'E'), (354, 'G₂', 'Y')]:
        node(s, x+dx, 356, top, CORAL, 'white', 70)
        node(s, x+dx, 452, bottom, CORAL, 'white', 70)
        s.line(x+dx, 387, x+dx, 420, MUTED, 2.1, arrow=True)
    center(s, x+232, 345, 'LD', 17, CORAL, 700)
    s.path(f'M {x+158} 360 H {x+306}', CORAL, 1.8, stroke_dasharray='5 5',
           marker_start='url(#arrCoral)', marker_end='url(#arrCoral)')

    s.panel(48, 593, 1504, 403, 'B', '方法各自提供哪类证据')
    for x, fill, col, title, lines in [
        (80, MINT, TEAL, 'coloc', [
            '比较区域关联配置的后验概率。',
            'H3 支持两个变异，H4 支持共享。',
            '依赖区域覆盖、先验与模型假设。',
        ]),
        (568, SKY, BLUE, 'SMR + HEIDI', [
            'SMR 例：Wald 比值 0.2 / 0.4 = 0.5。',
            'HEIDI 检验邻近相关标记的异质性。',
            'nsnp_HEIDI = 4 表示纳入 4 个标记。',
            '低功效时，未拒绝仍可能漏掉连锁。',
        ]),
        (1056, SAND, GOLD, 'TWAS', [
            '检验遗传预测表达与性状的关联。',
            '邻近基因共调控或 LD 可产生共显著。',
            '区分连锁的能力有限，可接多基因解析。',
        ]),
    ]:
        card(s, x, 665, 464, 208, fill, [
            (40, title, 24, col, 700),
            *((80+i*35, label, 18, INK, 400) for i, label in enumerate(lines)),
        ])
    s.rect(80, 895, 1440, 65, ROSE, r=12)
    center(s, 800, 935, '仅凭上述汇总统计分析，三种方法均无法单独区分 ① 表达介导与 ② 水平多效。', 24, CORAL, 700)
    s.foot('HEIDI 异质性检验使用相关标记；未通过输入条件的基因应标为未评估。')
    s.model(dict(beta_expression=.4, beta_trait=.2, wald=.2/.4, nsnp_heidi=4))
    return s.save()


def coordinate_mapping():
    s = SVG('03-06-coordinate-mapping-and-l2g.svg', '从坐标重叠到候选靶基因',
            '最近基因取决于距离定义；靶基因优先级还需要整合分子和功能证据', 1260)
    s.panel(48, 158, 1504, 527, 'A', '坐标基准、基因体距离与 TSS 距离')
    a, b, query = (0, 1000), (1200, 2000), 900
    genes = [a, b]
    start1, end1 = 101, 200
    start0, end0 = start1-1, end1

    def overlap(first, second):
        return max(0, min(first[1], second[1])-max(first[0], second[0]))

    overlaps = [overlap((10, 20), interval) for interval in [(15, 25), (20, 30)]]
    body_distances = [max(lo-query, query-hi, 0) for lo, hi in genes]
    tss_distances = [abs(query-lo) for lo, _ in genes]
    card(s, 83, 226, 1434, 63, SKY, [
        (39, f'1 基闭区间 [{start1}, {end1}]  →  BED 0 基半开 [{start0}, {end0})'
             f'，长度均为 {end0-start0} bp', 20, BLUE, 700),
    ])
    s.text(758, 265, f'[10, 20) 与 [15, 25) 重叠 {overlaps[0]} bp，与 [20, 30) 重叠 {overlaps[1]} bp',
           19, BLUE)
    x = lambda bp: 107 + .47*bp
    s.line(x(0), 402, x(2000)+12, 402, MUTED, 1.5, arrow=True)
    for (lo, hi), name, col, fill in zip(genes, ('A', 'B'), (TEAL, BLUE), (MINT, SKY)):
        s.rect(x(lo), 375, x(hi)-x(lo), 23, fill, r=0)
        s.line(x(lo)+4, 387, x(hi)-8, 387, col, 2.5, arrow=True)
        s.circle(x(lo), 387, 6, col)
        s.text(x(lo)+13, 356, f'基因 {name}（+） [{lo}, {hi})', 20, col, weight=700)
    for bp in (0, 900, 1000, 1200, 2000):
        s.line(x(bp), 402, x(bp), 410, MUTED)
        center(s, x(bp), 434, bp, 17, MUTED)
    s.line(x(query), 337, x(query), 403, CORAL, 2, dash='5 4')
    center(s, x(query), 324, f'pos = {query}', 21, CORAL, 700)
    center(s, x(0)+18, 471, 'TSS A', 17, TEAL, 700)
    center(s, x(1200), 471, 'TSS B', 17, BLUE, 700)
    s.line(x(0), 490, x(query), 490, TEAL, 1.7)
    s.line(x(query), 490, x(1200), 490, BLUE, 1.7)
    for bp, col in [(0, TEAL), (query, CORAL), (1200, BLUE)]:
        s.line(x(bp), 484, x(bp), 496, col, 1.7)
    center(s, x(query/2), 521, f'{tss_distances[0]} bp', 19, TEAL, 700)
    center(s, x((query+1200)/2), 521, f'{tss_distances[1]} bp', 19, BLUE, 700)
    card(s, 1092, 324, 425, 176, MINT, [
        (42, '按基因体距离选 A', 24, TEAL, 700),
        (74, f'A：{body_distances[0]} bp     B：{body_distances[1]} bp', 19, INK, 400),
        (119, '按 TSS 距离选 B', 24, BLUE, 700),
        (151, f'A：{tss_distances[0]} bp     B：{tss_distances[1]} bp', 19, INK, 400),
    ])
    s.line(84, 548, 1517, 548)
    heading(s, 86, 609, '负链基因（−）', BLUE)
    s.rect(283, 588, 334, 25, SKY, r=0)
    s.line(607, 600, 293, 600, BLUE, 2.5, arrow=True)
    s.circle(617, 600, 6, BLUE)
    center(s, 283, 644, 'start', 17, MUTED)
    center(s, 617, 644, 'end', 17, MUTED)
    s.text(680, 595, 'TSS 在坐标较大端：以 1 基坐标表示为 end；对应的 0 基碱基索引为 end − 1。', 20, INK)
    s.text(680, 637, '同一坐标系内，以 TSS 为 t：正链下游偏移 x − t，负链下游偏移 t − x。', 19, MUTED)

    s.panel(48, 711, 1504, 444, 'B', 'L2G 式靶基因优先排序',
            '阶梯展示证据由位置到功能的递进；实际权重取决于组织、性状和模型')
    for i, (label, col, fill) in enumerate([
        ('精细定位高 PIP ＋ 编码后果', TEAL, MINT),
        ('eQTL / sQTL 共定位', BLUE, SKY),
        ('染色质三维接触 / ABC', GOLD, SAND),
        ('基因体 / TSS 距离与区间覆盖', MUTED, C['pale']),
    ]):
        w, y = 490+i*102, 808+i*69
        s.rect(529-w/2, y, w, 54, fill, r=9)
        s.rect(529-w/2+10, y+11, 5, 32, col, r=2)
        center(s, 529, y+35, label, 22, col, 700)
    card(s, 1000, 819, 517, 247, SKY, [
        (39, '多对多连接会增加注释行', 23, BLUE, 700),
        (86, '1 个变异 × 2 个转录本 × 3 条注释 = 6 行', 20, INK, 500),
        (136, '统计前按目标单位去重：', 20, BLUE, 700),
        (175, '变异、区域、变异–基因对、基因', 20, INK, 400),
        (215, '每个单位的计数含义各不相同。', 18, MUTED, 400),
    ])
    s.foot('基因体示例按图示坐标边界计算几何距离。真实分析需统一参考版本、坐标基准与距离定义。')
    s.model(dict(genes=genes, query=query, body_distances=body_distances,
                 tss_distances=tss_distances, closed=[start1, end1], half_open=[start0, end0],
                 overlaps=overlaps, annotation_rows=1*2*3))
    return s.save()


def ldsc():
    s = SVG('03-06-ldsc-intercept-and-rg.svg', 'LDSC｜斜率、截距与两类相关',
            '横轴是 LD Score；单性状分析看 χ²，双性状分析看有符号 Z 分数乘积', 1130)
    s.panel(48, 158, 740, 866, 'A', '单性状｜分解 χ² 膨胀',
            '斜率随 SNP 遗传力增加；截距反映模型中的基线膨胀')
    s.panel(812, 158, 740, 866, 'B', '双性状｜估计遗传协方差与 rɡ',
            '模型成立且截距自由估计时，重叠样本可使基线偏移')
    positions = [5, 10, 15, 20, 25, 30, 35]
    residuals = [.019, -.026, .012, -.01, .012, -.026, .019]
    fits = [(1.02, .022, TEAL), (1.25, .011, CORAL)]
    x, y = axes(s, 146, 356, 570, 307, (0, 10, 20, 30, 40),
                (1, 1.2, 1.4, 1.6, 1.8, 2), 40, 2, 'LD Score ℓⱼ', '分箱平均 χ²', ymin=.92)
    series = []
    for intercept, slope, color in fits:
        s.line(x(0), y(intercept), x(40), y(intercept+40*slope), color, 3)
        s.circle(x(0), y(intercept), 5, 'white', color, 2)
        means = [intercept+slope*p+delta for p, delta in zip(positions, residuals)]
        for p, mean in zip(positions, means):
            s.circle(x(p), y(mean), 6, color, 'white', 1.6)
        series.append(dict(intercept=intercept, slope=slope, means=means))
    for idx, (intercept, _, col) in enumerate(fits):
        lx = 111+idx*317
        s.line(lx, 280, lx+28, 280, col, 3)
        s.text(lx+40, 287, f'截距 {intercept:.2f}', 21, col, weight=700)
    card(s, 86, 755, 664, 224, SKY, [
        (40, 'E[χ²ⱼ] ≈ 1 + Na + (Nh² / M)·ℓⱼ', 24, BLUE, 700),
        (86, '青绿：斜率较大、截距 1.02；λGC 偏高仍可能见于多基因性状。', 18, TEAL, 500),
        (127, '珊瑚：截距 1.25；可示意未控制分层或隐性亲缘的膨胀。', 18, CORAL, 500),
        (178, '分箱点和斜率用于演示，λGC 取决于逐 SNP 的 χ² 分布。', 18, MUTED, 400),
    ])

    x, y = axes(s, 915, 356, 566, 243, (0, 10, 20, 30, 40),
                (0, .2, .4, .6), 40, .68, 'LD Score ℓⱼ', 'E[Z₁ⱼ Z₂ⱼ]', ymin=-.05)
    cross_intercepts, cross_slope = [0, .16], .012
    for index, (intercept, col) in enumerate(zip(cross_intercepts, (BLUE, GOLD))):
        s.line(x(0), y(intercept), x(40), y(intercept+40*cross_slope), col, 3,
               dash='8 5' if index else None)
        s.circle(x(0), y(intercept), 5, 'white', col, 2)
        lx = 858+index*266
        s.line(lx, 280, lx+27, 280, col, 3, dash='8 5' if index else None)
        s.text(lx+38, 287, ('无重叠', '有重叠且表型相关')[index], 20, col, weight=700)
    card(s, 850, 687, 664, 117, SAND, [
        (38, '截距含重叠项  ρₛNₛ / √(N₁N₂)', 21, GOLD, 700),
        (79, '斜率 ∝ Covɡ；再用 √(Vɡ₁Vɡ₂) 标准化得到 rɡ。', 21, INK, 500),
    ])
    h1, h2, rg, re = .25, .36, .5, -.5
    rp = math.sqrt(h1*h2)*rg + math.sqrt((1-h1)*(1-h2))*re
    card(s, 850, 824, 664, 155, MINT, [
        (37, 'rₚ = √(h₁²h₂²)·rɡ + √[(1 − h₁²)(1 − h₂²)]·rₑ', 25, TEAL, 700),
        (79, f'例：h₁² = {h1:.2f}，h₂² = {h2:.2f}，rɡ = {rg:.2f}，rₑ = −{abs(re):.2f}', 20, INK, 400),
        (123, f'遗传相关为正，本例表型相关 rₚ ≈ −{abs(rp):.3f}。', 21, INK, 500),
    ])
    s.foot('所有曲线均为合成示例。双性状截距的解释依赖 LDSC 模型与匹配的 LD 参考；报告 rɡ 时同时给出 SE。')
    s.model(dict(ld_bins=positions, single_trait=series, cross_intercepts=cross_intercepts,
                 cross_slope=cross_slope, h2=[h1, h2], rg=rg, re=re, rp=rp))
    return s.save()


def prs():
    s = SVG('03-06-prs-methods-and-ancestry-drop.svg', 'PRS｜怎样分配权重，怎样验证表现',
            '同一区块比较权重分配；独立目标样本用于评估预测表现与跨祖源迁移', 1120)
    s.panel(48, 158, 740, 855, 'A', '8 个关联 SNP｜硬截断与连续收缩',
            '同一 LD 区块的教学权重；两图共用纵轴量程与 SNP 顺序')
    s.panel(812, 158, 740, 855, 'B', '相对 ΔR²｜数据泄漏与祖源迁移',
            '以同祖源、独立 Target 的增量 R² 为基准')
    hard = [0, 0, .36, 0, 0, 0, 0, 0]
    shrinkage = [.035, .073, .18, .105, .051, .022, .012, .028]
    for top, label, weights, col in [
        (345, 'C+T｜区块内只保留 Lead SNP', hard, BLUE),
        (665, 'PRS-CS / LDpred2｜按 LD 联合收缩', shrinkage, TEAL),
    ]:
        heading(s, 87, top-65, label, col)
        x, y = axes(s, 152, top, 573, 147, range(1, 9),
                    (0, .1, .2, .3, .4), 8.6, .4, 'SNP 编号', '效应权重', xmin=.4)
        for j, value in enumerate(weights, 1):
            if value:
                s.rect(x(j)-16, y(value), 32, y(0)-y(value), col, r=0)
            else:
                s.line(x(j)-10, y(0)-2, x(j)+10, y(0)-2, col, 2)
        if weights is hard:
            s.text(x(3)+22, y(hard[2])+5, 'Lead', 17, BLUE, weight=700)
    card(s, 86, 916, 664, 60, MINT, [
        (37, '评分  PRSᵢ = Σⱼ b̂ⱼ Gᵢⱼ   ｜   权重与剂量须使用同一效应等位基因', 19, TEAL, 700),
    ])

    relative = [1.0, 1.8, .4]
    x, y = axes(s, 920, 351, 562, 325, (), (0, .5, 1, 1.5, 2), 2.55, 2.05,
                '目标样本情景', '相对于独立同祖源基准（×）', xmin=-.55)
    s.root.findall('text')[-1].set('y', '781')
    s.line(x(-.55), y(1), x(2.55), y(1), BLUE, 1.5, dash='6 5')
    for i, (val, col, label, detail) in enumerate(zip(
        relative, (TEAL, CORAL, GOLD), ('同祖源', '同祖源', '跨祖源'), ('独立测试', '10% 样本重叠', '独立测试'),
    )):
        s.rect(x(i)-47, y(val), 94, y(0)-y(val), col, r=0)
        center(s, x(i), y(val)+33, f'{val:.1f}×', 24, 'white', 700)
        center(s, x(i), 715, label, 20, INK, 700)
        center(s, x(i), 747, detail, 18, MUTED)
    card(s, 850, 813, 664, 163, ROSE, [
        (36, '重叠组：发现 GWAS 泄漏至测试，表现可虚高。', 20, CORAL, 700),
        (79, '跨祖源：LD 与频率变化会影响预测迁移。', 20, INK, 500),
        (126, '三根柱高均为示意；重叠 10% 不决定膨胀幅度。', 19, MUTED, 400),
    ])
    s.foot('ΔR² 为加入 PRS 前后、相对于同一协变量模型的 R² 增量；权重和相对表现均为教学示意。')
    s.model(dict(hard_weights=hard, shrinkage_weights=shrinkage, relative_delta_r2=relative, overlap=.1))
    return s.save()


def audit(paths, report):
    import validate_popgen_figures as validator

    validator.PREVIEW = Path(tempfile.mkdtemp(prefix='gwas56-preview-'))
    results = [validator.audit_svg(path, ET.parse(path).getroot()) for path in paths]
    issue_keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    totals = {key: sum(len(result[key]) for result in results) for key in issue_keys}
    payload = dict(render_engine='librsvg / Pango', preview_dir=str(validator.PREVIEW),
                   xml_valid=sum(result['xml_valid'] for result in results),
                   figures=results, totals=totals)
    report.write_text(json.dumps(payload, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    return not any(totals.values())


FIGURES = (eqtl_sqtl, coloc, causal_paths, coordinate_mapping, ldsc, prs)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='run the rendered SVG validator and write its JSON report')
    args = parser.parse_args()
    paths = [plot() for plot in FIGURES]
    for path in paths:
        root = ET.parse(path).getroot()
        print(f'{path.name}  {root.get("width")}×{root.get("height")}')
    return 1 if args.audit and not audit(paths, args.audit) else 0


if __name__ == '__main__':
    raise SystemExit(main())
