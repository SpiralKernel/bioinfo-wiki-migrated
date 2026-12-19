#!/usr/bin/env python3
"""Build six single-cell teaching SVGs for Wiki chapters 03 and 04.

Generation uses the standard library. Render with the shared geometry validator:
    /usr/bin/python3 scripts/plot_omics_g34.py --audit /tmp/audit_omics34.json
"""
from argparse import ArgumentParser
import json
import math
from pathlib import Path
import random
from statistics import mean, median
import tempfile
import xml.etree.ElementTree as ET

from plot_popgen_figures import C, ROOT, SVG as PopgenSVG, axes

OUT = ROOT / '04-转录组与多组学定量/assets'
TEAL, BLUE, CORAL, GOLD, PURPLE = (C[key] for key in ('teal', 'blue', 'coral', 'gold', 'purple'))
INK, MUTED, GRID = (C[key] for key in ('ink', 'muted', 'grid'))
MINT, SKY, ROSE, SAND = '#E8F3F0', '#EBF1F7', '#F7ECE8', '#F6F0E3'
PANEL_Y, PANEL_H, HEIGHT = 158, 740, 1000


class SVG(PopgenSVG):
    def save(self):
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def label(s, x, y, text, size=20, color=INK, weight=400):
    return s.text(x, y, text, size, color, 'middle', weight)


def box(s, x, y, width, height, fill, title, note, color=INK):
    s.rect(x, y, width, height, fill, r=12)
    s.text(x+19, y+32, title, 21, color, weight=700)
    s.text(x+19, y+62, note, 17, MUTED)


def panels(s, left, right):
    for x, letter, (title, subtitle) in [(48, 'A', left), (812, 'B', right)]:
        s.panel(x, PANEL_Y, 740, PANEL_H, letter, title, subtitle)


def point(s, x, y, color, shape='circle', radius=5):
    if shape == 'circle':
        s.circle(x, y, radius, color, 'white', 1)
    elif shape == 'square':
        s.rect(x-radius, y-radius, 2*radius, 2*radius, color, 'white', r=0, stroke_width=1)
    else:
        s.el('polygon', points=f'{x},{y-radius} {x+radius},{y} {x},{y+radius} {x-radius},{y}',
             fill=color, stroke='white', stroke_width=1)


def dashes(s, pts, color, width=2):
    s.poly(pts, color, width, stroke_dasharray='6 5')


def qc_ambient_doublets():
    s = SVG('04-03-scrna-qc-ambient-and-doublets.svg', '单细胞质控｜联合看复杂度与线粒体比例',
            '按独立捕获通道估计质控边界、去环境 RNA 并检测双胞体', HEIGHT)
    panels(s, ('高 mt% 有两种来源', '合成散点；边界仅示范该捕获通道的判读'),
           ('环境 RNA 与异型双胞体', '空液滴提供环境谱；双胞体模拟遵循物理共囊范围'))
    rng = random.Random(4031)
    groups = [
        ('健康心肌', 3.70, 15, .18, 2.8, 49, TEAL, 'circle'),
        ('低复杂度破损细胞', 2.34, 29, .16, 3.7, 13, CORAL, 'square'),
    ]
    samples = [
        [(loc + sx*rng.uniform(-1, 1), mt + sy*rng.uniform(-1, 1)) for _ in range(n)]
        for _, loc, mt, sx, sy, n, _, _ in groups
    ]
    x, y = axes(s, 140, 337, 579, 308, (2, 2.5, 3, 3.5, 4, 4.5), (0, 5, 15, 25, 35),
                4.65, 36, 'log10(nGenes)', 'pct_counts_mt（%）', xmin=1.95)
    cells = samples[0] + samples[1]
    genes, mt = zip(*cells)
    scale, genes_k, mt_k = 1.4826, 5, 3
    genes_median, mt_median = median(genes), median(mt)
    genes_delta = genes_k*scale*median(abs(v-genes_median) for v in genes)
    mt_delta = mt_k*scale*median(abs(v-mt_median) for v in mt)
    genes_bounds = genes_median-genes_delta, genes_median+genes_delta
    mt_upper = mt_median+mt_delta
    s.line(x(1.95), y(5), x(4.65), y(5), GOLD, 2, dash='4 5')
    for bound in genes_bounds:
        s.line(x(bound), y(0), x(bound), y(36), BLUE, 2, dash='8 5')
    s.line(x(1.95), y(mt_upper), x(4.65), y(mt_upper), BLUE, 2, dash='8 5')
    for group, coords in zip(groups, samples):
        for a, b in coords:
            point(s, x(a), y(b), group[-2], group[-1])
    for px, text, col, shape in [
        (99, '健康心肌中心 15%', TEAL, 'circle'),
        (305, '破损／低复杂度', CORAL, 'square'),
    ]:
        point(s, px, 270, col, shape, 6)
        s.text(px+16, 277, text, 17, INK)
    s.text(530, 277, '点线：固定 mt% < 5%', 17, GOLD)
    s.text(89, 749, '蓝虚线  median ± k × MAD（MAD 已乘 1.4826）', 19, BLUE, weight=700)
    s.text(89, 782, '示例：复杂度 k = 5；mt% 仅筛高尾，k = 3', 18, MUTED)
    box(s, 86, 806, 664, 77, SKY, 'scRNA-seq 完整细胞  /  snRNA-seq 细胞核',
        '全细胞多胞质成熟 mRNA；核富内含子，mt% 常 < 2%', BLUE)

    s.text(850, 281, '环境 RNA｜HBB / ALB 从破损细胞泄漏', 22, weight=700)
    for cx, caption in [(935, '破损细胞'), (1168, '空液滴'), (1401, '其他细胞')]:
        if cx == 935:
            s.path(f'M {cx+33} 358 A 45 45 0 1 0 {cx+33} 422', CORAL, 3, ROSE)
            point(s, cx-8, 390, CORAL, 'square', 10)
        else:
            s.circle(cx, 390, 45, 'white', BLUE, 2)
            if cx == 1401:
                s.circle(cx+8, 395, 17, MINT, TEAL, 2)
        for dx, dy in [(-21, -18), (12, -23), (-16, 17)]:
            point(s, cx+dx, 390+dy, GOLD, 'diamond', 5)
        label(s, cx, 467, caption, 19)
    for x0 in (991, 1226):
        s.line(x0, 390, x0+109, 390, MUTED, 2, arrow=True)
    s.text(850, 507, 'CellBender / SoupX 估计并剥离环境背景', 20, TEAL, weight=700)
    s.line(846, 534, 1514, 534)

    s.text(850, 574, '双胞体｜每个独立建库通道内模拟并打分', 22, weight=700)
    for j, (x0, group, fill) in enumerate([(850, '通道 1', SKY), (1189, '通道 2', MINT)]):
        s.rect(x0, 607, 318, 136, fill, r=12)
        s.text(x0+16, 638, group, 18, weight=700)
        for dx, col in [(38, BLUE), (80, TEAL)]:
            point(s, x0+dx, 677, col, 'circle' if j == 0 else 'square', 11)
        s.line(x0+109, 677, x0+188, 677, MUTED, 2, arrow=True)
        s.circle(x0+233, 677, 29, 'white', MUTED, 1.7)
        point(s, x0+223, 673, BLUE, 'circle' if j == 0 else 'square', 9)
        point(s, x0+242, 682, TEAL, 'circle' if j == 0 else 'square', 9)
        label(s, x0+159, 725, '同通道单细胞 → 模拟双胞体', 16, MUTED)
    s.text(850, 781, 'scDblFinder / Scrublet：禁止混拼多通道后统一模拟', 20, CORAL, weight=700)
    box(s, 850, 806, 658, 77, SAND, '每多捕获 1,000 个细胞，双胞体率约增 0.8 个百分点',
        '捕获 10,000 个时约 8%；经验值随上样量和平台变化', GOLD)
    s.foot('高代谢组织可有 15%–25% mt%；质控阈值须随通道与组织调整。图中 MAD 边界使用 log10，正文工作流示范 log1p。')
    s.model(dict(seed=4031, fixed_mt_percent=5, cardiomyocyte_center_mt_percent=15,
                 high_metabolism_mt_percent=[15, 25], nuclear_mt_typical_below_percent=2,
                 mad=dict(scale=scale, genes_k=genes_k, mt_k=mt_k, log10_ngenes=list(genes_bounds),
                          mt_upper_percent=mt_upper),
                 synthetic_cells=dict(healthy=samples[0], damaged=samples[1]),
                 within_capture_channel=True, doublet_example=dict(per_cells=1000, percentage_points=.8,
                                                                 cells=10000, percent=8)))
    return s.save()


def neighbors(positions, k):
    return [set(sorted((j for j in range(len(positions)) if j != i),
                       key=lambda j: abs(positions[j]-value))[:k])
            for i, value in enumerate(positions)]


def graph_row(s, y, positions, edges, weights=None):
    # Even spacing keeps the close pairs legible. Labels show the 1D distances.
    xs = (162, 336, 506, 680)
    for i, j in sorted(edges, key=lambda pair: pair[1]-pair[0], reverse=True):
        left, right = xs[i]+9, xs[j]-9
        w = weights[i, j] if weights is not None else None
        col = TEAL if j-i == 1 and i != 1 else (CORAL if w in (None, 0) else BLUE)
        width = 3.5 if w != 0 else 2.3
        dash = '6 6' if w == 0 else None
        if j-i == 1:
            s.line(left, y, right, y, col, width, dash=dash)
        else:
            s.path(f'M {left} {y-4} Q {(left+right)/2} {y-83} {right} {y-4}', col, width)
        if weights is not None:
            if j-i == 1:
                label(s, (left+right)/2, y+26, '0' if w == 0 else '1/3', 16, col, 700)
            else:
                label(s, (left+right)/2, y-55, '1/3', 16, col, 700)
    for x, val, col in zip(xs, positions, [TEAL, TEAL, BLUE, BLUE]):
        point(s, x, y, col, radius=8)
        label(s, x, y+29, f'{val:.1f}', 18, INK, 700)


def knn_snn_leiden():
    s = SVG('04-03-knn-snn-and-leiden-resolution.svg', '邻居图决定可连通性，分辨率决定切分尺度',
            '四点算例对照 kNN 与 SNN；连续流形可被划成不同数量的 Leiden 社区', HEIGHT)
    panels(s, ('四个位置，两种 k', '绘制对称化邻接关系；节点横向等距排版'),
           ('Leiden｜连续流形的两种切法', '每行位置完全一致；颜色与竖虚线标示示意社区'))
    pos = (0.0, 0.1, 3.0, 3.1)
    neighbor_sets = {k: neighbors(pos, k) for k in (1, 2)}
    edges = {k: {tuple(sorted((i, j))) for i, ns in enumerate(table) for j in ns}
             for k, table in neighbor_sets.items()}
    n = neighbor_sets[2]
    weights = {(i, j): len(n[i] & n[j])/len(n[i] | n[j]) for i, j in edges[2]}
    s.text(86, 294, 'k = 1  ｜  2 个连通分支', 22, TEAL, weight=700)
    graph_row(s, 343, pos, edges[1])
    s.text(86, 432, 'k = 2  ｜  1 张连通图', 22, BLUE, weight=700)
    s.text(748, 432, '中央桥的距离 = 2.9', 17, CORAL, 'end')
    graph_row(s, 519, pos, edges[2])
    s.text(86, 609, 'SNN  ｜  对 k = 2 的边按 Jaccard 重新赋权', 21, weight=700)
    graph_row(s, 699, pos, edges[2], weights)
    box(s, 86, 772, 664, 100, SKY, 'w(u, v) = |N(u) ∩ N(v)| / |N(u) ∪ N(v)|',
        '排除自身时，中央桥权重为 0；其余两条跨组边仍为 1/3。', BLUE)

    resolution_examples = [(0.2, 2), (1.0, 5)]
    ribbon_size = 40
    ribbon = [(876+15.6*i, 23*math.sin(i*math.tau/39)) for i in range(ribbon_size)]
    colors = (TEAL, BLUE, PURPLE, GOLD, CORAL)
    for (gamma, count), y0 in zip(resolution_examples, (370, 547)):
        s.text(850, y0-75, f'γ = {gamma:.1f}  ｜  切成 {count} 块', 22, weight=700)
        for cut in range(1, count):
            xx = 876+15.6*(cut*ribbon_size/count-.5)
            s.line(xx, y0-40, xx, y0+48, MUTED, 1.5, dash='5 4')
        s.poly([(xx, y0+dy) for xx, dy in ribbon], GRID, 3)
        for i, (xx, dy) in enumerate(ribbon):
            group = i*count//ribbon_size
            point(s, xx, y0+dy, colors[group], ('circle', 'square', 'diamond')[group % 3], 6)
    s.text(850, 644, '模块度 Q：只累加同社区内的「观测边权 − γ × 期望边权」', 19, weight=700)
    s.text(850, 681, '期望项由加权度 kᵢ、kⱼ 与总权重 2m 决定。', 19, MUTED)
    box(s, 850, 772, 664, 100, ROSE, '有离散聚类边界 ≠ 存在离散细胞亚群',
        '这里的 2 块和 5 块只示意颗粒度，实际划分随图和目标函数变化。', CORAL)
    s.foot('左图 SNN 使用排除自身的有向近邻集合，在对称化 kNN 的边上重加权；不同建图实现的候选边与剪枝可能不同。')
    s.model(dict(positions=pos, knn=[dict(k=k, neighbors=[sorted(ns) for ns in neighbor_sets[k]],
                                         components=components) for k, components in [(1, 2), (2, 1)]],
                 bridge_distance=round(pos[2]-pos[1], 1), snn_excludes_self=True,
                 snn_edges=[dict(source=i, target=j, weight=weights[i, j]) for i, j in sorted(weights)],
                 leiden_schematic=[dict(gamma=g, displayed_clusters=c) for g, c in resolution_examples],
                 ribbon_points=ribbon_size))
    return s.save()


def cloud(s, cx, cy, rx, ry, offsets, color, shape):
    for a, b in offsets:
        point(s, cx+rx*a, cy+ry*b, color, shape, 5)


def umap_integration():
    s = SVG('04-03-umap-geometry-and-batch-integration.svg', 'UMAP 几何与批次整合｜回到高维邻居图判断',
            '二维坐标用于展示；整合应保留跨样本可复核的生物状态', HEIGHT)
    panels(s, ('同一邻居图，二维外观可以不同', '同色同形代表同一组细胞；点数固定，布局为示意'),
           ('整合三态｜同时检视批次与生物状态', '圆／方区分技术批次；菱形代表疾病独有状态'))
    rng = random.Random(4033)
    points_per_group = 22
    offsets = [[(r*math.cos(a), r*math.sin(a))
                for r, a in [(math.sqrt(rng.random()), rng.random()*math.tau)
                             for _ in range(points_per_group)]] for _ in range(2)]
    for i, (title, y0, spread, gap) in enumerate([
        ('高维邻居图的局部连边', 355, ((63, 43), (65, 41)), 232),
        ('2D UMAP 外观示意', 558, ((46, 33), (88, 53)), 355),
    ]):
        s.text(87, y0-69, title, 20, weight=700)
        left, right = 405-gap/2, 405+gap/2
        bridge = [(left+40+(gap-80)*j/6, y0-14*math.sin(j*math.pi/6)) for j in range(7)]
        if i == 0:
            s.poly(bridge, GOLD, 2)
        for j, (xx, yy) in enumerate(bridge):
            if i == 1:
                xx = left-18+j*15 if j < 3 else right-75+(j-3)*17
                yy = y0+20-8*(j % 3)
            point(s, xx, yy, GOLD, 'diamond', 5)
        for cx, (rx, ry), pts, col, shape in zip(
            (left, right), spread, offsets, (TEAL, BLUE), ('circle', 'square')
        ):
            cloud(s, cx, y0, rx, ry, pts, col, shape)
    s.text(87, 662, '图上间距和岛屿面积会失真；二维整体旋转等价。', 20, weight=700)
    box(s, 86, 710, 664, 75, SKY, '聚类在 PCA／整合潜空间的邻居图上完成',
        '禁止在 2D UMAP 坐标上重跑聚类来定义细胞群。', BLUE)
    s.text(89, 841, '图上断开时，回查高维图里是否仍有连接路径。', 19, MUTED)

    batch_a, batch_b = [group[:14] for group in offsets]
    disease = offsets[0][:8]
    scenarios = [
        ('欠整合', 'PCA：PC1 主要反映技术批次', (1168, 1384, 1481), 327, SAND),
        ('合理整合', '对齐共同类型，保留疾病独有状态', (1240, 1250, 1447), 503, MINT),
        ('过度整合', '疾病独有状态被揉入共同类型', (1240, 1250, 1245), 679, ROSE),
    ]
    for title, note, centers, y0, fill in scenarios:
        s.rect(850, y0-68, 665, 147, fill, r=12)
        s.text(870, y0-20, title, 22, weight=700)
        for cx, yy, pts, col, shape, radius in [
            (centers[0], y0, batch_a, TEAL, 'circle', 44),
            (centers[1], y0+6, batch_b, BLUE, 'square', 44),
            (centers[2], y0-8, disease, CORAL, 'diamond', 28),
        ]:
            cloud(s, cx, yy, radius, 29, pts, col, shape)
        s.text(870, y0+58, note, 18, MUTED)
    for px, caption, color, shape in [
        (867, '批次 1', TEAL, 'circle'), (1014, '批次 2', BLUE, 'square'),
        (1161, '疾病独有状态', CORAL, 'diamond'),
    ]:
        point(s, px, 824, color, shape, 7)
        s.text(px+15, 831, caption, 18)
    s.foot('点位仅用于比较几何外观；实际应核查跨供体重现性、标记表达和批次／条件是否混杂。整合坐标用于建图。')
    s.model(dict(seed=4033, conceptual_geometry=True, pca_variance_example_axis=1,
                 umap_dimensions=2, projection_cells_per_group=points_per_group, bridge_cells=7,
                 integration_cases=[dict(label=title, common_batch_centers=centers[:2],
                                         disease_center=centers[2])
                                    for title, _, centers, _, _ in scenarios],
                 common_cells_per_batch=len(batch_a), disease_only_cells=len(disease)))
    return s.save()


def pseudoreplication():
    s = SVG('04-04-pseudoreplication-vs-pseudobulk.svg', '伪重复｜细胞数失衡可制造表观表达差异',
            '同一供体内的细胞共享背景；条件分配与生物重复都在供体层级', HEIGHT)
    panels(s, ('四名供体，同一细胞类型', '柱高为供体内细胞基因均值；n 为捕获细胞数'),
           ('Pseudobulk｜按供体和细胞类型求和', '每名有该类型表达观测的供体对应计数矩阵的一列'))
    donors = (('A1', 100, 1), ('A2', 10, 9), ('B1', 100, 4), ('B2', 10, 6))
    groups = (donors[:2], donors[2:])
    pooled = [sum(n*m for _, n, m in g)/sum(n for _, n, _ in g) for g in groups]
    equal = [mean(m for _, _, m in g) for g in groups]
    fold = pooled[1]/pooled[0]
    x, y = axes(s, 143, 311, 578, 253, (), (0, 2, 4, 6, 8, 10), 4.6, 10.6,
                '', '基因表达均值', xmin=.4)
    s.root.remove(s.root[-1])  # Replace the generic axis title with the two condition labels.
    for idx, (name, count, value) in enumerate(donors, 1):
        xx = x(idx)
        col = BLUE if idx <= 2 else TEAL
        s.rect(xx-31, y(value), 62, y(0)-y(value), col, r=0)
        point(s, xx, y(value), col, 'circle' if idx <= 2 else 'square', 6)
        label(s, xx+46, y(value)-8, str(value), 19, col, 700)
        label(s, xx, 591, name, 19, INK, 700)
        label(s, xx, 612, f'n = {count}', 16, MUTED)
    label(s, x(1.5), 642, '对照 A', 18, BLUE, 700)
    label(s, x(3.5), 642, '处理 B', 18, TEAL, 700)
    box(s, 86, 661, 664, 86, ROSE, f'细胞混池   {pooled[0]:.2f} vs {pooled[1]:.2f}   ｜   表观 {fold:.2f}×',
        '按细胞数加权，捕获 100 颗的 A1／B1 主导组均值。', CORAL)
    box(s, 86, 763, 664, 86, MINT, f'供体等权   {equal[0]:.2f} vs {equal[1]:.2f}   ｜   本例均值相同',
        '每组有 2 名独立供体；相同均值是描述性结果。', TEAL)

    box(s, 850, 266, 664, 80, SKY, '选定细胞类型 t，按供体 i 分组',
        '输入为基因 × 细胞的原始整数 UMI 计数', BLUE)
    s.rect(850, 377, 664, 80, MINT, r=12)
    formula = s.text(869, 411, 'K', 23, TEAL, weight=700)
    for term, shift, tail in [('gi', 'sub', ''), ('(t)', 'super', ' = Σ'),
                              ('c ∈ (i, t)', 'sub', ' K'), ('gic', 'sub', '')]:
        span = ET.SubElement(formula, 'tspan', {'baseline-shift': shift, 'font-size': '68%'})
        span.text, span.tail = term, tail
    s.text(869, 439, '对属于供体 i、且细胞类型为 t 的所有细胞求和', 17, MUTED)
    box(s, 850, 488, 664, 80, SKY, 'DESeq2 / edgeR-LRT',
        '基因 × 供体计数矩阵，以批次和条件构建设计', BLUE)
    for yy in (350, 461):
        s.line(1182, yy, 1182, yy+22, MUTED, 1.8, arrow=True)
    s.rect(850, 623, 664, 226, ROSE, r=12)
    s.text(870, 658, '三条推断边界', 22, CORAL, weight=700)
    for i, warning in enumerate((
        '① 禁止对 log1p(CP10K) 矩阵取均值替代计数求和。',
        '② 未捕获类型 t 的供体无该类型表达观测，禁止填 0。',
        '③ 禁止用同一表达数据聚类后检验证实该簇（Double Dipping）。',
    )):
        s.text(870, 704+45*i, warning, 19, INK)
    s.foot('左图供体等权均值用于说明加权偏差；右图伪批量以原始 UMI 求和并重新建模。2.42× 是表观效应，算例没有进行显著性检验。')
    s.model(dict(donors=[dict(id=d, cells=n, mean=m) for d, n, m in donors],
                 cells_per_condition=[sum(n for _, n, _ in g) for g in groups],
                 independent_donors_per_condition=[len(g) for g in groups], pooled_means=pooled,
                 donor_equal_means=equal, pooled_fold=fold, raw_integer_umi=True))
    return s.save()


def differential_abundance():
    s = SVG('04-04-differential-abundance-and-milo.svg', '差异丰度｜分母变化与局部邻域信号',
            '比例取决于捕获总数；连续状态中的差异可跨越固定分群边界', HEIGHT)
    panels(s, ('A 的捕获数不变，占比却上升', '堆叠柱高为捕获细胞数；段内同时标出计数和组内比例'),
           ('Milo｜相互重叠的局部邻域', '同一流形与同一局部信号；圆环表示重叠邻域'))
    counts = [(100, 100), (100, 50)]
    proportions = [[n/sum(group) for n in group] for group in counts]
    x, y = axes(s, 146, 311, 567, 345, (), (0, 50, 100, 150, 200), 2.55, 216,
                '捕获条件', '捕获细胞数', xmin=.45)
    for idx, ((a, b), (pa, pb), name) in enumerate(zip(counts, proportions, ('对照', '处理')), 1):
        xx = x(idx)
        for lower, upper, color, text in [(0, a, TEAL, f'A  {a}  /  {pa:.1%}'),
                                          (a, a+b, BLUE, f'B  {b}  /  {pb:.1%}')]:
            s.rect(xx-103, y(upper), 206, y(lower)-y(upper), color, r=0)
            label(s, xx, y((lower+upper)/2)+26, text, 21, 'white', 700)
        label(s, xx, y(a+b)-15, f'合计 {a+b}', 18, INK, 700)
        label(s, xx, 686, name, 19, weight=700)
    s.line(x(1)+105, y(100), x(2)-106, y(100), TEAL, 2, dash='6 5')
    box(s, 86, 747, 664, 113, MINT, 'A = 100 → 100  ｜  A 占比 50.0% → 66.7%',
        'B 减半使分母由 200 变为 150；A 的捕获量没有变化。', TEAL)
    s.text(106, 842, 'scCODA：用相对稳定的细胞类型作对数比参照。', 17, MUTED)

    def manifold(row):
        return [(881+20*j, row+22*math.sin(j*math.tau/30)) for j in range(31)]

    boundary = 1181
    s.text(850, 280, '整簇汇总｜局部变化被两边分别稀释', 21, weight=700)
    s.rect(850, 301, 331, 151, SKY, r=0)
    s.rect(1181, 301, 331, 151, MINT, r=0)
    label(s, 968, 333, '固定簇 1', 17, BLUE, 700)
    label(s, 1387, 333, '固定簇 2', 17, TEAL, 700)
    s.line(boundary, 315, boundary, 432, MUTED, 1.8, dash='6 5')
    s.text(850, 491, 'Milo｜跨过旧边界的重叠邻域保留局部信号', 21, weight=700)
    for j, (cx, cy) in enumerate(manifold(586)[3:29:4]):
        col = CORAL if j in (2, 3, 4) else BLUE
        s.el('ellipse', cx=cx, cy=cy, rx=62, ry=43, fill=col, fill_opacity=.095,
             stroke=col, stroke_width=2.1, stroke_dasharray=None if col == CORAL else '5 4')
    local_signal = list(range(12, 19))
    for row in (390, 586):
        coords = manifold(row)
        s.poly(coords, MUTED, 1.6)
        for j, (xx, yy) in enumerate(coords):
            point(s, xx, yy, CORAL if j in local_signal else MUTED,
                  'diamond' if j in local_signal else 'circle', 6 if j in local_signal else 4)
    point(s, 864, 665, CORAL, 'diamond', 7)
    s.text(882, 672, '局部示意信号；红实线圈表示同向正 logFC 邻域', 17, CORAL)
    box(s, 850, 747, 664, 113, SKY, '邻域 × 供体计数 → 负二项 GLM → SpatialFDR',
        '纳入样本总细胞数尺度；用图重叠权重校正多重检验。', BLUE)
    s.text(870, 842, '邻域从 PCA／Harmony 的邻居图抽取，可复用同一细胞。', 17, MUTED)
    s.foot('这里比较的是捕获细胞数和相对占比；组织中的绝对丰度可用流式或原位定量核查。右图为局部 logFC 信号示意。')
    s.model(dict(control_counts=dict(A=100, B=100), treated_counts=dict(A=100, B=50),
                 totals=[sum(g) for g in counts], proportions=proportions,
                 a_change_percentage_points=100*(proportions[1][0]-proportions[0][0]),
                 fixed_clusters=2, schematic_graph_nodes=31, illustrative_neighborhoods=7,
                 local_signal_node_indices=local_signal))
    return s.save()


def trajectory_velocity():
    s = SVG('04-04-trajectory-and-rna-velocity-traps.svg', '拟时序与 RNA Velocity｜排序和方向来自假设',
            '同一相似图可从不同根排序；剪接动力学与二维投影都会影响方向判读', HEIGHT)
    panels(s, ('拟时序｜指定根后才有方向', '同样三群和同一条路径；拟时序轴表示相对顺序'),
           ('RNA Velocity｜从剪接相位推断方向', '单基因动力学示意；未剪接 u 与已剪接 s 分别计量'))
    rng = random.Random(4043)
    clusters = [(209, BLUE, 'circle'), (417, GOLD, 'square'), (624, TEAL, 'diamond')]
    offsets = [[(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(17)] for _ in clusters]
    for y0, root, direction in [(350, 0, 1), (526, 2, -1)]:
        s.text(86, y0-67, f'根设为 {"A" if root == 0 else "C"}', 21, weight=700)
        s.path(f'M 209 {y0} Q 309 {y0-20} 417 {y0} T 624 {y0}', MUTED, 2)
        for i, ((cx, col, shape), pts) in enumerate(zip(clusters, offsets)):
            if i == root:
                s.el('ellipse', cx=cx, cy=y0, rx=64, ry=37, fill='none', stroke=col,
                     stroke_width=2, stroke_dasharray='6 4')
            cloud(s, cx, y0, 49, 27, pts, col, shape)
            label(s, cx, y0+65, 'ABC'[i], 18, col, 700)
        start, end = (206, 625) if direction == 1 else (625, 206)
        s.line(start, y0+86, end, y0+86, MUTED, 2, arrow=True)

    s.rect(86, 649, 664, 220, SAND, r=12)
    s.text(106, 683, '伪连续连接｜损伤梯度也能拟合出主曲线', 21, GOLD, weight=700)
    s.path('M 182 766 C 327 716 492 798 652 744', GOLD, 2.4, stroke_dasharray='7 6')
    cloud(s, 205, 760, 40, 17, offsets[0], BLUE, 'circle')
    cloud(s, 619, 753, 40, 17, offsets[2], TEAL, 'diamond')
    label(s, 214, 817, '稳态类型 1 受损', 17)
    label(s, 614, 817, '稳态类型 2 受损', 17)
    s.text(106, 850, '仅凭拟合曲线无法推断祖先关系或真实时间。', 17, MUTED)

    x, y = axes(s, 897, 329, 288, 313, (0, .5, 1), (0, .5, 1), 1.03, 1.03,
                '已剪接 s（归一化量）', '未剪接 u（归一化量）')
    # du/dt = alpha - u; ds/dt = u - s, with alpha on and then off.
    alpha_on, alpha_off, beta, gamma, switch = 1, 0, 1, 1, 5
    induction = [(alpha_on*(1-(1+t)*math.exp(-t)), alpha_on*(1-math.exp(-t)))
                 for t in (switch*i/160 for i in range(161))]
    s0, u0 = induction[-1]
    repression = [((s0+u0*t)*math.exp(-t), u0*math.exp(-t))
                  for t in (9*i/200 for i in range(201))]
    dashes(s, [(x(0), y(0)), (x(1), y(1))], MUTED)
    for curve, color, arrow_at, marker in [
        (induction, TEAL, 25, 'arrTeal'), (repression, CORAL, 33, 'arrCoral'),
    ]:
        coords = [(x(a), y(b)) for a, b in curve]
        s.poly(coords, color, 3.2)
        s.poly(coords[arrow_at:arrow_at+6], color, 3.2, marker_end=f'url(#{marker})')
    s.circle(x(s0), y(u0), 6, GOLD, 'white', 1.3)
    for y0, caption, col, dash in [
        (742, '诱导', TEAL, None), (778, '关闭转录后的相位', CORAL, None),
        (814, 'ds/dt = 0 的关系线', MUTED, '6 5'),
    ]:
        s.line(851, y0-6, 885, y0-6, col, 2.5, dash=dash)
        s.text(896, y0, caption, 17, col, weight=600)
    s.text(850, 857, 'ds/dt = βu − γs', 23, weight=700)

    s.text(1210, 284, '动力学或投影失效', 21, weight=700)
    warnings = [
        ('① 转录爆发', '速率突变可破坏恒定速率近似。'),
        ('② 3′ 端浅测序', '内含子捕获不足会削弱 u 信号。'),
        ('③ 2D UMAP 平滑', '投影与邻域平滑可造出倒流。'),
    ]
    for idx, (title, note) in enumerate(warnings):
        box(s, 1210, 308+110*idx, 305, 86, ROSE, title, note, CORAL)
    for j in range(8):
        t = j/7
        point(s, 1246+32*j, 688-39*math.sin(math.pi*t), BLUE, 'circle', 5)
    s.path('M 1468 721 Q 1355 652 1246 721', CORAL, 2.7,
           stroke_dasharray='7 5', marker_end='url(#arrCoral)')
    label(s, 1363, 763, '反向投影箭头示意', 17, CORAL, 700)
    s.text(1210, 823, '方向可作假说，需独立证据', 17, MUTED)
    s.text(1210, 850, '验证细胞命运或因果关系。', 17, MUTED)
    s.foot('拟时序按表达相似图排序。相位曲线用同一组剪接／降解率绘制；金点是转录关闭处，箭头沿模型时间前进。')
    s.model(dict(seed=4043, trajectory_clusters=['A', 'B', 'C'], schematic_cells_per_cluster=17,
                 selected_roots=['A', 'C'], orderings=['ABC', 'CBA'],
                 phase_example=dict(alpha_on=alpha_on, alpha_off=alpha_off, beta=beta,
                                    gamma=gamma, switch_time=switch, switch_s=s0, switch_u=u0),
                 projected_reversal_is_schematic=True))
    return s.save()


FIGURES = (qc_ambient_doublets, knn_snn_leiden, umap_integration, pseudoreplication,
           differential_abundance, trajectory_velocity)


def audit(paths, report):
    from validate_popgen_figures import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='omics34-preview-'))
    roots = [ET.parse(path).getroot() for path in paths]
    for root in roots:
        json.loads(root.attrib['data-model'])
    results = [audit_svg(path, root, preview_dir=preview_dir) for path, root in zip(paths, roots)]
    keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    totals = {key: sum(len(result[key]) for result in results) for key in keys}
    xml_valid = sum(result['xml_valid'] for result in results)
    payload = dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir),
                   xml_valid=xml_valid, figures=results, totals=totals)
    report.write_text(json.dumps(payload, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(f'xml_valid={xml_valid}  ' + '  '.join(f'{key}={count}' for key, count in totals.items()))
    return xml_valid == len(FIGURES) and not any(totals.values())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render each SVG and write a geometry report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [plot() for plot in FIGURES]
    for path in paths:
        print(path.relative_to(ROOT))
    return 1 if args.audit and not audit(paths, args.audit) else 0


if __name__ == '__main__':
    raise SystemExit(main())
