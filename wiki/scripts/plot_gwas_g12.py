#!/usr/bin/env python3
"""Build the six teaching SVGs for GWAS Wiki chapters 01–02.

Run from any directory with Python 3.10+:
    python3 -B scripts/plot_gwas_g12.py
Only the standard library and shared Wiki drawing components are required.
"""
from itertools import accumulate
import math
from pathlib import Path
from statistics import NormalDist, linear_regression
import xml.etree.ElementTree as ET

from plot_popgen_figures import C, SVG as PopgenSVG, axes

OUT = Path(__file__).resolve().parents[1] / '03-GWAS与Post-GWAS/assets'
TEAL = C['teal']
BLUE = C['blue']
CORAL = C['coral']
INK = C['ink']
MUTED = C['muted']
GRID = C['grid']
TEAL_BG = '#E8F2F0'
BLUE_BG = '#EAF0F6'
CORAL_BG = '#F8EDE9'
NEUTRAL_BG = '#EFF3F5'
GOLD_BG = '#F6F0E3'
OCHRE = '#806022'


class SVG(PopgenSVG):
    def __init__(self, name, title, subtitle, panels):
        super().__init__(name + '.svg', title, subtitle, h=1040)
        for (x, letter), (heading, detail) in zip(((48, 'A'), (812, 'B')), panels):
            self.panel(x, 158, 740, 767, letter, heading, detail)
        self.root.find('desc').text = (
            f'{subtitle}。A：{panels[0][0]}。B：{panels[1][0]}。教学配图。'
        )

    def save(self):
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        path.write_bytes(ET.tostring(self.root, encoding='utf-8', xml_declaration=True))
        return path


def card(s, x, y, w, h, title, detail, fill=NEUTRAL_BG, color=INK):
    """Two lines of native text within a bordered card."""
    s.rect(x, y, w, h, fill, GRID, r=12)
    s.text(x+20, y+33, title, 22, color, weight=700)
    s.text(x+20, y+62, detail, 18, MUTED)


def note(s, x, y, title, detail, fill=CORAL_BG, color=CORAL):
    card(s, x, y, 664, 84, title, detail, fill, color)


def legend_line(s, x, y, label, color, dash=None):
    s.line(x, y-6, x+34, y-6, color, 3.5, dash=dash)
    s.text(x+46, y, label, 18, INK)


def rint():
    s = SVG('03-01-rint-and-trait-scale', '秩逆正态转换改变了效应量的尺度',
            'RINT 将原始值的排序映射到标准正态分位，再用转换后的表型进行关联检验',
            (('平均秩到正态分位', '4 个样本；并列值共享平均秩和正态分数'),
             ('直接转换与残差转换', '两条路线都在最终关联模型中纳入核心协变量')))
    values = [10, 20, 20, 40]
    ranks = [sum(other < v for other in values) + (values.count(v)+1)/2 for v in values]
    probs = [(r-.5)/len(values) for r in ranks]
    normal = NormalDist()
    scores = [normal.inv_cdf(p) for p in probs]

    # A discrete frequency plot shows the original samples at their exact x values.
    x, y0 = 250, 389
    s.text(88, 286, '原始表型频数', 18, MUTED)
    s.line(x, y0, 715, y0, MUTED)
    for v in sorted(set(values)):
        cx = x + (v-5)*12
        count = values.count(v)
        s.rect(cx-16, y0-38*count, 32, 38*count, BLUE, r=2)
        s.text(cx, y0-38*count-13, count, 17, BLUE, 'middle', 700)
        s.text(cx, y0+29, v, 18, MUTED, 'middle')
    s.text(87, 418, '原始值', 18, MUTED)

    rows = [('表型', [str(v) for v in values]),
            ('平均秩 r', [f'{r:g}' for r in ranks]),
            ('分位概率', [f'{p:.3f}' for p in probs])]
    for j, (label, entries) in enumerate(rows):
        y = 437 + j*39
        s.rect(85, y, 666, 35, (NEUTRAL_BG, BLUE_BG, TEAL_BG)[j], r=6)
        s.text(104, y+25, label, 18, MUTED)
        for k, entry in enumerate(entries):
            s.text(285+124*k, y+25, entry, 20, TEAL if j == 2 else INK, 'middle', 700)

    s.text(88, 595, 'z = Φ⁻¹((r − 0.5)/4)', 23, TEAL, weight=700)
    s.text(750, 595, '标准正态密度', 18, MUTED, 'end')
    xmap = lambda z: 418 + z*91
    ymap = lambda density: 744 - density*303
    s.line(xmap(-3.25), 744, xmap(3.25), 744, MUTED)
    s.poly([(xmap(i/20), ymap(normal.pdf(i/20))) for i in range(-65, 66)], TEAL, 3.5)
    s.text(xmap(0), 606, '2 个样本', 16, TEAL, 'middle')
    for z in sorted(set(scores)):
        x, y = xmap(z), ymap(normal.pdf(z))
        s.line(x, y+7, x, 744, BLUE, 1.5, dash='4 4')
        s.circle(x, y, 7, TEAL, 'white', 2)
        label = f'{z:+.3f}'.replace('-', '−') if z else '0'
        s.text(x, 779, label, 19, TEAL, 'middle', 700)
    note(s, 85, 816, 'RINT 效应量属于正态秩尺度', '不可乘原始 SD 还原为克或毫米。')

    for x, tag, fill, col, steps in (
        (850, 'D-INT', BLUE_BG, BLUE,
         (('原始表型 y', '保留原始观测'), ('直接做 RINT', '按原始表型的秩转换'),
          ('关联检验', '转换表型 ∼ 剂量 + C'))),
        (1192, 'I-INT', TEAL_BG, TEAL,
         (('先拟合零模型', '对协变量 C 回归，取残差'), ('对残差做 RINT', '按残差的秩转换'),
          ('关联检验', '转换残差 ∼ 剂量 + C'))),
    ):
        s.text(x, 295, tag, 27, col, weight=700)
        for j, (title, detail) in enumerate(steps):
            y = 318+j*133
            card(s, x, y, 322, 87, title, detail, fill, col)
            if j < len(steps)-1:
                s.line(x+161, y+96, x+161, y+122, MUTED, 2, arrow=True)
    note(s, 850, 700, 'OLS 残差 ≠ LMM 残差', 'LMM 的零模型通过 GRM 建模样本间的协方差。', BLUE_BG, BLUE)
    note(s, 850, 805, '残差 RINT 后仍需纳入 C', '排序转换后，残差与协变量未必仍然正交。', TEAL_BG, TEAL)
    s.model(dict(values=values, average_ranks=ranks, probabilities=probs, normal_scores=scores))
    s.foot('C 为核心协变量（如年龄、性别、PC）。需要克或毫米尺度的效应量时，应在原始尺度上重新估计。')
    return s.save()


def confounding():
    s = SVG('03-01-population-confounding-and-se', '群体混杂改变斜率，低频变异降低精度',
            '遗漏群体来源会移动效应估计；稀少的等位拷贝会抬高标准误',
            (('群体分层制造表观关联', '8 个样本；每个叠合点代表 2 个完全相同的观测'),
             ('低频等位基因的精度瓶颈', 'HWE 与同方差近似；n = 1,000，σₑ = 1')))
    groups = [([0, 0, 1, 1], [0]*4), ([1, 1, 2, 2], [4]*4)]
    doses = groups[0][0] + groups[1][0]
    phenotypes = groups[0][1] + groups[1][1]
    slope, intercept = linear_regression(doses, phenotypes)
    X, Y = axes(s, 150, 372, 556, 334, [0, 1, 2], [0, 1, 2, 3, 4], 2.22, 4.55,
                '效应等位基因剂量 g', '表型 y', xmin=-.22, ymin=-.55)
    legend_line(s, 90, 299, 'A 组 斜率 = 0', TEAL)
    legend_line(s, 303, 299, 'B 组 斜率 = 0', BLUE)
    legend_line(s, 514, 299, f'混合斜率 = {slope:+.1f}', CORAL, '9 6')
    s.line(X(-.17), Y(intercept-.17*slope), X(2.17), Y(intercept+2.17*slope), CORAL, 3.2, dash='9 6')
    for (g, ys), col in zip(groups, (TEAL, BLUE)):
        y = Y(ys[0])
        s.line(X(min(g)), y, X(max(g)), y, col, 4)
        for dose in sorted(set(g)):
            s.circle(X(dose), y, 11, col, 'white', 2)
            s.circle(X(dose), y, 5, 'none', 'white', 1.4)
    note(s, 85, 809, 'β（边际）= β + δ · Cov(g, z) / Var(g)',
         'z 为群体来源。纳入 z 后，本例位点的组内效应回到 0。', CORAL_BG, INK)

    def se(p):
        return 1/math.sqrt(2000*p*(1-p))

    x, y = axes(s, 913, 372, 567, 334, [.1, .2, .3, .4, .5],
                [0, .1, .2, .3], .5, .35, '次要等位基因频率 p', '斜率标准误 SE', xmin=0)
    s.text(850, 299, 'SE ≈ 1 / √[2000 p(1 − p)]', 23, TEAL, weight=700)
    s.text(1508, 299, '0.005 ≤ p ≤ 0.50', 18, MUTED, 'end')
    curve = [(i/1000, se(i/1000)) for i in range(5, 501)]
    s.poly([(x(p), y(v)) for p, v in curve], TEAL, 3.5)
    comparisons = [(p, se(p), .1/se(p)) for p in (.01, .5)]
    for p, error, _ in comparisons:
        s.line(x(p), y(error)+7, x(p), y(0), BLUE, 1.5, dash='4 4')
        s.circle(x(p), y(error), 7, TEAL, 'white', 2)
    s.text(x(.01)+31, y(se(.01))-11, 'p = 0.01', 19, TEAL, weight=700)
    s.text(x(.5)-15, y(se(.5))-20, 'p = 0.50', 19, TEAL, 'end', 700)
    for j, ((p, error, z), col, fill) in enumerate(zip(comparisons, (CORAL, BLUE), (CORAL_BG, BLUE_BG))):
        shown_z = f'{z:.3f}' if p == .01 else f'{z:.2f}'
        card(s, 850+j*338, 809, 326, 84, f'p = {p:.2f}     SE = {error:.4f}',
             f'同一效应 0.10，Z ≈ {shown_z}', fill, col)
    s.model(dict(groups=groups, slope=slope, intercept=intercept, n=1000, sigma_e=1,
                 se_curve_domain=[.005, .5], beta=.1, comparisons=comparisons))
    s.foot(f'例中 p = 0.01 的 SE 是 p = 0.50 的 {se(.01)/se(.5):.2f} 倍。低频精度近似取决于剂量方差和有效样本量。')
    return s.save()


def qq_simplem():
    s = SVG('03-01-qq-lambda-and-simplem', 'QQ 图诊断偏离，simpleM 估算检验阈值',
            '前者比较 P 值分布，后者按基因型相关结构估计有效检验数',
            (('读懂 QQ 曲线的起点与尾部', '三种形态为示意；实际曲线的偏离来源可并存'),
             ('按累计解释方差选取主成分', '4 个位点；simpleM 取达到总方差 99.5% 的最少成分数')))
    X, Y = axes(s, 152, 361, 551, 354, [0, 1, 2, 3, 4, 5], [0, 2, 4, 6, 8], 5, 8,
                '期望 −log₁₀(P)', '观测 −log₁₀(P)')
    legend_line(s, 86, 295, '理想校准', MUTED, '7 5')
    legend_line(s, 276, 295, '真实多基因', TEAL)
    legend_line(s, 511, 295, '未控群体分层', CORAL, '11 5 2 5')
    s.line(X(0), Y(0), X(5), Y(5), MUTED, 2, dash='7 5')
    q = [i/80 for i in range(401)]
    polygenic = [v+.07*v+2.20*(v/5)**7 for v in q]
    structure = [1.17*v+1.55*(1-math.exp(-1.8*v)) for v in q]
    s.poly([(X(v), Y(w)) for v, w in zip(q, polygenic)], TEAL, 3.5)
    s.poly([(X(v), Y(w)) for v, w in zip(q, structure)], CORAL, 3.5, stroke_dasharray='11 5 2 5')
    s.text(494, Y(3.2)+26, '理想 λGC ≈ 1.00', 18, MUTED)
    note(s, 85, 817, 'λGC 偏高也可来自真实多基因信号', '结合曲线形态与模型诊断，避免直接用 λGC 缩放统计量。', GOLD_BG, OCHRE)

    x, y = axes(s, 935, 361, 536, 354, [0, 1, 2, 3, 4], [0, 25, 50, 75, 100], 4.18, 110,
                '按特征值从大到小纳入的成分数', '累计解释方差（%）')
    scenarios = [([2, 2, 0, 0], BLUE), ([1, 1, 1, 1], TEAL)]
    legend_line(s, 850, 295, '相关  [2, 2, 0, 0]', BLUE)
    legend_line(s, 1176, 295, '独立  [1, 1, 1, 1]', TEAL, '8 5')
    s.line(x(0), y(99.5), x(4.18), y(99.5), C['gold'], 2, dash='3 5')
    s.text(x(0)+11, y(99.5)-11, '99.5% 门槛', 16, OCHRE)
    cases = []
    for j, (eigenvalues, color) in enumerate(scenarios):
        totals = [0]+[100*t/sum(eigenvalues) for t in accumulate(eigenvalues)]
        effective = next(k for k, explained in enumerate(totals) if explained >= 99.5)
        cases.append(dict(eigenvalues=eigenvalues, cumulative_pct=totals, effective=effective,
                          threshold=.05/effective))
        s.poly([(x(k), y(t)) for k, t in enumerate(totals)], color, 3.2,
               stroke_dasharray='8 5' if j else None)
    for case, (_, color) in zip(cases, scenarios):
        k = case['effective']
        s.circle(x(k), y(100), 7, color, 'white', 2)
    for j, case in enumerate(cases):
        card(s, 850+j*338, 817, 326, 84, f'Meff = {case["effective"]}',
             f'阈值 0.05 / Meff = {case["threshold"]:g}', (BLUE_BG, TEAL_BG)[j], scenarios[j][1])
    s.model(dict(qq_schematic=True, qq_calibrated_lambda=1, simplem_cutoff=.995, cases=cases))
    s.foot('λGC = 观测 χ²₁ 的中位数 / 0.4549364。物种、群体 LD 和标记密度会改变 Meff，阈值应据此估计，人类惯用值为 5 × 10⁻⁸。')
    return s.save()


def loco():
    s = SVG('03-02-lmm-loco-proximal-contamination', 'LOCO 释放被近端背景吸收的检验信息',
            '扫描第 c 条染色体时，背景 GRM 由其余染色体的标记构建',
            (('同一基因型方向上的信息量', '固定 σg² = σₑ² = 1，gᵀg = 100；g 与协变量正交'),
             ('按标记数加权重建背景 GRM', '同一批样本、相同的标记标准化与按位点平均方式')))
    s.text(85, 295, 'Info = gᵀV⁻¹g = 100 / (κ + 1)', 24, INK, weight=700)
    X, Y = axes(s, 270, 396, 445, 282, [0, 10, 20, 30, 40, 50], [], 55, 2,
                'Fisher 信息量（Info）', 'κ 为待检方向上的 GRM 特征值', ymin=0)
    comparisons = []
    for j, (name, kappa, col, fill) in enumerate((
            ('全基因组 GRM', 4, CORAL, CORAL_BG), ('LOCO 背景 GRM', 1, TEAL, TEAL_BG))):
        info = 100/(kappa+1)
        se = 1/math.sqrt(info)
        comparisons.append(dict(background=name, kappa=kappa, info=info, se=se))
        y = Y(1.58-j*.86)
        s.text(88, y-5, name, 20, col, weight=700)
        s.text(88, y+28, f'κ = {kappa}', 19, MUTED)
        s.rect(X(0), y-23, X(info)-X(0), 48, col, r=5)
        s.text(X(info)+13, y+6, f'{info:.1f}', 21, col, weight=700)
        card(s, 85+j*337, 774, 327, 84, f'SE = {se:.4f}',
             f'1 / √{info:g}', fill, col)
    s.text(85, 894, '本例 LOCO 的信息量为全基因组 GRM 的 2.5 倍。', 18, MUTED)

    s.text(850, 293, '待检 chr c', 19, CORAL, weight=700)
    s.text(1514, 293, '其余染色体', 19, TEAL, 'end', 700)
    left, width = 850, 664
    total, removed = 1000, 100
    retained = total-removed
    split = left+width*removed/total
    s.rect(left, 317, split-left, 39, CORAL, r=0)
    s.rect(split, 317, width-(split-left), 39, TEAL, r=0)
    s.text(left, 388, f'{removed} 个位点', 19, CORAL, weight=700)
    s.text(left+width, 388, f'{retained} 个位点', 19, TEAL, 'end', 700)
    s.text(850, 439, '总位点和减去 chr c 的位点和，再按剩余位点数取平均', 20, INK)
    s.rect(850, 467, 664, 149, TEAL_BG, GRID, r=12)
    s.text(1182, 520, 'M · K(all) − M(c) · K(c)', 28, TEAL, 'middle', 700)
    s.line(990, 536, 1374, 536, TEAL, 1.8)
    s.text(1182, 579, 'M − M(c)', 26, TEAL, 'middle', 700)
    s.text(961, 550, 'K(−c)  =', 27, TEAL, 'end', 700)
    s.text(1182, 661, f'({total} K(all) − {removed} K(c)) / {retained}', 25, TEAL, 'middle', 700)

    note(s, 850, 709, 'LOCO 留出第 c 条染色体的标记列',
         '所有分析样本的表型仍在模型内。', TEAL_BG, TEAL)
    note(s, 850, 811, '样本留一交叉验证（LOOCV）留出一行',
         '训练时留出该样本，用于评估泛化预测误差。', BLUE_BG, BLUE)
    s.model(dict(variances=[1, 1], genotype_norm_sq=100, comparisons=comparisons,
                 total_markers=total, removed_markers=removed, retained_markers=retained))
    s.foot('信息量是固定方差组分、且待测基因型与协变量正交的教学算例。重建公式假设 GRM 按同一方式对标记取平均。')
    return s.save()


def farmcpu_blink():
    s = SVG('03-02-farmcpu-and-blink', 'FarmCPU 与 BLINK 如何选择背景位点',
            '固定效应扫描与候选更新反复交替，BIC 在拟合改善和模型复杂度之间取舍',
            (('两种 pseudo-QTN 更新闭环', '背景位点回代固定模型，对剩余位点进行条件检验'),
             ('BIC 的拟合项、惩罚项与总分', 'n = 100；BIC = n ln(RSS/n) + k ln n，越小越好')))
    loops = [
        ('FarmCPU', BLUE, BLUE_BG, '物理分箱', '每箱挑选显著代表', '随机模型择优', '选出 pseudo-QTN'),
        ('BLINK', TEAL, TEAL_BG, '按实测 LD 去冗余', '按 |r| 阈值过滤候选', '固定效应 BIC 择优', '选出 pseudo-QTN'),
    ]
    for i, (name, col, fill, stage1, body1, stage2, body2) in enumerate(loops):
        y = 285+i*258
        s.text(85, y, name, 26, col, weight=700)
        for j, (title, detail) in enumerate((('固定效应扫描', '逐位点更新 P 值'), (stage1, body1), (stage2, body2))):
            x = 85+230*j
            card(s, x, y+25, 204, 83, title, detail, fill, col)
            if j < 2:
                s.line(x+208, y+66, x+225, y+66, MUTED, 1.8, arrow=True)
        s.path(f'M 647 {y+119} V {y+146} H 187 V {y+120}', col, 2,
               marker_end='url(#arrow)')
        s.text(417, y+183, '将更新后的背景位点带入下一轮扫描', 18, col, 'middle', 600)
    note(s, 85, 809, 'pseudo-QTN 是条件分析的统计代理', '候选位点的因果身份需要独立证据。', GOLD_BG, OCHRE)

    n = 100
    models = []
    for name, rss, k in zip('ABC', (100, 80, 79), (1, 2, 3)):
        fit = n*math.log(rss/n)
        penalty = k*math.log(n)
        models.append(dict(name=name, rss=rss, k=k, fit=fit, penalty=penalty, bic=fit+penalty))
    best = min(models, key=lambda model: model['bic'])
    X, Y = axes(s, 917, 362, 553, 307, [], [-20, -10, 0, 10], 3.55, 16,
                '', 'BIC 分值', xmin=.45, ymin=-26)
    s.rect(X(2)-83, 362, 166, 307, TEAL_BG, r=0, fill_opacity='.55')
    s.line(X(.45), Y(0), X(3.55), Y(0), MUTED, 1.8)
    for x, label, color in [(850, '拟合项', BLUE), (1038, '惩罚项', C['gold'])]:
        s.rect(x, 279, 23, 14, color, r=2)
        s.text(x+33, 293, label, 18)
    legend_line(s, 1228, 293, 'BIC 总分', INK)
    for i, m in enumerate(models, 1):
        for offset, key, color in [(-42, 'fit', BLUE), (9, 'penalty', C['gold'])]:
            v = m[key]
            if v:
                s.rect(X(i)+offset, min(Y(0), Y(v)), 33, abs(Y(v)-Y(0)), color, r=2)
            else:
                s.line(X(i)+offset, Y(0), X(i)+offset+33, Y(0), color, 3)
    s.poly([(X(i), Y(m['bic'])) for i, m in enumerate(models, 1)], INK, 3)
    for i, m in enumerate(models, 1):
        col = TEAL if m is best else INK
        cx, cy = X(i), Y(m['bic'])
        s.circle(cx, cy, 7, col, 'white', 2)
        # The same x positions also anchor the numerical summaries.
        s.text(cx, 706, f'模型 {m["name"]}', 21, col, 'middle', 700)
        s.text(cx, 738, f'RSS = {m["rss"]}   k = {m["k"]}', 16, MUTED, 'middle')
        bic = f'{m["bic"]:+.3f}'.replace('-', '−')
        s.text(cx, 776, bic, 24, col, 'middle', 700)
    note(s, 850, 809, '模型 B 得分最低：−13.104',
         '从 B 到 C：拟合项再降 1.258，惩罚项却增加 4.605。', TEAL_BG, TEAL)
    s.model(dict(n=n, models=models, minimum_bic_model=best['name']))
    s.foot('BIC 算例在同一组样本中比较三个候选模型。k 为公式中计入惩罚的参数数，模型 B 在这三者中最优。')
    return s.save()


def tool_landscape():
    s = SVG('03-02-gwas-tool-landscape-and-regenie', 'GWAS 引擎选型与 REGENIE 两步机制',
            '按样本规模、亲缘结构和性状类型选模型；两步回归复用分染色体的背景预测',
            (('规模 × 背景模型需求', '典型使用场景示意；工具可用范围取决于数据与计算资源'),
             ('分块拟合到逐位点关联', 'Step 1 拟合多基因背景，Step 2 在其条件下检验位点')))
    # Categorical lanes avoid implying hard sample-size cutoffs.
    x0, x1, x2 = 276, 495, 749
    s.text(x0+12, 303, '常见应用场景', 18, MUTED)
    s.text(x0+109, 348, '中小规模', 19, INK, 'middle', 700)
    s.text((x1+x2)/2, 348, '大规模至百万级', 19, INK, 'middle', 700)
    for i, (label, detail) in enumerate((
        ('固定效应', '无明显近亲'),
        ('稠密 LMM', '精细亲缘控制'),
        ('可扩展背景', '稀疏 GRM／回归'),
        ('二分类失衡', '侧重尾部校准'),
    )):
        y = 372+i*119
        s.rect(85, y, 664, 110, '#F1F5F7', r=9)
        s.text(103, y+46, label, 21, INK, weight=700)
        s.text(103, y+77, detail, 16, MUTED)
        s.line(x0-10, y+12, x0-10, y+98, GRID)
    card(s, x0, 383, 462, 87, 'PLINK2 --glm', '无明显近亲时的快速固定效应回归', BLUE_BG, BLUE)
    for y, label in [(502, 'GEMMA · 精确 LMM'), (548, 'GCTA --mlma-loco')]:
        s.rect(x0, y, 208, 40, BLUE_BG, GRID, r=9)
        s.text(x0+13, y+27, label, 18, BLUE, weight=700)
    card(s, x1, 621, 243, 86, 'fastGWA', '稀疏 GRM，大队列', TEAL_BG, TEAL)
    card(s, x1, 740, 243, 86, 'REGENIE / SAIGE', '可处理失衡二分类', TEAL_BG, TEAL)
    s.text(85, 890, 'REGENIE 也用于数量性状；适用范围随样本和模型设定变化。', 17, MUTED)

    s.text(850, 291, 'Step 1   多基因背景预测', 23, BLUE, weight=700)
    steps = (
        ('块内 L2 岭回归', '在质控后的代表标记块上生成低维预测量'),
        ('跨块全基因组回归', '数量性状用岭回归，二分类用 Logistic 岭回归'),
        ('输出留一染色体预测   ŷ(−c)（LOCO）', '汇总其他染色体的贡献，供扫描第 c 条染色体使用'),
    )
    for i, (title, detail) in enumerate(steps):
        y = 315+i*111
        card(s, 850, y, 664, 81, title, detail, BLUE_BG, BLUE)
        s.line(1182, y+85, 1182, y+105 if i < 2 else y+111, MUTED, 1.8, arrow=True)
    s.text(850, 690, 'Step 2   高密度或填充位点检验', 23, TEAL, weight=700)
    card(s, 850, 713, 664, 83, '加载第 c 条染色体对应的 LOCO 预测',
         '数量性状扣除背景预测，二分类作为线性预测量的偏移项', TEAL_BG, TEAL)
    note(s, 850, 815, '输出列 LOG10P = −log₁₀(P)', '绘制 Manhattan 图或 QQ 图时可直接使用。', TEAL_BG, TEAL)
    s.model(dict(scale_schematic=True, regenie_step1=list(steps), output_column='LOG10P',
                 log10p_sign=-1))
    s.foot('选型图展示常见场景，不设硬性样本数门槛。先对齐分析样本、预处理、协变量和效应等位基因，再比较引擎结果。')
    return s.save()


FIGURES = (rint, confounding, qq_simplem, loco, farmcpu_blink, tool_landscape)


def main():
    for draw in FIGURES:
        print(draw())


if __name__ == '__main__':
    main()
