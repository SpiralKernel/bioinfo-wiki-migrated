#!/usr/bin/env python3
"""Build and audit the six teaching SVGs for GWAS Wiki chapters 03 and 04.

Run with /usr/bin/python3 scripts/plot_gwas_g34.py (system cairo and PyGObject).
Rendered previews and the geometry report are written under /tmp.
"""
from fractions import Fraction
from itertools import accumulate
from pathlib import Path
import json
import math
import xml.etree.ElementTree as ET

from plot_popgen_figures import C, ROOT, SVG, axes

OUT = ROOT / '03-GWAS与Post-GWAS/assets'
PREVIEW = Path('/tmp/gwas34-review')
REPORT = Path('/tmp/audit_gwas34.json')
TEAL, BLUE, CORAL, GOLD, MUTED = (C[key] for key in ('teal', 'blue', 'coral', 'gold', 'muted'))
MINT, ICE, ROSE, SAND = '#E8F2F0', '#EAF0F6', '#F8EDE9', '#F6F0E3'


def card(s, x, y, w, h, rows, fill=MINT):
    """A shared callout with a headline and one or more inset text lines."""
    s.rect(x, y, w, h, fill, r=13)
    for i, (label, color) in enumerate(rows):
        s.text(x + 22, y + 36 + i * 32, label, 23 if i == 0 else 18,
               color, weight=700 if i == 0 else 400)


def pair(s, left, right):
    for x, letter, (title, sub) in zip((48, 812), 'AB', (left, right), strict=True):
        s.panel(x, 158, 740, s.h - 252, letter, title, sub)


def legend(s, x, y, label, color, dash=None):
    s.line(x, y - 7, x + 30, y - 7, color, 3.5, dash=dash)
    s.text(x + 43, y, label, 18, color)


def risk_after(p, odds_ratio):
    return odds_ratio * p / (1 - p + odds_ratio * p)


def binary_or_and_spa():
    s = SVG('03-03-binary-or-imbalance-and-spa.svg', '二分类 GWAS｜优势比与失衡校准',
            '相同 OR 可对应不同的风险变化；低频变异在极端病例失衡时需要可靠的尾部近似', 910)
    pair(s, ('相同 OR，不同概率变化', '每增加 1 份风险等位，优势（odds）翻倍'),
         ('极端病例失衡与 SPA', '低等位计数下，正态近似可能低估尾部 P 值'))
    def scale(p):
        return 114 + 606 * float(p)

    base = (Fraction(1, 10), Fraction(1, 2))
    changed = tuple(risk_after(p, 2) for p in base)
    s.text(87, 286, '患病概率 p', 18, MUTED)
    s.text(749, 286, 'OR = 2', 22, TEAL, 'end', 700)
    s.line(scale(0), 318, scale(1), 318, MUTED)
    for i in range(6):
        p = i / 5
        s.line(scale(p), 318, scale(p), 325, MUTED)
        s.text(scale(p), 352, f'{p:.1f}', 17, MUTED, 'middle')
    for i, (p0, p1) in enumerate(zip(base, changed, strict=True)):
        y = 400 + i * 100
        s.line(scale(0), y, scale(1), y)
        s.line(scale(p0), y, scale(p1), y, TEAL, 4)
        s.circle(scale(p0), y, 7, 'white', TEAL, 3)
        s.circle(scale(p1), y, 7, TEAL)
        s.text(114, y + 38, f'p₀ = {float(p0):.2f}  →  p₁ = {float(p1):.4f}', 22)
        s.text(720, y + 38, f'RR = {float(p1 / p0):.2f}', 22, TEAL, 'end', 700)
    strata = (Fraction(1, 10), Fraction(4, 5))
    pooled0 = sum(strata) / 2
    pooled1 = sum(risk_after(p, 2) for p in strata) / 2
    pooled_or = pooled1 * (1 - pooled0) / ((1 - pooled1) * pooled0)
    card(s, 85, 625, 666, 150, [
        (f'非可折叠性｜合并 OR ≈ {float(pooled_or):.3f}', TEAL),
        ('两等权层无混杂，层内 OR 均为 2，基线为 0.10 和 0.80', MUTED),
        (f'合并后风险从 {float(pooled0):.2f} 升至 {float(pooled1):.4f}', MUTED),
    ])
    cases, controls = 100, 100_000
    neff = Fraction(4 * cases * controls, cases + controls)
    card(s, 850, 265, 664, 93, [
        (f'{cases:,} 病例  /  {controls:,} 对照', BLUE),
        (f'N_eff = 4 × {cases:,} × {controls:,} / {cases + controls:,} ≈ {float(neff):.1f}', MUTED),
    ], ICE)
    legend(s, 907, 399, '正态近似', CORAL)
    legend(s, 1101, 399, 'SPA 鞍点近似', TEAL)
    legend(s, 1328, 399, '校准线', MUTED, '5 5')
    xx, yy = axes(s, 920, 460, 543, 248, [0, 2, 4, 6], [0, 2, 4, 6, 8], 6, 8.5,
                  '期望 −log₁₀(P)', '观测 −log₁₀(P) · QQ 示意')
    expected = [i / 10 for i in range(61)]
    normal = [v + 2.1 * (v / 6) ** 2.65 for v in expected]
    spa = [v - .08 * (v / 6) ** 2 for v in expected]
    s.poly([(xx(v), yy(v)) for v in (0, 6)], MUTED, 2.5, stroke_dasharray='6 6')
    s.poly([(xx(x), yy(y)) for x, y in zip(expected, spa, strict=True)], TEAL, 3)
    s.poly([(xx(x), yy(y)) for x, y in zip(expected, normal, strict=True)], CORAL, 4)
    s.model(dict(odds_ratio=2, baseline=list(map(float, base)), risks=list(map(float, changed)),
                 risk_ratios=[float(b / a) for a, b in zip(base, changed, strict=True)],
                 strata_baselines=list(map(float, strata)), pooled_risks=[float(pooled0), float(pooled1)],
                 pooled_or=float(pooled_or), cases=cases, controls=controls, neff=float(neff),
                 qq=dict(schematic=True, expected=expected, normal=normal, spa=spa)))
    s.foot('RR = p₁/p₀。QQ 曲线仅示意：SPA 用累积生成函数近似零分布尾部。')
    return s


def burden_skat():
    s = SVG('03-03-burden-skat-and-skato.svg', '稀有变异集合检验｜何时相加，何时先平方',
            '同一个基因的两枚变异可以朝相反方向改变风险；SKAT-O 在两种统计量之间搜索', 900)
    pair(s, ('两个反向得分如何聚合', '零模型得分 U₁、U₂，两个变异权重均为 1'),
         ('SKAT-O｜用 ρ 连接两个端点', '对比两组等幅得分：同向 (+2, +2) 与反向 (+2, −2)'))
    scores = (2, -2)
    burden = sum(scores)
    skat = sum(score ** 2 for score in scores)
    q_burden = burden ** 2
    same_direction = (2, 2)
    same_burden = sum(same_direction) ** 2
    s.text(88, 292, '带符号的位点得分 U', 20, weight=700)
    s.line(130, 368, 700, 368, MUTED)
    for tick in range(-2, 3):
        x = 415 + 125 * tick
        s.line(x, 358, x, 378, MUTED)
        s.text(x, 407, f'{tick:+d}'.replace('-', '−') if tick else '0', 18, MUTED, 'middle')
    for label, score, color in [('U₂  保护方向', scores[1], BLUE), ('U₁  风险方向', scores[0], CORAL)]:
        x = 415 + 125 * score
        s.circle(x, 368, 9, color, 'white', 2)
        s.text(x, 341, label, 19, color, 'middle', 700)
    s.line(88, 443, 748, 443)
    s.text(88, 479, '检验统计量（同一长度刻度）', 20, weight=700)
    for y, label, value, color in [(543, 'Burden', q_burden, BLUE), (635, 'SKAT', skat, TEAL)]:
        s.text(90, y, label, 21, color, weight=700)
        s.line(232, y - 8, 652, y - 8, C['grid'], 2)
        if value:
            s.rect(232, y - 23, 420 * value / skat, 30, color, r=5)
        else:
            s.circle(232, y - 8, 6, color)
        s.text(692, y, str(value), 26, color, weight=700)
    card(s, 85, 685, 666, 89, [
        ('负荷总分 U₁ + U₂ = +2 − 2 = 0', BLUE),
        ('平方后仍为 0；SKAT 保留两项平方和 2² + (−2)² = 8', MUTED),
    ], ICE)
    xx, yy = axes(s, 928, 362, 532, 285, [0, .25, .5, .75, 1], [0, 4, 8, 12, 16],
                  1, 17, '混合权重 ρ', 'Qρ（统计量）')
    legend(s, 928, 295, '反向得分', BLUE, '7 5')
    legend(s, 1168, 295, '同向得分', TEAL)
    for endpoint, color, dash in [(q_burden, BLUE, '7 5'), (same_burden, TEAL, None)]:
        s.poly([(xx(0), yy(skat)), (xx(1), yy(endpoint))], color, 4, stroke_dasharray=dash)
        s.circle(xx(1), yy(endpoint), 6, color, 'white', 2)
    s.circle(xx(0), yy(skat), 6, MUTED, 'white', 2)
    s.text(905, 752, 'ρ = 0  SKAT', 19, BLUE, weight=700)
    s.text(1490, 752, 'ρ = 1  Burden', 19, TEAL, 'end', 700)
    s.model(dict(scores=scores, signed_burden=burden, q_burden=q_burden, q_skat=skat,
                 same_direction_scores=same_direction, opposite_endpoints=[skat, q_burden],
                 same_endpoints=[skat, same_burden]))
    s.foot('Qρ = (1 − ρ) Q_SKAT + ρ Q_Burden，其中 Q_Burden 是得分和的平方。SKAT-O 比较各 ρ 的 P 值，再校准搜索所得最小 P 值。')
    return s


def harmonization():
    s = SVG('03-03-harmonization-and-palindrome-traps.svg', '跨队列汇总｜统一效应等位再合并',
            '普通位点可同步重编码效应与频率；回文位点还需要能辨别链方向的证据', 900)
    pair(s, ('非回文 A/G｜翻转队列 2', '共同基准选 A 为效应等位（EA），G 为另一等位（OA）'),
         ('回文 A/T 与 C/G｜频率何时失去辨别力', 'A/T 的互补写作 T/A，与同链互换后字母相同；C/G 同理'))
    c1 = ('A', 'G', Fraction(1, 5), Fraction(3, 10))
    c2 = ('G', 'A', -c1[2], 1 - c1[3])
    aligned = (c2[1], c2[0], -c2[2], 1 - c2[3])
    columns = (336, 419, 550, 683)
    for x, label in zip(columns, ('EA', 'OA', 'BETA', 'EAF'), strict=True):
        s.text(x, 298, label, 18, MUTED, 'middle', 700)
    for y, label, row, color, fill in [(317, '队列 1', c1, TEAL, MINT),
                                       (391, '队列 2（原始）', c2, CORAL, ROSE),
                                       (578, '队列 2（对齐）', aligned, TEAL, MINT)]:
        s.rect(85, y, 666, 60, fill, r=10)
        s.text(107, y + 38, label, 22, color, weight=700)
        labels = (*row[:2], f'{float(row[2]):+.2f}'.replace('-', '−'), f'{float(row[3]):.2f}')
        for x, value in zip(columns, labels, strict=True):
            s.text(x, y + 39, value, 23, color, 'middle', 700)
    s.line(418, 459, 418, 481, MUTED, 2, arrow=True)
    for x, label in [(207, 'EA ↔ OA'), (418, 'BETA → −BETA'), (627, 'EAF → 1 − EAF')]:
        s.text(x, 520, label, 22, BLUE, 'middle', 700)
    s.line(418, 537, 418, 565, MUTED, 2, arrow=True)
    card(s, 85, 675, 666, 91, [
        ('先核对参考基因组版本与 REF/ALT', BLUE),
        ('Indel 左对齐、标准化后，再按 CHR:POS:REF:ALT 匹配', MUTED),
    ], ICE)
    x0, span = 887, 592

    def x_at(p):
        return x0 + span * p

    lo, hi = .42, .58
    s.text(850, 296, '示例 EAF 窗口', 20, weight=700)
    s.rect(x_at(lo), 319, span * (hi - lo), 62, '#E3E8EB', r=5)
    s.rect(x_at(lo), 416, span * (hi - lo), 103, '#E3E8EB', r=5)
    s.line(x0, 365, x0 + span, 365, MUTED)
    for p, label in [(0, '0'), (lo, '0.42'), (hi, '0.58'), (1, '1')]:
        s.line(x_at(p), 365, x_at(p), 374, MUTED)
        s.text(x_at(p), 401, label, 17, MUTED, 'middle')
    for y, p, q, color in [(451, .20, .80, TEAL), (501, .49, .51, CORAL)]:
        s.line(x0, y, x0 + span, y)
        for f in (p, q):
            s.circle(x_at(f), y, 5, color)
        if p == .20:
            s.text(x_at(p), y - 13, '0.20', 18, color, 'middle', 700)
            s.text(x_at(q), y - 13, '0.80', 18, color, 'middle', 700)
        else:
            s.text(x_at(lo) - 13, y - 10, '0.49', 18, color, 'end', 700)
            s.text(x_at(hi) + 13, y - 10, '0.51', 18, color, weight=700)
    card(s, 850, 548, 664, 94, [
        ('频率明显偏离 0.5', TEAL),
        ('祖源匹配且频率可比时，可用 EAF 辅助确定方向', MUTED),
    ])
    card(s, 850, 656, 664, 110, [
        ('0.42 < EAF < 0.58｜示例灰区', CORAL),
        ('近半频率难以区分两种解释；缺乏可靠链证据时剔除', MUTED),
    ], ROSE)
    s.model(dict(cohort_1=[*c1[:2], *map(float, c1[2:])],
                 cohort_2=[*c2[:2], *map(float, c2[2:])],
                 aligned=[*aligned[:2], *map(float, aligned[2:])],
                 palindrome_pairs=['A/T', 'C/G'], ambiguous_interval=[lo, hi],
                 frequency_pairs=[[.20, .80], [.49, .51]]))
    s.foot('交换效应等位时 OR 取倒数，SE 与双侧 P 值保持原值。灰区为示例规则，链证据优先。')
    return s


def marginal_joint_abf():
    s = SVG('03-04-marginal-vs-joint-and-abf.svg', '精细定位入门｜拆解代理信号与分配后验概率',
            'COJO 用有符号 LD 拆解边际效应；单信号 ABF 在候选位点之间分配后验概率', 940)
    pair(s, ('边际 GWAS → COJO 联合效应', '两位点均已标准化，参考 LD 与 GWAS 一致'),
         ('Wakefield ABF → 95% 可信集合', '区间恰有 1 个因果位点，四个候选的先验相同'))
    r = Fraction(4, 5)
    ld = ((1, r), (r, 1))
    true_joint = (1, 0)
    marginal = tuple(sum(a * b for a, b in zip(row, true_joint, strict=True)) for row in ld)
    determinant = 1 - r * r
    joint = tuple((marginal[i] - r * marginal[1 - i]) / determinant for i in range(2))
    legend(s, 142, 292, '边际效应', BLUE)
    legend(s, 390, 292, '联合效应', TEAL)
    xx, yy = axes(s, 145, 365, 557, 224, [], [0, .5, 1], 2.6, 1.2,
                  '标准化位点', '效应估计 b', xmin=.4)
    for i, (b_m, b_j) in enumerate(zip(marginal, joint, strict=True), 1):
        s.text(xx(i), 620, f'位点 {i}', 18, MUTED, 'middle')
        for b, dx, color in [(b_m, -42, BLUE), (b_j, 42, TEAL)]:
            x = xx(i) + dx
            if b:
                s.rect(x - 27, yy(b), 54, yy(0) - yy(b), color, r=4)
            else:
                s.circle(x, yy(0), 6, color, 'white', 2)
            s.text(x, yy(b) - 15, f'{float(b):.2f}', 19, color, 'middle', 700)
    s.text(87, 698, 'R = [[1, 0.80], [0.80, 1]]；b_joint = R⁻¹ b_marginal', 22, BLUE, weight=700)
    card(s, 85, 729, 666, 86, [
        ('r → 1 时，联合估计对误差更敏感', CORAL),
        (f'det(R) = 1 − r²，本例为 {float(determinant):.2f}；接近 0 时求逆不稳定', MUTED),
    ], ROSE)

    bfs = (50, 30, 15, 5)
    post = tuple(Fraction(bf, sum(bfs)) for bf in bfs)
    cum = tuple(accumulate(post))
    cs = 'ABCD'[:next(i for i, p in enumerate(cum, 1) if p >= Fraction(95, 100))]
    legend(s, 929, 292, '单点后验概率', TEAL)
    legend(s, 1219, 292, '累计后验概率', BLUE)
    xx, yy = axes(s, 924, 365, 543, 251, [], [0, .25, .50, .75, 1], 4, 1.10,
                  '候选位点 · 按 ABF 降序', '后验概率')
    s.line(xx(0), yy(.95), xx(4), yy(.95), GOLD, 1.8, dash='5 5')
    step = [(xx(0), yy(0))]
    for i, (letter, bf, p, total) in enumerate(zip('ABCD', bfs, post, cum, strict=True)):
        x = xx(i + .5)
        color = TEAL if letter in cs else '#A6B4BE'
        s.rect(x - 31, yy(p), 62, yy(0) - yy(p), color, r=4)
        s.text(x, yy(p) - 8, f'{float(p):.2f}', 19, TEAL if letter in cs else MUTED, 'middle', 700)
        s.text(x, 643, letter, 21, TEAL if letter in cs else MUTED, 'middle', 700)
        s.text(x, 710, f'BF = {bf}', 17, MUTED, 'middle')
        step.extend([(xx(i + 1), step[-1][1]), (xx(i + 1), yy(total))])
    s.poly(step, BLUE, 3.5)
    for i, total in enumerate(cum, 1):
        s.circle(xx(i), yy(total), 5.5, BLUE, 'white', 1.5)
    s.text(xx(3) - 12, yy(cum[2]) - 14, '0.95', 20, BLUE, 'end', 700)
    card(s, 850, 729, 664, 86, [
        ('95% CS = {A, B, C}', TEAL),
        ('三个位点的后验概率加起来恰为 0.95；单点概率见柱形', MUTED),
    ])
    s.model(dict(r=float(r), true_joint=list(true_joint), marginal=list(map(float, marginal)),
                 joint=list(map(float, joint)), determinant=float(determinant), bfs=bfs,
                 posterior=list(map(float, post)), cumulative=list(map(float, cum)), credible_set=list(cs)))
    s.foot('单信号等先验示例中，PIP = BF / ΣBF。累计线在每个候选格的右边界纳入该位点。')
    return s


def susie_iterations():
    s = SVG('03-04-susie-iterative-single-effects.svg', 'SuSiE｜反复更新单效应，再合成位点 PIP',
            '总效应 b 是多个单效应向量之和；IBSS 每次用扣除其余分量后的残差更新一个分量', 1000)
    s.panel(48, 158, 1504, 441, 'A', '从重叠峰到分量可信集合', '示意：横轴为同一基因组区间，竖条表示分量纳入概率')
    component1 = [.005, .01, .015, .55, .4, .01, .005, .002, .001, .001, .001]
    component2 = [.005, .005, .005, .005, .005, .005, .25, .45, .26, .005, .005]
    uninformative = [1 / 11] * 11
    purity = (.82, .71, .12)  # Illustrative minimum absolute LD within each CS.
    stages = [
        ('原始区间', '两个信号部分重叠', BLUE, ICE),
        ('更新分量 L₁', 'CS1：2 个候选位点', TEAL, MINT),
        ('更新分量 L₂', 'CS2：3 个候选位点', BLUE, ICE),
        ('多余分量', '概率分散，低纯度集合过滤', GOLD, SAND),
    ]
    for i, (title, sub, color, fill) in enumerate(stages):
        x = 80 + i * 370
        s.rect(x, 264, 330, 251, fill, r=13)
        s.text(x + 18, 302, title, 22, color, weight=700)
        s.text(x + 18, 335, sub, 17, MUTED)
        if i == 0:
            for peak, amplitude, col in [(88, 92, TEAL), (193, 81, BLUE)]:
                pts = [(x + 23 + j, 475 - amplitude * math.exp(-((j - peak) / 39) ** 2 / 2))
                       for j in range(285)]
                s.poly(pts, col, 2.8, stroke_dasharray='5 5', opacity='.67')
            pts = [(x + 23 + j, 475 - 92 * math.exp(-((j - 88) / 39) ** 2 / 2)
                    - 81 * math.exp(-((j - 193) / 39) ** 2 / 2)) for j in range(285)]
            s.poly(pts, C['ink'], 3)
            s.text(x + 26, 502, '边际关联强度 · 示意', 15, MUTED)
        else:
            values = (component1, component2, uninformative)[i - 1]
            in_cs = ({3, 4}, {6, 7, 8}, set())[i - 1]
            for j, p in enumerate(values):
                pos = x + 36 + 25.7 * j
                if j in in_cs:
                    s.rect(pos - 11, 359, 22, 128, 'white', r=5)
                s.rect(pos - 5, 475 - 203 * p, 10, 203 * p, color, r=2)
            s.text(x + 26, 502, f'示例纯度  {purity[i - 1]:.2f}', 15, MUTED)
        s.line(x + 23, 475, x + 307, 475, MUTED, 1.4)
        if i < 3:
            s.line(x + 335, 415, x + 363, 415, MUTED, 2, arrow=True)
    s.text(83, 551, '更新 L₂ 时先扣除 L₁ 当前贡献；随后返回更新 L₁，往复迭代至收敛。', 20, weight=700)
    s.text(83, 578, '集合纯度 = 集合内最小成对 |r|；示例过滤规则为纯度 < 0.5。', 17, MUTED)

    s.panel(48, 625, 1504, 282, 'B', '从分量概率 α 到位点纳入概率 PIP',
            'PIP 是至少一次选中该位点的后验概率')
    alpha = (Fraction(4, 5), Fraction(3, 10))
    pip = 1 - math.prod(1 - a for a in alpha)
    card(s, 82, 727, 691, 144, [
        (f'位点 j｜PIPⱼ = {float(pip):.2f}', TEAL),
        (f'L = 2，α₁ⱼ = {float(alpha[0]):.2f}，α₂ⱼ = {float(alpha[1]):.2f}', MUTED),
        ('PIPⱼ = 1 − ∏ℓ (1 − αℓⱼ) = 1 − (0.20)(0.70)', MUTED),
    ])
    model_sizes = (1, 1, 2)
    model_weights = (Fraction(2, 5), Fraction(1, 5), Fraction(2, 5))
    expected_count = sum(n * p for n, p in zip(model_sizes, model_weights, strict=True))
    card(s, 800, 727, 715, 144, [
        ('跨位点求和｜ΣPIP = 预期因果位点数', BLUE),
        ('恰有 1 个因果位点时，ΣPIP = 1', MUTED),
        (f'多信号另例：0.40 × 1 + 0.20 × 1 + 0.40 × 2 = {float(expected_count):.2f}', MUTED),
    ], ICE)
    s.model(dict(schematic=True, component_probabilities=[component1, component2, uninformative],
                 credible_indices=[[3, 4], [6, 7, 8]], illustrative_purity=purity, purity_cutoff=.5,
                 alpha=list(map(float, alpha)), pip=float(pip), model_sizes=model_sizes,
                 model_probabilities=list(map(float, model_weights)), expected_count=float(expected_count)))
    s.foot('区间图为分量示意。位点 j 的 PIP 与右侧预期因果数是两个独立算例。')
    return s


def susie_rss_diagnostic():
    s = SVG('03-04-susie-rss-ld-mismatch-diagnostic.svg', 'SuSiE-RSS｜LD 失配如何产生虚假高 PIP',
            '先检验观测 Z 与参考 LD 的一致性；在失配输入上，高后验概率也可能来自错误模型', 920)
    pair(s, ('kriging_rss｜条件预测与观察对比', '由其他位点的 Z 与参考 LD 预测当前位点；散点为示意'),
         ('强正 LD 与相反 Z｜反向效应可相互抵消', '假设两位点都是代理，参考相关 r = +0.95'))
    xx, yy = axes(s, 160, 345, 527, 322, [-6, -3, 0, 3, 6], [-6, -3, 0, 3, 6], 6.5, 6.5,
                  '期望条件 Z', '观测 Z', xmin=-6.5, ymin=-6.5)
    for x, color, label in [(150, TEAL, '接近对角线'), (432, CORAL, '条件残差较大')]:
        s.circle(x, 274, 6, color)
        s.text(x + 16, 281, label, 18, color)
    s.poly([(xx(v), yy(v)) for v in (-6.5, 6.5)], MUTED, 2, stroke_dasharray='6 5')
    matched = [(i * .29, i * .29 + .29 * math.sin(i * 2.33)) for i in range(-19, 20)]
    outliers = [(-5.2, 4.9), (-3.1, 2.8), (3.7, -3.4), (5.4, -5.0)]
    for i, (x, y) in enumerate(matched):
        s.circle(xx(x), yy(y), 4.6, TEAL if i % 2 else BLUE)
    for x, y in outliers:
        s.circle(xx(x), yy(y), 7.5, CORAL, 'white', 1.7)
    s.text(86, 776, 'estimate_s_rss：s ≈ 0 与整体一致相容', 19, TEAL, weight=700)
    s.text(86, 805, '例如 s > 0.1 时排查整体失配；离群点也须单独核查', 18, MUTED)
    card(s, 850, 268, 664, 94, [
        ('观测 Z = (+6, −6)ᵀ', BLUE),
        ('强正 LD 下，仅一个效应通常会让两个边际 Z 同向', MUTED),
    ], ICE)
    s.line(1182, 373, 1182, 400, MUTED, 2, arrow=True)
    r = Fraction(19, 20)
    observed = (6, -6)
    fitted = tuple((observed[i] - r * observed[1 - i]) / (1 - r * r) for i in range(2))
    card(s, 850, 416, 664, 96, [
        ('按参考 R 拆解：R θ = Z', CORAL),
        (f'θ = R⁻¹ Z = ({int(fitted[0]):+d}, {int(fitted[1]):+d})ᵀ'.replace('-', '−')
         + '，两分量在边际上抵消', MUTED),
    ], ROSE)
    zero, by = 1182, 589
    s.line(902, by, 1462, by, C['grid'], 1.5)
    for v, label, color in [(fitted[1], '位点 2 · 负向', BLUE), (fitted[0], '位点 1 · 正向', CORAL)]:
        end = zero + float(v) * 1.95
        s.line(zero, by, end, by, color, 14)
        s.text((zero + end) / 2, by - 20, label, 19, color, 'middle', 700)
        s.text((zero + end) / 2, by + 43, 'PIP > 0.99', 22, CORAL, 'middle', 700)
    s.circle(zero, by, 5.5, 'white', MUTED, 2)
    card(s, 850, 675, 664, 126, [
        ('虚假高 PIP 对｜可能出现的失配结果', CORAL),
        ('上方 PIP 为情景示意；θ 是代数解，使用 Z 的尺度', MUTED),
        ('核对效应等位与有符号 LD，优先使用样本内 LD 重拟合', MUTED),
    ], ROSE)
    s.model(dict(schematic=True, reference_r=float(r), observed_z=observed,
                 algebra_theta=list(map(float, fitted)), matched=matched, outliers=outliers,
                 example_s_flag=.1, illustrative_pip_lower_bound=.99))
    s.foot('离群点可能来自等位方向错配或跨祖源 LD 差异；全局 s 与逐位点诊断应结合解读。')
    return s


FIGURES = (binary_or_and_spa, burden_skat, harmonization, marginal_joint_abf,
           susie_iterations, susie_rss_diagnostic)


def audit(paths):
    """Run the unchanged PopGen renderer and geometry audit on this SVG batch."""
    import validate_popgen_figures as validator

    PREVIEW.mkdir(parents=True, exist_ok=True)
    validator.PREVIEW = PREVIEW
    checks = [validator.audit_svg(path, ET.parse(path).getroot()) for path in paths]
    issue_keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    summary = {key: sum(len(check[key]) for check in checks) for key in issue_keys}
    summary['xml_valid_count'] = sum(check['xml_valid'] for check in checks)
    validator.write_json(REPORT, dict(renderer='librsvg / Pango', summary=summary, checks=checks))
    for check in checks:
        print(f"{check['file']}  {check['width']:.0f}×{check['height']:.0f}  "
              + ', '.join(f'{key}={len(check[key])}' for key in issue_keys))
    if any(summary[key] for key in issue_keys):
        raise SystemExit(f'SVG geometry check failed. See {REPORT}')


def main():
    paths = []
    for build in FIGURES:
        figure = build()
        path = OUT / figure.name
        ET.indent(figure.root, space='  ')
        ET.ElementTree(figure.root).write(path, encoding='utf-8', xml_declaration=True)
        paths.append(path)
    audit(paths)


if __name__ == '__main__':
    main()
