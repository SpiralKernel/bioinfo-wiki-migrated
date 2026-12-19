#!/usr/bin/env python3
"""Build the six quantitative genetics teaching SVGs for chapters 01–02."""
from argparse import ArgumentParser
from fractions import Fraction
import json
import math
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

from plot_omics_g12 import C, ROOT, SVG as OmicsSVG, axes, card, center, key, pair, table

OUT = ROOT / '05-基因组预测与数量遗传/assets'
TEAL, BLUE, CORAL, GOLD = (C[key] for key in ('teal', 'blue', 'coral', 'gold'))
INK, MUTED, GRID = (C[key] for key in ('ink', 'muted', 'grid'))
MINT, SKY, ROSE, SAND = '#E8F3F0', '#EBF1F7', '#F7ECE8', '#F6F0E3'

IDS = (1, 2, 3, 4)
PARENTS = ((0, 0), (0, 0), (1, 2), (1, 3))
PHENOTYPES = (10, 12, 22, None)
RECORDED = tuple(int(value is not None) for value in PHENOTYPES)
A = ((1, 0, .5, .75), (0, 1, .5, .25), (.5, .5, 1, .75), (.75, .25, .75, 1.25))
A_INV = ((2, .5, -.5, -1), (.5, 1.5, -1, 0), (-.5, -1, 2.5, -1), (-1, 0, -1, 2))
INBREEDING = tuple(row[index] - 1 for index, row in enumerate(A))
SIGMA_A2, SIGMA_E2 = 1, 3
LAMBDA = SIGMA_E2 / SIGMA_A2
EBV = (-.250, .250, 1.100, .425)


class SVG(OmicsSVG):
    def save(self):
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def span(s, start, end, y, label, color):
    s.line(start, y, end, y, color, 2)
    for edge in (start, end):
        s.line(edge, y - 5, edge, y + 5, color, 2)
    s.text(start, y + 30, label, 19, color, weight=700)


def matrix(s, x, y, size, values, *, highlight=(), accent=(), fmt=lambda value: f'{value:g}'):
    for index, label in enumerate(IDS):
        center(s, x + (index + .5)*size, y - 12, label, 16, MUTED)
        s.text(x - 10, y + (index + .5)*size + 6, label, 16, MUTED, 'end')
    for row_idx, row in enumerate(values):
        for col_idx, value in enumerate(row):
            cell = (row_idx+1, col_idx+1)
            strong = cell in highlight or cell in accent
            fill = SAND if cell in accent else MINT if cell in highlight else (
                SKY if value > 0 else ROSE if value < 0 else '#F2F6F7')
            text_color = GOLD if cell in accent else TEAL if cell in highlight else (
                BLUE if value > 0 else CORAL if value < 0 else MUTED)
            left, top = x + col_idx*size, y + row_idx*size
            s.rect(left + 1, top + 1, size - 2, size - 2, fill,
                   text_color if strong else None, r=4)
            center(s, left + size/2, top + size/2 + 7, fmt(value), 20, text_color, 700 if strong else 400)


def breeding_value():
    s = SVG('05-01-breeding-value-and-fisher-alpha.svg', 'Fisher 平均效应：从基因型值到育种值',
            '同一位点有部分显性；平均效应是给定群体频率下，每增加一个 A 等位基因的线性效应。', 925)
    pair(s, 665, ('基因剂量与加权拟合', 'HWE：p = 0.4，q = 0.6；圆点面积与基因型频率成正比'),
         ('方差拆分与跨代传递', '单基因座算例：V_G = V_A + V_D'))
    genotypes, dosage = ('aa', 'Aa', 'AA'), (0, 1, 2)
    freq, genotype_values = (.36, .48, .16), (0, 1.5, 2)
    mean, alpha = 1.04, 1.10
    fit, breeding, dominance = (.16, 1.26, 2.36), (-.88, .22, 1.32), (-.16, .24, -.36)
    deviations = (-1.04, .46, .96)
    vg, va, vd = .6384, .5808, .0576
    va_percent, vd_percent = round(100 * va / vg, 2), round(100 * vd / vg, 2)
    xval, yval = axes(s, 146, 303, 545, 229, dosage, (0, .5, 1, 1.5, 2, 2.5),
                      2.2, 2.65, 'A 等位基因拷贝数 x', '基因型值 G', xmin=-.2, ymin=-.2)
    s.line(146, yval(mean), 691, yval(mean), MUTED, 1.5, dash='5 5')
    s.line(xval(0), yval(fit[0]), xval(2), yval(fit[2]), TEAL, 3)
    for copies, probability, observed, expected in zip(dosage, freq, genotype_values, fit):
        px = xval(copies)
        s.line(px, yval(observed), px, yval(expected), CORAL, 2)
        s.circle(px, yval(expected), 4, '#FFFFFF', TEAL)
        s.circle(px, yval(observed), 9 * math.sqrt(probability / max(freq)), BLUE, '#FFFFFF')
    key(s, 423, 280, '拟合斜率 α = 1.10', TEAL)
    s.text(158, yval(mean) - 11, 'μ = 1.04', 17, MUTED)
    table(s, (83, 176, 270, 360, 459, 558, 656, 752), 620, 42,
          ('基因型', '频率', 'G', 'G − μ', '拟合值', 'A', 'D'),
          [(gt, f'{weight:.2f}', f'{value:.1f}', f'{dev:+.2f}', f'{expected:.2f}', f'{add:+.2f}', f'{dom:+.2f}')
           for gt, weight, value, dev, expected, add, dom in zip(genotypes, freq, genotype_values,
                                                                deviations, fit, breeding, dominance)], highlights=(1,))

    s.text(845, 295, '总遗传方差 V_G = 0.6384', 21, INK, weight=700)
    width = 299
    s.rect(845, 323, width*va/vg, 45, TEAL, r=0)
    s.rect(845 + width*va/vg, 323, width*vd/vg, 45, CORAL, r=0)
    key(s, 845, 410, f'V_A = {va:.4f}（{va_percent:.2f}%）', TEAL)
    key(s, 845, 452, f'V_D = {vd:.4f}（{vd_percent:.2f}%）', CORAL)
    s.text(845, 508, 'V_A = 2pqα²', 19, INK)
    s.text(845, 542, 'V_D = (2pqd)²', 19, INK)
    card(s, 1166, 271, 352, 113, SKY, '杂合亲代 Aa', ('减数分裂：每个配子只带 A 或 a。',), BLUE)
    s.poly([(1197, 385), (1197, 399), (1156, 399), (1156, 636)], MUTED, 1.5)
    s.line(1156, 481, 1164, 481, MUTED, 1.5, arrow=True)
    card(s, 1166, 427, 352, 113, MINT, 'A · 等位基因平均效应', ('亲代育种值的一半进入子代期望。',))
    s.line(1156, 636, 1164, 636, MUTED, 1.5, arrow=True)
    card(s, 1166, 583, 352, 108, ROSE, 'D · 成对互作不整体传递', ('受精后形成新的等位基因组合。',), CORAL)
    card(s, 845, 712, 673, 88, SAND, '同一组基因型值，换群体频率',
         ('p = 0.9 时，α = 0.60，V_A = 0.0648。',), GOLD)
    s.foot('斜线为 G 的线性预测；A 是拟合值减群体均值，D 是真实基因型值与线性预测之差。')
    s.model(dict(genotypes=genotypes, dosage=dosage, p=.4, q=.6, hwe_frequencies=freq,
                 genotype_values=genotype_values, mu=mean, mean_dosage=.8, a=1, d=.5, alpha=alpha,
                 genotype_deviations=deviations, fitted_values=fit, breeding_values=breeding,
                 dominance_deviations=dominance, V_G=vg, V_A=va, V_D=vd,
                 variance_percent=dict(V_A=va_percent, V_D=vd_percent),
                 alternative_population=dict(p=.9, q=.1, alpha=.60, V_A=.0648)))
    return s.save()


def repeatability():
    s = SVG('05-01-heritability-repeatability-and-pe.svg', '遗传力、重复力与永久环境效应',
            '同一个体的记录取平均，只能削减临时误差；永久环境仍是重复记录共享的变异。', 925)
    pair(s, 665, ('单次表型的方差阶梯', '以 V_P 为分母；非加性遗传与永久环境的内部比例未给定'),
         ('多次记录均值的狭义遗传力', 'h²_mean = h² / [r + (1 − r)/m]'))
    h2, repeat = Fraction(1, 4), Fraction(1, 2)
    records = tuple(range(1, 11))
    h_mean = [h2 / (repeat + (1 - repeat)/count) for count in records]
    limit = h2 / repeat
    for left, width, fill in ((86, 166, MINT), (252, 83, SKY), (335, 83, SAND), (418, 332, ROSE)):
        s.rect(left, 301, width, 56, fill, r=0)
    center(s, 169, 336, 'V_A', 20, TEAL, 700)
    center(s, 293, 336, 'V_D + V_I', 14, BLUE, 700)
    center(s, 376, 336, 'V_PE', 17, GOLD, 700)
    center(s, 584, 336, 'V_TE = 0.50 V_P', 20, CORAL, 700)
    s.line(335, 300, 335, 358, MUTED, 1.5, dash='4 4')
    span(s, 252, 418, 375, '两项合计 0.25 V_P', MUTED)
    span(s, 86, 252, 425, '狭义 h² = V_A / V_P = 0.25', TEAL)
    span(s, 86, 335, 488, '广义 H² = (V_A + V_D + V_I) / V_P', BLUE)
    span(s, 86, 418, 551, '重复力 r = (V_G + V_PE) / V_P = 0.50', GOLD)
    s.text(86, 621, '0.25（h²）≤ H² ≤ 0.50（r）≤ 1', 23, INK, weight=700)
    card(s, 86, 657, 664, 135, ROSE, '若估计出 h² > r，先检查数据与模型',
         ('中间两段的分界仅为示意；本例未指定 H² 的数值。',
          'V_PE 是永久环境，不计入狭义或广义遗传力。'), CORAL)

    xval, yval = axes(s, 907, 303, 563, 258, records, (.2, .3, .4, .5),
                      10.35, .54, '测量次数 m', '均值遗传力 h²_mean', xmin=.65, ymin=.2)
    s.line(907, yval(limit), 1470, yval(limit), GOLD, 2, dash='7 5')
    s.text(1468, yval(limit)-10, 'm → ∞：0.50', 18, GOLD, 'end', 700)
    s.poly([(xval(count), yval(value)) for count, value in zip(records, h_mean)], TEAL, 3)
    for count, value in zip(records, h_mean):
        s.circle(xval(count), yval(value), 6 if count in (1, 4, 10) else 4, TEAL, '#FFFFFF')
    s.text(xval(1) + 15, yval(h_mean[0]) + 23, '0.25', 18, TEAL, weight=700)
    center(s, xval(4), yval(h_mean[3]) - 19, '0.40', 18, TEAL, 700)
    s.text(xval(10), yval(h_mean[-1]) + 33, '0.4545…', 18, TEAL, 'end', 700)
    card(s, 845, 657, 673, 135, MINT, '4 次记录：临时方差降至 0.50 / 4 = 0.125 V_P',
         ('V_PE 不随 m 增加而减少，均值遗传力最终趋近 0.50。',
          '选种提取加性项 â，不把永久环境的预测值并入 EBV。'))
    s.foot('遗传力是群体层面的方差占比，不是单个个体的表型由遗传决定的百分比。')
    s.model(dict(h2=float(h2), repeatability=float(repeat), V_P_normalized=1, V_A_over_V_P=.25,
                 V_D_plus_V_I_plus_V_PE_over_V_P=.25, V_TE_over_V_P=.50,
                 V_PE_over_V_P=None, V_D_plus_V_I_over_V_P=None, H2=None, H2_bounds=[.25, .50],
                 m=records, h2_mean=list(map(float, h_mean)), h2_mean_exact=list(map(str, h_mean)),
                 h2_mean_limit=float(limit), V_TE_over_V_P_at_m4=.125))
    return s.save()


def ml_reml():
    s = SVG('05-01-ml-vs-reml-and-identifiability.svg', '方差估计：REML 修正自由度，但不能凭空创造信息',
            '区分两个问题：估计固定效应消耗自由度；采样设计不足则使不同方差来源无法区分。', 925)
    pair(s, 665, ('ML 与 REML 的分母不同', '四点算例与独立同方差线性模型的期望偏差'),
         ('REML 的可识别性边界', '靠重复记录与跨批次的亲缘连接拆分遗传和环境'))
    observations = (1, 2, 3, 4)
    n, rank, mean = len(observations), 1, 2.5
    residuals = [value - mean for value in observations]
    rss = sum(value**2 for value in residuals)
    s.text(85, 293, '四点观测与残差', 20, INK, weight=700)
    table(s, (85, 183, 239, 295, 351, 407), 313, 42,
          ('观测', *observations), [('y − μ̂', *[f'{v:+.1f}' for v in residuals])])
    s.text(85, 427, 'μ̂ = 2.5，RSS = 5.0', 20, INK)
    s.text(85, 466, '估计均值消耗 1 个自由度', 18, MUTED)
    s.text(85, 510, 'ML：5/4 = 1.25', 22, CORAL, weight=700)
    s.text(85, 552, 'REML：5/3 ≈ 1.6667', 22, TEAL, weight=700)
    xval, yval = axes(s, 475, 322, 258, 198, (0, .25, .5, .75, 1), (.25, .5, .75, 1),
                      1.02, 1.12, '固定效应自由度占比 p/n', '期望估计值 / 真实方差')
    s.line(xval(0), yval(1), xval(1), yval(0), CORAL, 3)
    s.line(xval(0), yval(1), xval(1), yval(1), TEAL, 2.5, dash='6 5')
    s.circle(xval(.25), yval(.75), 6, CORAL, '#FFFFFF')
    key(s, 457, 611, 'ML：1 − p/n', CORAL)
    key(s, 457, 645, 'REML：1（p < n）', TEAL, '6 5')
    card(s, 85, 675, 666, 117, SKY, '误差对比与固定效应 X 正交',
         ('REML 在 n − p = 3 维空间估计方差；p 越接近 n，ML 偏差越大。',
          '右图是同方差模型的期望比值，不是混合模型的通用偏差公式。'), BLUE)

    card(s, 845, 268, 673, 136, ROSE, '① 没有亲缘对照：V_A 与 V_PE 难拆分',
         ('A ≈ I 且两项使用同一个体设计时，遗传与永久环境协方差近共线。',
          '没有个体内重复时，永久环境还难与临时误差分开。'), CORAL)
    card(s, 845, 423, 673, 136, SAND, '② 家系与场年季混淆：固定效应吸收组间信号',
         ('场之间无共用亲属，家系差异可能与批次效应无法区分。',
          'AI-REML 可能把 V_A 推到 0 或不稳定地推高。'), GOLD)
    card(s, 845, 578, 673, 139, MINT, '补齐两种信息：重复测量 + 跨批亲缘',
         ('个体内重复对照拆开永久环境与临时误差。',
          '同胞、共同祖先或跨批亲属提供可用的非对角遗传协方差信号。'))
    s.text(846, 773, '换优化算法不等于修复不可识别的设计。', 20, INK, weight=700)
    s.foot('固定效应设计 X 不同的模型不要直接比较 REML 对数似然；右图趋势仅适用于左面板所注明的同方差情形。')
    s.model(dict(observations=observations, n=n, fixed_effect_rank=rank, mu_hat=mean, residuals=residuals,
                 RSS=rss, df_ml=n, df_reml=n-rank, variance_ml=rss/n, variance_reml=rss/(n-rank),
                 variance_reml_exact='5/3', variance_reml_display=1.6667,
                 expectation_curve=dict(assumption='independent homoscedastic linear model',
                                        x='p/n', ML='1-p/n', REML='1 for p<n')))
    return s.save()


def pedigree_inbreeding():
    s = SVG('05-02-pedigree-inbreeding-vs-mendelian.svg', '回交系谱：个体近交与孟德尔抽样方差',
            'A 的对角线取决于个体自身的近交系数，而 dᵢ 取决于其父母的近交系数。', 925)
    pair(s, 665, ('四个体的系谱与关系矩阵 A', '1 与 2 为无亲缘创始个体；1 再与女儿 3 回交'),
         ('Henderson 分解与稀疏逆矩阵', 'A = T D Tᵀ；dᵢ 是扣除双亲均值后的孟德尔抽样方差比例'))
    for start, end in (((152, 349), (252, 430)), ((300, 350), (284, 430)),
                       ((276, 486), (276, 557))):
        s.line(*start, *end, MUTED, 2, arrow=True)
    s.poly([(132, 355), (132, 585), (248, 585)], MUTED, 2, marker_end='url(#arrow)')
    for px, py, individual, color, fill in ((132, 325, 1, BLUE, SKY), (306, 325, 2, BLUE, SKY),
                                             (276, 458, 3, TEAL, MINT), (276, 585, 4, GOLD, SAND)):
        s.rect(px - 25, py - 25, 50, 50, fill, color, r=12, stroke_width=2)
        center(s, px, py + 8, individual, 22, color, 700)
    s.text(84, 649, '3：A₃₃ = 1.0，F₃ = 0', 19, TEAL, weight=700)
    s.text(84, 688, '4：A₄₄ = 1.25，F₄ = 0.25', 19, GOLD, weight=700)
    s.text(426, 282, '加性关系矩阵 A', 20, INK, weight=700)
    matrix(s, 428, 326, 75, A, highlight=((4, 1), (4, 2), (4, 3)), accent=((4, 4),),
           fmt=lambda value: str(value) if value != 1 else '1.0')
    s.text(426, 664, 'A₄₁ = 0.75，A₄₂ = 0.25，A₄₃ = 0.75', 17, INK)
    card(s, 84, 718, 667, 85, SAND, 'F₄ = A₁₃ / 2 = 0.25',
         ('近交系数等于父母之间加性关系的一半。',), GOLD)

    table(s, (845, 1139, 1310, 1518), 270, 47, ('双亲记录情况', 'dᵢ', 'wᵢ = 1/dᵢ'),
          [('双亲均未知', '1.0', '1.0'), ('双亲均无近交', '0.5', '2.0'),
           ('双亲均为 F = 0.25', '0.375', '2.667')], highlights=(2,))
    s.text(845, 490, '双亲已知：dᵢ = 0.5 − 0.25(Fₛ + F_d)', 19, INK)
    s.text(845, 526, '本系谱：d₃ = d₄ = 0.5，w₃ = w₄ = 2', 20, TEAL, weight=700)
    s.text(845, 560, '仅知单亲 p：dᵢ = 0.75 − 0.25Fₚ', 18, MUTED)
    card(s, 845, 588, 673, 140, SKY, '对 A⁻¹ 至多累加 6 个独立位置（双亲已知）',
         ('自身 (i,i)：+wᵢ；自身–双亲 (i,s)、(i,d)：各 −0.5wᵢ。',
          '双亲 (s,s)、(d,d)、(s,d)：各 +0.25wᵢ；非对角同步更新对称项。'), BLUE)
    s.text(845, 773, '逐个体扫描即可构建，无需求逆百万维稠密矩阵。', 19, INK)
    s.foot('4 号自身 F₄ = 0.25；它的双亲 1 与 3 均无近交，所以其孟德尔抽样方差比例仍为 0.5。')
    s.model(dict(ids=IDS, parents=PARENTS, A=A, F=INBREEDING, case_d=[1, 1, .5, .5],
                 case_w=[1, 1, 2, 2], example_d=[1, .5, .375], example_w=[1, 2, 8/3],
                 example_w_exact=['1', '2', '8/3'], example_w_display=[1, 2, 2.667], inbred_parents_F=[.25, .25],
                 inverse_increment_multipliers=dict(ii=1, sire_child=-.5, dam_child=-.5,
                                                     sire_sire=.25, dam_dam=.25, sire_dam=.25)))
    return s.save()


def pedigree_mme():
    s = SVG('05-02-pedigree-a-inverse-and-mme.svg', '从稀疏 A⁻¹ 到 MME：没有自身表型也有育种值',
            '沿用 1 × 3 → 4 回交系谱；3 条表型记录和亲缘约束共同确定固定均值与 4 个育种值。', 925)
    pair(s, 665, ('A⁻¹ 与 MME 的遗传块', '系谱提供非零连接；表型记录只在有观测个体的对角线加 1'),
         ('BLUE、BLUP 与父母平均', '观测 y₁ = 10，y₂ = 12，y₃ = 22；4 号无表型'))
    genetic = [[LAMBDA*value + (RECORDED[row_idx] if row_idx == col_idx else 0)
                for col_idx, value in enumerate(row)] for row_idx, row in enumerate(A_INV)]
    s.text(110, 281, '系谱逆矩阵 A⁻¹', 21, INK, weight=700)
    s.text(480, 281, 'ZᵀZ + λA⁻¹', 21, INK, weight=700)
    structural_zeros = ((2, 4), (4, 2))
    matrix(s, 110, 322, 56, A_INV, accent=structural_zeros,
           fmt=lambda value: '0' if value == 0 else f'{value:.1f}')
    s.line(356, 434, 442, 434, MUTED, 2, arrow=True)
    matrix(s, 480, 322, 61, genetic, highlight=((1, 1), (2, 2), (3, 3)), accent=structural_zeros)
    s.text(87, 596, 'h² = 0.25，σₐ² = 1，σₑ² = 3 ⇒ λ = 3.0', 21, TEAL, weight=700)
    card(s, 86, 625, 665, 134, SKY, 'λA⁻¹ 加上观测矩阵 ZᵀZ = diag(1, 1, 1, 0)',
         ('高亮 1、2、3 号的对角项；4 号的 6 只来自系谱惩罚。',
          '标出的 [2,4] 与 [4,2] 在两个矩阵中均为 0。'), BLUE)

    s.text(845, 283, '样本均值 14.67', 21, MUTED, weight=700)
    s.line(1059, 276, 1134, 276, MUTED, 2, arrow=True)
    s.text(1162, 283, '固定效应 BLUE：μ̂ = 14.30', 21, TEAL, weight=700)
    xval, yval = axes(s, 911, 357, 560, 201, IDS, (-.25, 0, .5, 1),
                      4.52, 1.32, '个体编号', 'BLUP 育种值 EBV', xmin=.48, ymin=-.55)
    for individual, value in zip(IDS, EBV):
        px, py, zero = xval(individual), yval(value), yval(0)
        color = GOLD if individual == 4 else BLUE
        s.rect(px - 27, min(py, zero), 54, abs(py-zero), color, r=0)
        label_offset = 23 if individual == 1 else -8 if individual == 2 else -15
        center(s, px, py + label_offset, f'{value:+.3f}', 18, color, 700)
    for individual in (1, 3):
        px = xval(individual)
        s.path(f'M {px} 636 V 648 H {xval(4)}', MUTED, 1.5)
    s.line(xval(4), 648, xval(4), 671, MUTED, 2, arrow=True)
    card(s, 845, 680, 673, 117, SAND, '4 号：EBV 等于父母平均（PA）',
         ('第 5 行：−3û₁ − 3û₃ + 6û₄ = 0。',
          'û₄ = 0.5 × (−0.250 + 1.100) = +0.425。'), GOLD)
    s.foot('BLUE 是固定均值的估计，不是表型算术均值；BLUP 是以基础群体为相对零基准的育种值预测。')
    lhs = [[sum(RECORDED), *RECORDED], *[[record, *row] for record, row in zip(RECORDED, genetic)]]
    s.model(dict(ids=IDS, parents=PARENTS, A_inv=A_INV, h2=.25, sigma_a2=SIGMA_A2, sigma_e2=SIGMA_E2,
                 phenotypes=PHENOTYPES, ZtZ_diagonal=RECORDED, lambda_=LAMBDA, genetic_block=genetic,
                 LHS=lhs, RHS=[44, 10, 12, 22, 0], phenotype_mean=44/3, phenotype_mean_display=14.67,
                 mu_hat=14.30, EBV=EBV, PA=dict(individual=4, parents=[1, 3], weights=[.5, .5], value=EBV[3])))
    return s.save()


def reliability():
    s = SVG('05-02-mme-reliability-pev-and-sexlimited.svg', '育种值可靠度：预测误差、近交修正与亲属信息',
            '可靠度量化模型下的误差方差降幅；没有自身表型不等于没有亲属信息。', 925)
    pair(s, 665, ('PEV、REL 与 1 + Fᵢ 修正', 'PEVᵢ = C²²ᵢᵢ σₑ²；RELᵢ = 1 − PEVᵢ / [(1 + Fᵢ) σₐ²]'),
         ('性限性状：公畜 EBV 的信息从哪里来？', '公鸡不产蛋、公牛不产奶；其亲属记录仍进入同一个 MME'))
    a_diag = (1, 1, 1, 1.25)
    pev = (.875, .875, .95, 1.20625)
    pev_display = (.8750, .8750, .9500, 1.2063)
    rel = (.125, .125, .05, .035)
    accuracy = [math.sqrt(value) for value in rel]
    rows = [(animal, record if record is not None else '无记录', f'{diagonal:.2f}', f'{error:.4f}',
             f'{score:.4f}', f'{acc:.4f}', '')
            for animal, record, diagonal, error, score, acc in zip(IDS, PHENOTYPES, a_diag,
                                                                    pev_display, rel, accuracy)]
    table(s, (85, 147, 228, 307, 406, 498, 582, 751), 268, 50,
          ('个体', '表型', 'Aᵢᵢ', 'PEV', 'REL', '准确度 r', 'REL 条形'), rows, highlights=(3,))
    for index, value in enumerate(rel):
        s.rect(599, 336 + index*50, 133*value/.125, 13, GOLD if index == 3 else TEAL, r=3)
    s.text(749, 532, '条形尺度：0 至 0.1250', 16, MUTED, 'end')
    card(s, 85, 541, 665, 110, MINT, '4 号：保留分母 A₄₄ = 1.25（F₄ = 0.25）',
         ('REL = +0.0350；准确度 r = 0.1871。',))
    card(s, 85, 674, 665, 110, ROSE, '漏乘 1 + F₄ 会得到负可靠度',
         ('错用分母 1：1 − 1.2063 = −0.2063。',), CORAL)

    for px, label in ((845, '母本表型'), (1087, '全同胞姐妹表型'), (1329, '女儿表型')):
        s.rect(px, 272, 189, 54, SKY, r=10)
        center(s, px + 94.5, 306, label, 18, BLUE, 700)
        s.line(px + 94.5, 327, px + 94.5, 355, MUTED, 1.5)
    s.line(939.5, 355, 1423.5, 355, MUTED, 1.5)
    s.line(1181.5, 355, 1181.5, 381, MUTED, 2, arrow=True)
    s.rect(958, 388, 447, 50, SKY, r=10)
    center(s, 1181.5, 420, '表型进入 Zᵀy；A⁻¹ 把亲属与公畜相连', 19, BLUE, 700)
    s.line(1181.5, 439, 1181.5, 469, MUTED, 2, arrow=True)
    s.rect(958, 477, 447, 50, MINT, r=10)
    center(s, 1181.5, 510, '公畜可有非零 EBV 与高可靠度', 20, TEAL, 700)
    card(s, 845, 559, 673, 171, SAND, '生产报告三条红线',
         ('① 模型 REL 不等于交叉验证的表型相关 cor(y, ŷ)。',
          '② 自身无产量记录不代表 EBV 为零，可靠度仍须看信息量。',
          '③ 基础群体不同，不直接比较独立评估批次的原始 EBV。'), GOLD)
    s.foot('表内 REL 与准确度使用未舍入的 PEV 计算；4 号 PEV = 1.20625，按正文显示 1.2063。')
    s.model(dict(ids=IDS, phenotypes=PHENOTYPES, A_diagonal=a_diag, F=INBREEDING,
                 sigma_a2=SIGMA_A2, sigma_e2=SIGMA_E2, PEV=pev, PEV_display=pev_display,
                 REL=rel, accuracy=accuracy, accuracy_display=[round(value, 4) for value in accuracy],
                 no_inbreeding_correction=dict(individual=4, exact_REL=-.20625, displayed_REL=-.2063),
                 sex_limited_sources=['母本', '全同胞姐妹', '女儿']))
    return s.save()


FIGURES = (breeding_value, repeatability, ml_reml, pedigree_inbreeding, pedigree_mme, reliability)


def audit(paths, report):
    from validate_popgen_figures import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='gs-g12-preview-'))
    results = [audit_svg(path, ET.parse(path).getroot(), preview_dir=preview_dir) for path in paths]
    issue_keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    counts = [{key: len(result[key]) for key in issue_keys} for result in results]
    payload = dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir), figures=results)
    report.write_text(json.dumps(payload, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    for result, figures_counts in zip(results, counts):
        print(f"{result['file']} xml_valid={result['xml_valid']} "
              + ' '.join(f'{key}={value}' for key, value in figures_counts.items()))
    return all(result['xml_valid'] for result in results) and not any(any(row.values()) for row in counts)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render and audit all six SVGs, writing a JSON report')
    args = parser.parse_args()
    paths = [plot() for plot in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit) else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
