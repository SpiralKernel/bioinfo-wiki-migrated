#!/usr/bin/env python3
"""Build six teaching SVGs for metagenomics chapters 01–02.

Run with python3 scripts/plot_meta_g12.py [--audit /tmp/meta-g12.json].
"""
from argparse import ArgumentParser
from fractions import Fraction
import json
import math
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

from plot_omics_g12 import C, MINT, ROSE, ROOT, SAND, SKY, SVG as OmicsSVG
from plot_omics_g12 import axes, card, center, key, pair, table

OUT = ROOT / '09-宏基因组与微生物组全流程/assets'
TEAL, BLUE, CORAL, GOLD, INK, MUTED, GRID = (
    C[name] for name in ('teal', 'blue', 'coral', 'gold', 'ink', 'muted', 'grid'))
WHITE = '#FFFFFF'


class SVG(OmicsSVG):
    def __init__(self, name, title, subtitle):
        super().__init__(name, title, subtitle, 920)

    def save(self, data):
        self.model(data)
        normalize_description(self.root)
        path = OUT / self.name
        ET.indent(self.root, space='  ')
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def normalize_description(root):
    # The inherited SVG template adds a period after each subtitle.
    description = root.find('desc')
    description.text = description.text.replace('。。', '。')


def label(s, x, y, text, color=INK):
    s.text(x, y, text, 21, color, weight=700)


def proportion_bar(s, x, y, width, data):
    for name, fraction, display, color in zip(('A', 'B'), data['fractions'], data['percent'], (BLUE, TEAL)):
        segment = width * float(Fraction(fraction))
        s.rect(x, y, segment, 47, color, r=0)
        center(s, x + segment / 2, y + 31, f'{name}  {display:.1f}%', 19, WHITE, 700)
        x += segment


def composition(counts, weights):
    totals = [count * weight for count, weight in zip(counts, weights)]
    shares = [Fraction(total) / sum(totals) for total in totals]
    return dict(weighted_totals=totals, fractions=[str(share) for share in shares],
                percent=[round(float(100 * share), 1) for share in shares])


def otu_asv_and_dada2():
    s = SVG('09-01-otu-vs-asv-and-dada2-error-model.svg', '从 97% OTU 到单碱基 ASV',
            '相似度聚簇回答“够不够像”；DADA2 判断候选序列的读数是否超出母本测序误差所能解释的范围。')
    pair(s, 672, ('相似度聚簇 vs 精确序列', '同一扩增子位点，三种观测序列（只显示局部）'),
         ('DADA2 · 质量模型与丰度检验', '按测序批次、按碱基转换用 LOESS 学习替错概率'))

    parent_reads, reference_q, threshold = 3000, 30, 1e-40
    sequences = [('母本', 'ACGTACTG', parent_reads), ('真变体', 'ACGCACTG', 40), ('测序错配', 'ACGAACTG', 2)]
    position = 3
    s.text(89, 279, '观测序列', 18, MUTED)
    s.text(727, 279, '读数', 18, MUTED, 'end')
    for index, ((name, sequence, count), fill, color) in enumerate(zip(
            sequences, (SKY, MINT, ROSE), (BLUE, TEAL, CORAL))):
        top = 295 + 62 * index
        s.rect(85, top, 668, 52, fill, r=8)
        label(s, 102, top + 34, name, color)
        s.rect(232 + 45 * position, top + 6, 39, 40, WHITE, r=5)
        for column, base in enumerate(sequence):
            center(s, 251.5 + 45 * column, top + 34, base, 23, color if column == position else INK, 700)
        s.text(728, top + 34, f'{count:,}', 22, color, 'end', 700)

    card(s, 85, 499, 668, 111, SAND, '97% OTU · 一个簇',
         ('只差 1 bp 的真变体也可与母本落入同一个 OTU。',), GOLD)
    card(s, 85, 629, 668, 111, MINT, 'DADA2 · 两条 ASV',
         ('保留母本和真变体；低读数错配归回母本。',))
    s.text(89, 790, 'ASV 可按精确序列跨批次合表；不等同于已鉴定菌株。', 18, MUTED)

    q_scores = list(range(10, 41))
    curves = [('T → C', 3, TEAL), ('T → A', 6, BLUE)]
    plot_x, plot_y = axes(s, 917, 301, 565, 181, (10, 20, 30, 40), (), 40, -1,
                          'Phred 质量分数 Q', '替错概率（对数刻度；示意）', xmin=10, ymin=-5)
    for tick, text in ((-1, '10⁻¹'), (-2, '10⁻²'), (-3, '10⁻³'), (-4, '10⁻⁴'), (-5, '10⁻⁵')):
        if tick != -5:
            s.line(917, plot_y(tick), 1482, plot_y(tick), GRID)
        s.text(903, plot_y(tick) + 6, text, 17, MUTED, 'end')
    for index, (transition, divisor, color) in enumerate(curves):
        dash = '8 6' if index else None
        s.poly([(plot_x(quality), plot_y(-quality / 10 - math.log10(divisor))) for quality in q_scores],
               color, 3, stroke_dasharray=dash)
        key(s, 1238 + 127 * index, 279, transition, color, dash)

    label(s, 847, 595, '丰度检验 · 若仅由母本错配产生', BLUE)
    s.text(847, 627, '在 Q30 下估计错配期望 λ；计算 p = P(X ≥ n | X ≥ 1)。', 18, INK)
    tests = []
    rows = []
    for (name, _, count), (transition, divisor, _) in zip(sequences[1:], curves):
        probability = 10 ** (-reference_q / 10) / divisor
        mean = parent_reads * probability
        p_value = math.fsum(math.exp(-mean) * mean ** index / math.factorial(index)
                            for index in range(count, count + 60)) / -math.expm1(-mean)
        split = p_value < threshold
        tests.append(dict(candidate=name, transition=transition, observed_reads=count,
                          transition_probability=probability, expected_error_reads=mean,
                          conditional_poisson_p_value=p_value, separate_asv=split))
        rows.append((transition, f'{mean:g}', count, f'{p_value:.2g}', '独立 ASV' if split else '归回母本'))
    table(s, (846, 961, 1066, 1184, 1320, 1518), 649, 42,
          ('候选', '期望 λ', '观测 n', '丰度 p', '本例判定'), rows, highlights=(0,))
    s.text(849, 807, 'OMEGA_A 默认 10⁻⁴⁰；低于阈值才拆分。', 18, MUTED)
    s.foot('曲线与读数仅为教学示例，按单个错配位点近似；实务需按批次建模，按精确序列合表并去嵌合。')
    return s.save(dict(
        schematic=True,
        otu=dict(identity_threshold_pct=97, nearby_true_differences_bp=[1, 2],
                 de_novo_example=dict(added_samples=50, cluster='OTU_12', boundary_can_change=True)),
        asv=dict(resolution_bp=1, cross_run_merge='exact sequence', example_output_count=2),
        dada2=dict(error_learning='per-run LOESS per nucleotide transition', omega_a=threshold,
                   quality_scores_phred=q_scores, schematic_curve_formula='10^(-Q/10) / divisor',
                   curve_divisors={transition: divisor for transition, divisor, _ in curves},
                   illustrated_sequence_fragments={name: sequence for name, sequence, _ in sequences},
                   variant_position_in_fragment_1based=position + 1,
                   parent_reads=parent_reads, example_phred=reference_q,
                   expected_error_reads_formula='parent_reads * transition_probability',
                   abundance_test='P(X >= n | X >= 1), X ~ Poisson(lambda), n = observed candidate reads',
                   candidates=tests,
                   workflow=['learnErrors per run', 'dada', 'mergePairs', 'mergeSequenceTables',
                             'removeBimeraDenovo'])))


def truncation_merge_and_its():
    s = SVG('09-01-paired-end-truncation-merge-and-its.svg', '双端拼接先算重叠：16S 与 ITS 的截长边界',
            '用去引物之后的扩增子长度；保留读长之和减去插入长度，才是几何重叠。')
    read_length = 250
    primers = ['341F', '785R/805R']
    primer_lengths = [17, 21]
    max_retained = [read_length - length for length in primer_lengths]
    insert, long_insert, min_overlap = 420, 435, 12
    trunc_lengths = ([230, 220], [220, 190])
    long_overlap = sum(trunc_lengths[0]) - long_insert
    s.panel(48, 158, 1504, 425, 'A', f'PE250 · 16S V3–V4（{"+".join(primers)}）',
            f'代表性去引物后插入为 {insert} bp；剪去 {primer_lengths[0]} / {primer_lengths[1]} nt 引物后，'
            f'R1 / R2 最多保留 {max_retained[0]} / {max_retained[1]} bp。')
    start, scale = 327, 2.2
    end = start + insert * scale
    scenarios = []
    for index, (forward, reverse) in enumerate(trunc_lengths):
        top = 272 + index * 139
        overlap = forward + reverse - insert
        attainable = forward <= max_retained[0] and reverse <= max_retained[1]
        success = attainable and overlap >= min_overlap
        color = TEAL if success else CORAL
        scenarios.append(dict(trunc_len_bp=[forward, reverse], combined_length_bp=forward + reverse,
                              overlap_bp=overlap, gap_bp=max(0, -overlap), within_read_limits=attainable,
                              passes_min_overlap=overlap >= min_overlap))
        label(s, 81, top + 22, '满足重叠' if success else '无法拼接', color)
        s.text(81, top + 55, f'truncLen = [{forward}, {reverse}]', 19, INK)
        f_end, r_start = start + forward * scale, end - reverse * scale
        s.rect(min(f_end, r_start), top + 3, abs(f_end - r_start), 85,
               MINT if success else ROSE, r=0)
        s.line(start, top + 43, end, top + 43, MUTED, 1.5)
        for coord in (start, end):
            s.line(coord, top + 35, coord, top + 51, MUTED)
        s.line(start, top + 16, f_end, top + 16, BLUE, 4, arrow=True)
        s.line(end, top + 70, r_start, top + 70, TEAL, 4, arrow=True)
        center(s, (start + f_end) / 2, top + 10, f'R1 · {forward} bp', 17, BLUE, 700)
        center(s, (end + r_start) / 2, top + 96, f'R2 · {reverse} bp', 17, TEAL, 700)
        label(s, 1282, top + 31, f'{overlap:+d} bp'.replace('-', '−'), color)
        relation = '−' if success else '<'
        s.text(1282, top + 62, f'{forward + reverse} {relation} {insert} bp', 18, MUTED)
    s.text(85, 555, f'默认 minOverlap = {min_overlap} bp；建议预留 20–40 bp。'
           f'若去引物后插入长达 {long_insert} bp，{scenarios[0]["combined_length_bp"]} bp 合计读长仍有 '
           f'{long_overlap:+d} bp 重叠。', 18, INK)

    s.panel(48, 607, 1504, 223, 'B', '真菌 ITS / ITS1 / ITS2 · 保留变长信息',
            '天然长度可从 200 bp 到 600+ bp。短片段可能读穿；固定截长会删除不够长的读段。')
    cards = [('① 双端去引物', ('cutadapt 同时处理读穿的反向互补尾端。',), SKY, BLUE),
             ('② 不设固定截长', ('truncLen = (0, 0)，truncQ = 2，minLen = 50。',), MINT, TEAL),
             ('③ 检查不可合并片段', ('超出双端覆盖极限时，审慎采用单端回退。',), SAND, GOLD)]
    for index, (title, lines, fill, color) in enumerate(cards):
        card(s, 81 + 487 * index, 708, 464, 96, fill, title, lines, color)
    s.foot('截长指去引物后保留的读长。实跑应核对插入长度分布、实际可保留的读长与双端质量。')
    return s.save(dict(
        v3_v4=dict(platform='PE250', raw_read_length_bp=read_length, primers=primers,
                   primer_lengths_nt=primer_lengths, max_post_primer_read_lengths_bp=max_retained,
                   untrimmed_amplicon_approx_bp=insert + sum(primer_lengths), post_primer_insert_bp=insert,
                   post_primer_insert_is_representative=True, min_overlap_bp=min_overlap,
                   recommended_overlap_reserve_bp=[20, 40],
                   overlap_formula='forward_retained_bp + reverse_retained_bp - insert_bp',
                   assumed_retained_lengths_after_primer_removal=True, cases=scenarios,
                   long_insert_case=dict(insert_bp=long_insert, trunc_len_bp=scenarios[0]['trunc_len_bp'],
                                         overlap_bp=long_overlap, passes_min_overlap=long_overlap >= min_overlap),
                   short_v4=dict(insert_approx_bp=253, platforms=['PE150', 'PE250'])),
        its=dict(length_range_bp=[200, 600], upper_bound_can_be_exceeded=True,
                 fixed_truncation=False, trunc_len_bp=[0, 0], trunc_q=2, min_len_bp=50,
                 short_fragment_example=dict(length_bp=200, fixed_forward_trunc_len_bp=trunc_lengths[0][0],
                                             would_be_discarded=True),
                 primer_trimming='cutadapt, including reverse-complement primers on read-through',
                 over_merge_limit='evaluate a single-end fallback')))


def copy_number_and_decontam():
    s = SVG('09-01-16s-copy-number-bias-and-decontam.svg', '16S 拷贝数偏差与试剂盒背景污染',
            '即使 ASV 推断正确，扩增模板数也不等于细胞数；低生物量样本还需独立识别试剂背景。')
    pair(s, 672, ('同样多的细胞，不同的模板数', '教学混合：A 与 B 细胞数 1 : 1，假定等效率扩增'),
         ('decontam · 识别 Kitome', '配对空白提取 / PCR 阴性对照，并记录样本 DNA 浓度'))
    counts, copies = [1, 1], [2, 10]
    cellular, amplicon = composition(counts, [1, 1]), composition(counts, copies)
    label(s, 86, 286, '真实细胞相对丰度')
    proportion_bar(s, 86, 306, 664, cellular)
    label(s, 86, 410, '每个细胞携带的 16S 拷贝')
    for index, (name, count, color) in enumerate(zip(('A', 'B'), copies, (BLUE, TEAL))):
        row = 453 + 56 * index
        label(s, 88, row + 7, f'{name} · {count} 份', color)
        for copy in range(count):
            s.rect(253 + 44 * copy, row - 14, 29, 25, color, r=5)
    label(s, 86, 578, f'16S 序列相对丰度 · 共 {sum(copies)} 份模板')
    proportion_bar(s, 86, 599, 664, amplicon)
    card(s, 86, 695, 664, 102, SKY, f'B 的模板数是 A 的 {copies[1] // copies[0]} 倍，并非细胞更多',
         ('不同物种可有 1–15 份；同一株菌也可能产生多个 ASV。',), BLUE)

    label(s, 849, 288, '① 流行度法 · 阴性对照中更常检出', CORAL)
    prevalence = [('阴性对照', 5, 6, CORAL), ('生物样本', 1, 6, BLUE)]
    for index, (name, detected, total, color) in enumerate(prevalence):
        row = 334 + 55 * index
        s.text(851, row + 7, name, 19, INK)
        for sample in range(total):
            s.circle(1036 + sample * 42, row, 10, color if sample < detected else WHITE, color)
        s.text(1320, row + 7, f'{detected} / {total} 检出', 19, color, weight=700)
    s.line(848, 429, 1518, 429, GRID)
    label(s, 849, 469, '② 频率法 · 样本越稀，污染占比越高', TEAL)
    concentration, numerator = (1, 2, 4, 8), 24
    plot_x, plot_y = axes(s, 924, 546, 544, 154, (1, 2, 4, 8), (0, 10, 20, 30), 8, 30,
                          '总 DNA 浓度（相对单位）', '候选 ASV 相对频率（%）', xmin=1)
    s.poly([(plot_x(1 + index / 20), plot_y(numerator / (1 + index / 20))) for index in range(141)],
           TEAL, 3)
    for value in concentration:
        s.circle(plot_x(value), plot_y(numerator / value), 6, TEAL, WHITE)
    s.text(1184, 573, '示意：频率 ∝ 1 / 总 DNA 浓度', 17, TEAL, weight=700)
    s.text(851, 806, 'combined 联合两类证据；不要按菌名一刀切。', 18, MUTED)
    s.foot('左图为等扩增效率手算；右图检出计数和曲线为 decontam 方法示意，不代表实测数据。')
    return s.save(dict(
        taxa=['A', 'B'], cells=counts, copies_per_cell=copies, cellular=cellular,
        amplicon=amplicon, copy_number_bias_fold=copies[1] / copies[0],
        reported_16s_copy_number_range=[1, 15], intragenomic_variants_can_yield_multiple_asvs=True,
        intragenomic_asv_count_example=2, assumptions=['equal PCR amplification efficiency'],
        decontam=dict(method='combined', example_is_schematic=True,
                      controls=['extraction blank', 'PCR negative control'],
                      prevalence={name: dict(detected=detected, total=total)
                                  for name, detected, total, _ in prevalence},
                      frequency=dict(model='relative frequency inversely proportional to total DNA',
                                     formula_pct=f'{numerator} / concentration',
                                     concentration_relative_units=concentration,
                                     relative_frequency_pct=[numerator / value for value in concentration]))))


def host_depletion_and_depth():
    s = SVG('09-02-host-depletion-and-effective-depth.svg', '去宿主会改变有效微生物测序深度',
            '相同总测序量不等于相同微生物覆盖；双端去宿主只保留两端均未命中宿主参考的完整读对。')
    total_gb = 10
    samples = [('粪便', 2, [1, 5], '9.8'), ('口腔拭子', 50, [40, 70], '5.0'),
               ('组织活检 / 肿瘤', 95, [90, 99], '0.50')]
    pair(s, 672, (f'{total_gb} Gb 总测序量的三种去向', '条形同一标尺；代表值与正文场景范围分开标注'),
         ('完整读对 · 同步去宿主', 'PE150 → fastp 去接头、低质剪切和 polyG 清理'))
    key(s, 87, 289, '理论非宿主 DNA', TEAL)
    key(s, 369, 289, '宿主 DNA', CORAL)
    cases = []
    for index, (name, host_pct, bounds, display) in enumerate(samples):
        top = 331 + index * 138
        retained = Fraction(total_gb * (100 - host_pct), 100)
        assert Fraction(display) == retained
        label(s, 86, top, name)
        s.text(750, top, f'宿主 {host_pct}%（场景 {bounds[0]}%–{bounds[1]}%）', 18, CORAL, 'end')
        retained_width = 664 * float(retained) / total_gb
        s.rect(86, top + 17, retained_width, 31, TEAL, r=0)
        s.rect(86 + retained_width, top + 17, 664 - retained_width, 31, CORAL, r=0)
        depth_label = f'非宿主上限  {display} Gb'
        if index == len(samples) - 1:
            depth_label = f'宿主 ≥{host_pct}% 时，非宿主上限 ≤{display} Gb（恰为 {host_pct}% 时取等号）'
        label(s, 86, top + 81, depth_label, TEAL)
        cases.append(dict(sample=name, host_pct=host_pct, host_range_pct=bounds,
                          host_gb=float(total_gb - retained), effective_microbial_gb=float(retained),
                          effective_microbial_gb_display=display,
                          effective_microbial_range_gb=[total_gb * (100 - bound) / 100
                                                        for bound in reversed(bounds)]))
    card(s, 86, 751, 664, 59, MINT, '预算：目标微生物 Gb ÷ 预计非宿主比例', ())

    card(s, 847, 265, 670, 94, SKY, 'Bowtie2 · 配对比对到屏蔽后的宿主参考',
         ('屏蔽可减少微生物同源片段引起的误删。',), BLUE)
    s.line(1182, 366, 1182, 398, MUTED, 1.8, arrow=True)
    mapping_cases = [(False, False), (True, False), (False, True), (True, True)]
    table(s, (847, 1030, 1213, 1517), 408, 47, ('R1 命中宿主', 'R2 命中宿主', '整对处理'),
          [('命中' if forward else '未命中', '命中' if reverse else '未命中',
            '保留 R1 + R2' if not (forward or reverse) else '丢弃整对')
           for forward, reverse in mapping_cases], highlights=(0,))
    card(s, 847, 666, 670, 117, MINT, 'samtools view -f 12 -F 256',
         ('12 = 4 + 8：读段及配对端均未比对；256 排除次级比对。',
          '按读名整理后再导出配对 FASTQ，不保留孤端。'))
    s.foot('按宿主比例计算的非宿主量是理论上限，未计其他质控损失。保留的读段中可能仍有无法注释为微生物的读段。')
    return s.save(dict(
        total_gb=total_gb, effective_depth_formula='total_gb * (1 - host_fraction)',
        depth_examples=cases, effective_microbial_gb_is_theoretical_non_host_ceiling=True,
        tumour_effective_microbial_mb=500,
        tumour_bound=dict(host_pct_gte=samples[-1][1], non_host_gb_lte=cases[-1]['effective_microbial_gb'],
                          equality_at_host_pct=samples[-1][1]),
        retained_reads_guaranteed_microbial_annotation=False,
        excludes_other_filtering_losses=True,
        host_depletion=dict(read_layout='PE150', raw_read_length_bp=150, qc='fastp',
                            fastp_options=['--detect_adapter_for_pe', '--trim_poly_g'],
                            aligner='Bowtie2', reference='masked host reference (e.g. CHM13 + GRCh38)',
                            flags=dict(require_all=12, unmapped=4, mate_unmapped=8, exclude_secondary=256),
                            paired_outcomes=[dict(r1_host_hit=forward, r2_host_hit=reverse,
                                                  retain_pair=not (forward or reverse))
                                             for forward, reverse in mapping_cases],
                            output='name-grouped paired FASTQ; discard orphan reads')))


def kraken_lca_and_bracken():
    s = SVG('09-02-kraken2-kmer-lca-and-bracken.svg', '从 k-mer 的最低共同祖先到物种读数重估',
            'Kraken2 用多个窗口的命中证据分类；Bracken 在读数层面重估，不给每条共享读段强行指定物种。')
    pair(s, 672, ('Kraken2 · 共享命中上移到 LCA', '以同一属 G 的物种 A / B 为例；窗口与树不按实际尺度'),
         ('Bracken · 估计属级读数来自谁', '用同一 Kraken2 k-mer 库，按样本读长估计各物种的分类似然'))
    kmer, minimizer, read_len = 35, 31, 150
    label(s, 86, 282, f'{read_len} bp read → 重叠 {kmer}-mer 窗口')
    s.rect(98, 305, 635, 13, GRID, r=5)
    for index in range(3):
        x, y = 101 + 56 * index, 335 + 25 * index
        s.rect(x, y, 165, 17, SKY, BLUE, r=4)
        s.rect(x + 11 + index * 3, y + 4, 140, 9, TEAL, r=3)
    s.text(430, 381, f'{minimizer}-mer minimizer → 查哈希表', 18, TEAL, weight=700)
    s.line(421, 411, 421, 451, MUTED, 1.8, arrow=True)
    card(s, 274, 460, 294, 62, SAND, '属 G · 共享命中的 LCA', (), GOLD)
    for target in (220, 622):
        s.poly([(421, 522), (421, 561), (target, 561), (target, 593)], MUTED, 2)
    card(s, 88, 593, 264, 83, SKY, '物种 A', ('物种特有命中',), BLUE)
    card(s, 490, 593, 264, 83, MINT, '物种 B', ('物种特有命中',))
    s.text(87, 731, '若一条 read 缺少足够的种级证据，可停在属 G。', 19, INK)
    s.text(87, 778, 'confidence：默认 0.0；正文示例用 0.10（常试 0.05–0.15）。', 17, MUTED)

    direct, at_genus = [80, 40], 60
    genus_prob = [Fraction(1, 5), Fraction(1, 2)]
    unique_prob = [1 - value for value in genus_prob]
    prior_counts = [count / prob for count, prob in zip(direct, unique_prob)]
    prior = [count / sum(prior_counts) for count in prior_counts]
    scores = [prob * weight for prob, weight in zip(genus_prob, prior)]
    posterior = [score / sum(scores) for score in scores]
    redistributed = [int(at_genus * weight) for weight in posterior]
    final = [count + extra for count, extra in zip(direct, redistributed)]
    label(s, 848, 286, f'Kraken2 直接计数：A {direct[0]}，B {direct[1]}，属 G {at_genus} 条')
    table(s, (847, 1133, 1325, 1518), 312, 46, ('来自该种的读段', '物种 A', '物种 B'),
          [('P(直达该种 | 来自该种)', *(f'{float(value):.0%}' for value in unique_prob)),
           ('P(停在 G | 来自该种)', *(f'{float(value):.0%}' for value in genus_prob)),
           ('样本先验 ∝ 直接计数 / 直达率', *prior_counts)])
    s.text(849, 537, 'P(物种 | G) ∝ P(G | 物种) × P(物种)', 23, BLUE, weight=700)
    s.text(849, 577, f'后验权重 A 为 {posterior[0]}，B 为 {posterior[1]}；按权重分配 {at_genus} 条属级读段。', 19, INK)
    for index, (name, fill, color) in enumerate((('A', SKY, BLUE), ('B', MINT, TEAL))):
        card(s, 848 + 342 * index, 624, 326, 113, fill, f'{name} · {final[index]} 条估计读数',
             (f'{direct[index]} 直接 + {redistributed[index]} 重分配',), color)
    s.text(849, 783, f'总数守恒：{sum(direct) + at_genus} 条；估计受数据库、读长与分类误差影响。', 18, MUTED)
    s.foot('库提供分类似然 P(G | 物种) 等，样本计数估计物种先验，两者共同给出 P(物种 | G)。右图为两物种教学算例。')
    return s.save(dict(
        kraken2=dict(nucleotide_kmer_bp=kmer, nucleotide_minimizer_bp=minimizer,
                     example_read_length_bp=read_len, default_confidence=0.0,
                     chapter_confidence_example=0.1, chapter_confidence_range=[0.05, 0.15],
                     lca_example=dict(shared_by=['species A', 'species B'], lca='genus G'),
                     chapter_cross_genus_example=dict(shared_by=['Escherichia coli', 'Shigella flexneri'],
                                                      lca_depends_on_database_taxonomy=True)),
        bracken=dict(schematic=True, taxa=['A', 'B'], level='species', distribution_read_length_bp=read_len,
                     classification_likelihood_source='same Kraken2 k-mer database at the sample read length',
                     species_abundance_prior_source='sample direct counts corrected by direct classification rates',
                     direct_species_reads=direct, genus_unassigned_to_species_reads=at_genus,
                     p_direct_given_species=[float(value) for value in unique_prob],
                     p_genus_given_species=[float(value) for value in genus_prob],
                     prior_weight_counts=[int(count) for count in prior_counts],
                     prior=[str(value) for value in prior], posterior_species_given_genus=[str(value) for value in posterior],
                     redistributed_reads=redistributed, estimated_species_reads=final,
                     total_reads=sum(final))))


def metaphlan_and_sequence_abundance():
    s = SVG('09-02-metaphlan4-sgb-vs-sequence-abundance.svg', '序列丰度与细胞丰度不是同一个比例',
            '两个菌株按细胞数 1 : 1 混合；仅改变每个细胞的基因组长度，也会改变鸟枪法 DNA 读数比例。')
    pair(s, 672, ('Kraken2 / Bracken · 序列丰度', '全基因组随机取样：假定裂解、提取与建库无偏'),
         ('MetaPhlAn4 · 分类学相对丰度', '从已知 kSGB 与未表征 uSGB 的特异性单拷贝标记推断'))
    counts, lengths, marker_copies = [1, 1], [6.0, 2.0], [1, 1]
    genome_equivalents_per_cell = 1
    sequence = composition(counts, [genome_equivalents_per_cell * length for length in lengths])
    cellular = composition(counts, [genome_equivalents_per_cell * copies for copies in marker_copies])
    source_genomes, sgb_count, usgb_count = 1_010_000, 26_970, 4_992

    label(s, 87, 292, '每个细胞贡献的 DNA 长度')
    for index, (name, length, color, fill) in enumerate(zip(('A', 'B'), lengths, (BLUE, TEAL), (SKY, MINT))):
        row = 326 + 86 * index
        label(s, 87, row + 35, name, color)
        s.rect(138, row, 75 * length, 53, fill, color, r=5)
        for mark in range(1, int(length)):
            s.line(138 + mark * 75, row + 8, 138 + mark * 75, row + 45, color, 1)
        s.text(608, row + 35, f'{length:.1f} Mb', 22, color, weight=700)
    s.line(420, 482, 420, 523, MUTED, 1.8, arrow=True)
    label(s, 87, 562, '按 DNA 读数归一')
    proportion_bar(s, 87, 586, 663, sequence)
    s.text(88, 677, f'A：{lengths[0]:.1f} / ({lengths[0]:.1f} + {lengths[1]:.1f}) = '
           f'{sequence["percent"][0]:.1f}%', 21, BLUE, weight=700)
    card(s, 87, 718, 663, 83, SKY, f'A 的序列读数是 B 的 {lengths[0] / lengths[1]:g} 倍', (), BLUE)

    label(s, 847, 292, '每个基因组中，同一标记只计一份')
    for index, (name, length, color, fill) in enumerate(zip(('A', 'B'), lengths, (BLUE, TEAL), (SKY, MINT))):
        row = 326 + 86 * index
        label(s, 847, row + 35, name, color)
        s.rect(898, row, 75 * length, 53, fill, color, r=5)
        s.rect(942, row + 10, 32, 33, color, r=4)
        s.text(1365, row + 35, f'{marker_copies[index]} 份 / 基因组', 21, color, weight=700)
    s.line(1181, 482, 1181, 523, MUTED, 1.8, arrow=True)
    label(s, 847, 562, '按有效标记长度校正覆盖，再归一')
    proportion_bar(s, 847, 586, 670, cellular)
    s.text(849, 677, '等细胞混合：两种菌的期望标记覆盖相同。', 21, TEAL, weight=700)
    card(s, 847, 718, 670, 83, MINT, 'MetaPhlAn 4 原始标记库',
         (f'从约 {source_genomes / 10_000:.0f} 万份基因组建立标记库，覆盖 {sgb_count:,} 个 SGB（含 {usgb_count:,} 个 uSGB）。',))
    s.foot('算例假定每个细胞贡献 1 个基因组当量，且 A、B 均可用参考库中的特异性标记识别。')
    return s.save(dict(
        taxa=['A', 'B'], cells=counts, genome_length_mb=lengths,
        genome_size_ratio_a_to_b=lengths[0] / lengths[1],
        assumptions=['equal cells', 'unbiased lysis, extraction and library preparation', 'uniform shotgun sampling',
                     'one genome equivalent per cell', 'both taxa identifiable by reference-specific markers'],
        genome_equivalents_per_cell=genome_equivalents_per_cell,
        sequence_abundance=sequence, cellular_abundance=cellular,
        marker_copies_per_genome=marker_copies,
        metaphlan4=dict(profiling_unit='species-level genome bin', bin_types=['kSGB', 'uSGB'],
                        original_marker_database=dict(reference_doi='10.1038/s41587-023-01688-w',
                                                      source_genomes_approx=source_genomes,
                                                      detectable_sgbs=sgb_count, detectable_usgbs=usgb_count),
                        marker_type='SGB-specific single-copy markers',
                        normalization=['estimate coverage using effective marker lengths',
                                       'normalize estimated taxon coverages across taxa'],
                        one_marker_per_species_drawn_for_illustration=True),
        abundance_percentages_are_not_interchangeable=True))


FIGURES = (otu_asv_and_dada2, truncation_merge_and_its, copy_number_and_decontam,
           host_depletion_and_depth, kraken_lca_and_bracken, metaphlan_and_sequence_abundance)


def audit(paths, report):
    from geometry import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='meta-g12-preview-'))
    issue_keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    results = []
    success = True
    for path in paths:
        root = ET.parse(path).getroot()
        json.loads(root.attrib['data-model'])
        result = audit_svg(path, root, preview_dir=preview_dir)
        results.append(result)
        counts = {name: len(result[name]) for name in issue_keys}
        print(f'{path.name} xml_valid={result["xml_valid"]} '
              + ' '.join(f'{name}={count}' for name, count in counts.items()))
        success &= result['xml_valid'] and not any(counts.values())
    report.write_text(json.dumps(dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir),
                                      figures=results), ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    return success


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit) else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
