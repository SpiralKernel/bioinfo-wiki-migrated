#!/usr/bin/env python3
"""Build six editable teaching SVGs for metagenomics chapters 03–04."""

from argparse import ArgumentParser
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_struct_g34 import (
    BLUE, CORAL, GOLD, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, TE_INK, SVG as StructSVG, audit, axes, card, center, key, pair,
)

OUT = ROOT / '09-宏基因组与微生物组全流程/assets'


class SVG(StructSVG):
    def save(self):
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def steps(s, x, width, rows):
    for index, (top, height, fill, ink, title, lines) in enumerate(rows):
        card(s, x, top, width, height, fill, title, lines, ink)
        if index + 1 < len(rows):
            mid = x + width / 2
            s.line(mid, top + height + 5, mid, rows[index + 1][0] - 8, MUTED, 1.6, arrow=True)


def node_path(s, points, color):
    s.poly(points, color, 3)
    for px, py in points:
        s.circle(px, py, 5.5, color, 'white', 1.4)


def assembly_tradeoff():
    s = SVG('09-03-metagenome-assembly-and-coassembly-tradeoff.svg', '宏基因组组装：合并读段能补深度，也会混入菌株分歧',
            '单样本组装各自保留路径；同组共组装可能补齐稀有物种的覆盖，也可能使近缘菌株难以拆分。', 920)
    pair(s, 678, ('单样本组装｜各装各的', '分开处理 A、B，再汇总 contigs 去冗余；通常更省内存。'),
         ('共组装｜汇总同组样本', '先合并读段，再用 MEGAHIT 或 metaSPAdes 组装。'))

    identity, long_kb, short_kb, weak_depth = 98, 100, 2, 3
    card(s, 84, 263, 668, 216, SKY, f'近缘菌株分别组装 · {identity}% 相似',
         ('各样本以一株为主，主干有机会连续延伸。',), BLUE)
    for label, row, color in (('样本 A', 378, BLUE), ('样本 B', 434, TEAL)):
        s.text(108, row + 6, label, 18, color, weight=700)
        node_path(s, [(px, row) for px in (232, 297, 362, 427, 492, 557)], color)
        s.text(729, row + 6, f'{long_kb} kb contig', 19, color, 'end', 700)

    card(s, 84, 492, 668, 197, SAND, f'稀有菌覆盖不足 · 每个样本仅约 {weak_depth}×',
         ('缺少跨过低覆盖区的读段，长片段难以拼出。',), GOLD_INK)
    spans = (((230, 365), (457, 620)), ((258, 480), (548, 670)))
    for label, row, segments in zip(('样本 A', '样本 B'), (601, 649), spans):
        s.text(108, row + 6, label, 18, GOLD_INK)
        for left, right in segments:
            s.rect(left, row - 5, right - left, 10, GOLD, r=4)
    card(s, 84, 706, 668, 93, PALE, '分样本组装后再整合',
         ('群落内丰度可跨 10⁴–10⁵ 倍；先按样本或同质小组评估。',), MUTED)

    card(s, 848, 263, 668, 216, ROSE, '菌株变异在 De Bruijn 图中形成气泡',
         ('合并近缘菌株后，分支难以判定时可能断裂或误拼。',), TE_INK)
    node_path(s, ((886, 391), (1000, 391), (1072, 361), (1188, 361), (1264, 391)), BLUE)
    node_path(s, ((1000, 391), (1072, 421), (1188, 421), (1264, 391)), TEAL)
    node_path(s, ((1264, 391), (1324, 391)), BLUE)
    node_path(s, ((1352, 391), (1477, 391)), BLUE)
    center(s, 1130, 397, 'Bubble', 17, TE_INK, 700)
    s.line(1338, 375, 1338, 407, CORAL, 2.5, dash='4 4')
    s.text(1491, 454, f'示例断裂：{long_kb} kb → 数十条约 {short_kb} kb 短片段', 18, TE_INK, 'end', 700)

    card(s, 848, 492, 668, 197, MINT, '同种稀有菌在不同样本中互补',
         ('合并读段可填补低覆盖区，图上主干有机会连通。',))
    for row, segments, color in zip((580, 605), spans, (BLUE, TEAL)):
        for left, right in segments:
            s.rect(left + 765, row, right - left, 9, color, r=3)
    s.line(1182, 622, 1182, 638, MUTED, 1.6, arrow=True)
    node_path(s, [(px, 659) for px in (995, 1065, 1135, 1205, 1275, 1345, 1435)], TEAL)
    flye_cli, metamdbg_cli = 'flye --meta', 'metaMDBG asm'
    card(s, 848, 706, 668, 110, SKY, '长读长可跨越重复与 rRNA 操纵子',
         (f'{flye_cli}：支持 HiFi 和 ONT，按平台指定读段类型。',
          f'{metamdbg_cli}：支持 HiFi，ONT 支持取决于版本和读段类型。'), BLUE)
    s.foot('覆盖、图节点与碎片均为教学示意，不按长度比例绘制；长读长有机会支持闭环 MAG，并不保证闭环。')
    s.model(dict(example_type='chapter examples and schematic paths',
                 community_abundance_range_fold=[10_000, 100_000],
                 single_sample=dict(rare_taxon_coverage_per_sample_x=weak_depth,
                                    separate_graphs=True, example_contig_kb=long_kb),
                 coassembly=dict(input='reads from a small comparable sample group',
                                 assemblers=['MEGAHIT', 'metaSPAdes'], can_bridge_low_coverage=True,
                                 strain_pair=dict(samples=['A', 'B'], similarity_pct=identity),
                                 bubble=dict(graph='De Bruijn', outcomes=['fragmentation', 'misassembly possible'],
                                             input_contig_kb=long_kb, example_fragment_kb=short_kb,
                                             approximate_fragment_count='dozens')),
                 long_reads=dict(platforms=['PacBio HiFi', 'ONT'],
                                 assemblers=[flye_cli, metamdbg_cli],
                                 metamdbg_ont_support='depends on assembler version and read type',
                                 can_span=['repeats', 'rRNA operons'], circular_mag_possible=True)))
    return s.save()


def binning_features():
    s = SVG('09-03-binning-tnf-and-differential-coverage.svg', '宏基因组分箱：序列指纹与跨样本覆盖联合判别',
            'TNF 相近的片段可沿差异覆盖方向分离；跨样本回帖后，再融合多个分箱器的结果。', 920)
    pair(s, 678, ('特征空间｜一粒点就是一条 contig', '二维投影为示意，不是 MetaBAT2 或 SemiBin2 的实际输入维数。'),
         ('分箱与精修｜两路候选，一套共识', '同一批 contigs 分别分箱，再以单拷贝标记基因评分。'))
    xp, yp = axes(s, 153, 320, 557, 310, (), (), 1, 1,
                  'TNF 主成分（序列组成指纹）', '差异覆盖（多样本覆盖向量的示意投影）')
    clusters = (
        ('种群甲', BLUE, SKY, ((.26, .24), (.29, .35), (.32, .27), (.35, .32), (.38, .20), (.42, .28))),
        ('种群乙', TEAL, MINT, ((.26, .70), (.30, .77), (.32, .65), (.35, .81), (.39, .73), (.42, .65))),
        ('种群丙', CORAL, ROSE, ((.67, .41), (.70, .48), (.75, .42), (.77, .56), (.81, .47), (.85, .53))),
    )
    for label, color, fill, points in clusters:
        xs, ys = zip(*points)
        s.el('ellipse', cx=xp((min(xs) + max(xs)) / 2), cy=yp((min(ys) + max(ys)) / 2),
             rx=72, ry=43, fill=fill, stroke=color, stroke_width=1.4)
        for tnf, coverage in points:
            s.circle(xp(tnf), yp(coverage), 6, color, 'white', 1)
        center(s, xp((min(xs) + max(xs)) / 2), yp(max(ys)) - 35, label, 19, color, 700)
    card(s, 84, 728, 668, 77, SAND, '4-mer 频率：256 维 → 反向互补合并为 136 维',
         ('外源质粒或前噬菌体的 TNF 可偏离宿主染色体。',), GOLD_INK)

    card(s, 848, 263, 668, 104, SKY, '筛 contig：≥ 1,500 bp 或 ≥ 2,000 bp',
         ('各样本分别回帖（Bowtie2），生成 M 条 contig × N 个样本深度矩阵。',), BLUE)
    s.text(848, 404, '同一菌的 100 条片段在 20 个样本中可呈协同涨跌。', 18, MUTED)
    for box_x, fill, ink, title, lines in (
        (848, SKY, BLUE, 'MetaBAT2', ('经典无监督聚类。', '利用组成与差异覆盖。')),
        (1196, MINT, TEAL, 'SemiBin2 single_easy_bin', ('默认使用自监督对比学习',)),
    ):
        mid = box_x + 160
        s.line(mid, 421, mid, 448, MUTED, 1.6, arrow=True)
        card(s, box_x, 457, 320, 112, fill, title, lines, ink)
        s.line(mid, 577, mid, 611, MUTED, 1.6, arrow=True)
    s.text(1216, 552, '(self-supervised contrastive learning)', 15, INK)
    card(s, 848, 622, 668, 97, MINT, 'DAS Tool：单拷贝标记基因评分',
         ('汇总两套 contig-to-bin 映射，选出互补、非冗余的箱。',))
    s.line(1182, 725, 1182, 746, MUTED, 1.6, arrow=True)
    center(s, 1182, 782, '共识 bins → CheckM2 质量评估', 23, TEAL, 700)
    s.foot('横轴表示 TNF 主成分，纵轴示意多样本覆盖模式；实际分箱使用多维特征。')
    s.model(dict(example_type='schematic feature projection and workflow',
                 contig_min_bp_options=[1500, 2000],
                 tnf=dict(kmer_length=4, full_dimensions=256, reverse_complement_collapsed_dimensions=136,
                          composition=['GC content', 'base and codon usage'],
                          outliers=['horizontally acquired plasmid', 'prophage']),
                 differential_coverage=dict(method='map each sample to common contigs with Bowtie2',
                                            matrix_axes=['contigs', 'samples'], example_contigs=100,
                                            example_samples=20, coabundance='same-population depth covaries'),
                 projection=dict(schematic=True, x='TNF principal component', y='differential coverage projection',
                                 groups=[dict(label=label, points=points) for label, _, _, points in clusters]),
                 refinement=dict(parallel_tools=['MetaBAT2', 'SemiBin2'], semibin2='self-supervised contrastive learning',
                                 semibin2_command='SemiBin2 single_easy_bin',
                                 semibin2_training_is_default=True,
                                 consensus_tool='DAS Tool', scoring_basis='single-copy marker genes',
                                 output='nonredundant consensus bins')))
    return s.save()


def mag_quality():
    s = SVG('09-03-mimag-checkm2-and-drep-workflow.svg', '从 CheckM2 估计到 MIMAG 分级与 dRep 去冗余',
            '完整度和污染度用于初筛；严格高质量还需核验 RNA 基因，合格箱才进入种级去冗余。', 920)
    pair(s, 678, ('CheckM2 × MIMAG｜完整度相近，污染风险不同', 'CheckM2 用全基因组注释特征预测完整度和污染度，不要求先定谱系。'),
         ('dRep → GTDB-Tk｜先聚类，再选代表', '按本篇种级工作流设置阈值；代表基因组交给 GTDB-Tk 定名。'))

    completeness_min, contamination_max = 50, 10
    high_complete, high_contamination, trna_min = 90, 5, 18
    clean, mixed = (94, 3.2), (92, 12)
    poor = (60, 12)
    s.rect(139, 320, 556, 260, ROSE, r=0)
    xp, yp = axes(s, 139, 320, 556, 260, (0, 25, 50, 75, 90, 100), (0, 5, 10, 15), 100, 15,
                  '完整度（%）', '污染度（%）')
    for threshold, cap, fill in ((completeness_min, contamination_max, SAND),
                                 (high_complete, high_contamination, MINT)):
        s.rect(xp(threshold), yp(cap), xp(100) - xp(threshold), yp(0) - yp(cap), fill, r=0)
        s.line(xp(threshold), yp(0), xp(threshold), yp(cap), MUTED, 1.2, dash='4 5')
        s.line(xp(threshold), yp(cap), xp(100), yp(cap), MUTED, 1.2, dash='4 5')
    s.line(xp(0), yp(0), xp(100), yp(0), MUTED)
    for (complete, contamination), label, fill, ink, dx, dy, anchor in (
        (clean, '94%, 3.2%', TEAL, TEAL, -35, 5, 'end'),
        (mixed, '92%, 12%', CORAL, TE_INK, -12, -13, 'end'),
        (poor, '60%, 12%', CORAL, TE_INK, -12, -13, 'end'),
    ):
        s.circle(xp(complete), yp(contamination), 7, fill, 'white', 1.4)
        s.text(xp(complete) + dx, yp(contamination) + dy, label, 17, ink, anchor, 700)

    s.rect(84, 670, 668, 144, PALE, r=12)
    s.text(104, 706, f'高质量：完整度 > {high_complete}%，污染度 < {high_contamination}%', 21, TEAL, weight=700)
    s.text(104, 734, f'另须检出 23S、16S、5S rRNA 和覆盖 ≥{trna_min} 种氨基酸的 tRNA。', 18, INK)
    s.text(104, 766, f'中质量：完整度 ≥ {completeness_min}%，污染度 < {contamination_max}%', 21, GOLD_INK, weight=700)
    s.text(104, 794, '不达中质量数值门槛：剔除或复核提纯。', 18, TE_INK)

    primary_pct, secondary_pct, penalty = 90, 95, 5
    steps(s, 848, 668, (
        (262, 92, SKY, BLUE, f'01   Mash 粗聚 · {primary_pct}%（-pa 0.90）',
         ('对跨样本的合格 MAG 快速分组。',)),
        (386, 92, MINT, TEAL, f'02   FastANI 精聚 · {secondary_pct}% ANI（-sa 0.95）',
         ('在 Mash 粗簇内用 --S_algorithm fastANI 比较。',)),
        (510, 92, SKY, BLUE, '03   每个精簇选一个代表 MAG',
         ('综合完整度、污染度等指标，之后用 GTDB-Tk 分类。',)),
    ))
    s.text(848, 646, '演示评分 = 完整度 − 5 × 污染度', 23, INK, weight=700)
    scores = [round(complete - penalty * contamination, 1) for complete, contamination in (clean, mixed)]
    for bx, (complete, contamination), score, fill, ink, label in (
        (848, clean, scores[0], MINT, TEAL, '合格：仍需核验 RNA 基因'),
        (1196, mixed, scores[1], ROSE, TE_INK, '污染超界：不进入 dRep'),
    ):
        card(s, bx, 673, 320, 106, fill, f'{complete} − {penalty} × {contamination:g} = {score:.1f}',
             (label,), ink)
    s.foot('绿区只表示高质量数值门槛；未核验 rRNA/tRNA 不称严格高质量。评分算例不等于 dRep 的全部打分项。')
    s.model(dict(example_type='chapter threshold diagram, example MAGs and dereplication workflow',
                 checkm2=dict(features='genome-wide annotation features',
                              models=['gradient boosting', 'neural network'], prior_lineage_required=False),
                 mimag=dict(reference_doi='10.1038/nbt.3893',
                            high_quality=dict(completeness_pct_gt=high_complete, contamination_pct_lt=high_contamination,
                                              required_rrna=['23S', '16S', '5S'], trna_types_min=trna_min,
                                              trna_count_basis='distinct amino acids covered'),
                            medium_quality=dict(completeness_pct_min=completeness_min,
                                                contamination_pct_lt=contamination_max),
                            outside_medium=dict(completeness_pct_lt=completeness_min,
                                                contamination_pct_gte=contamination_max, operator='or')),
                 score=dict(formula='completeness_pct - 5 * contamination_pct', contamination_weight=penalty,
                            examples=[dict(completeness_pct=complete, contamination_pct=contamination, score=score,
                                           passes_medium_numeric_gate=(complete >= completeness_min and
                                                                       contamination < contamination_max))
                                      for (complete, contamination), score in zip((clean, mixed), scores)]),
                 chimeric_bin_example=dict(completeness_pct=poor[0], contamination_pct=poor[1]),
                 drep=dict(primary=dict(method='Mash', similarity_pct=primary_pct, flag='-pa 0.9'),
                           secondary=dict(methods=['FastANI'], ani_pct=secondary_pct, flag='-sa 0.95',
                                          algorithm_flag='--S_algorithm fastANI'),
                           representatives_per_secondary_cluster=1, taxonomy='GTDB-Tk')))
    return s.save()


def humann_tiers():
    metaphlan_version, marker_db, humann_version = '4.1.1', 'vJun23', '3.9'
    s = SVG('09-04-humann3-tiered-search-and-stratified.svg', 'HUMAnN3：从读段检索到分层通路丰度',
            '先定位基因家族，再用反应证据推断通路；群落总行与分层行回答不同的问题。', 920)
    pair(s, 678, ('三级漏斗｜核酸优先，翻译兜底', '既有物种谱用于缩小泛基因组检索空间，无须先组装。'),
         ('PWY-5100｜社区总行与分层行', '同一通路的示意丰度；条形独立绘制，不做堆叠。'))

    for bx, top, width, fill, ink, title, lines in (
        (84, 265, 668, SKY, BLUE, '01   ChocoPhlAn · 核酸搜索',
         (f'MetaPhlAn {metaphlan_version}（{marker_db}）搭配 HUMAnN v{humann_version}。',
          '按物种谱选取兼容泛基因组，Bowtie2 命中保留物种归属。')),
        (117, 433, 602, MINT, TEAL, '02   DIAMOND · UniRef90 / UniRef50',
         ('对核酸未命中读段做六框翻译搜索。', '蛋白层命中但无物种归属 → unclassified 分层。')),
        (151, 601, 534, SAND, GOLD_INK, '03   MinPath · 最小通路集合',
         ('以基因家族映射的反应证据推断最简通路集合。', '输出 pathabundance 和 pathcoverage（0–1）。')),
    ):
        card(s, bx, top, width, 116, fill, title, lines, ink)
    s.line(418, 387, 418, 423, MUTED, 1.6, arrow=True)
    s.text(435, 411, '未命中的读段', 17, MUTED)
    s.line(418, 555, 418, 592, MUTED, 1.6, arrow=True)
    s.text(435, 578, '整合两层基因家族', 17, MUTED)
    card(s, 84, 739, 668, 75, PALE, 'RPK → 每样本 CPM',
         ('长度校正后，以 humann_renorm_table 进行每百万缩放。',), MUTED)

    pathway = 'PWY-5100'
    series = ((pathway, '群落总丰度', 100, BLUE),
              (f'{pathway}|g__Bacteroides.s__Bacteroides_vulgatus', '已归属物种', 65, TEAL),
              (f'{pathway}|unclassified', '有功能命中但未归属物种', 30, GOLD_INK))
    scale, start, baseline = 5.35, 866, 687
    for index, (feature, label, value, color) in enumerate(series):
        top = 282 + 130 * index
        s.text(start, top, label, 20, color, weight=700)
        s.text(start, top + 29, feature, 18, MUTED)
        s.rect(start, top + 43, value * scale, 29, color, r=4)
        s.text(start + value * scale + 13, top + 65, str(value), 21, color, weight=700)
    s.line(start, baseline, start + 100 * scale, baseline, MUTED)
    for value in (0, 25, 50, 75, 100):
        px = start + value * scale
        s.line(px, baseline, px, baseline + 7, MUTED)
        center(s, px, baseline + 27, str(value), 17, MUTED)
    center(s, 1134, 748, '通路丰度（CPM；教学数值）', 18, MUTED)
    s.text(848, 792, '通路社区总量不一定等于各分层之和。', 19, INK, weight=700)
    s.foot('unclassified 不等于 UNMAPPED；前者是没有物种归属的功能信号。pathcoverage 不是丰度。')
    s.model(dict(example_type='workflow and invented pathway abundance values',
                 reference_doi='10.7554/eLife.65088',
                 compatibility=dict(metaphlan_version=metaphlan_version, metaphlan_marker_database=marker_db,
                                    humann_version=humann_version, humann_pangenome_catalog='bioBakery 3.1'),
                 tiers=[dict(stage=1, database='ChocoPhlAn', aligner='Bowtie2', prescreen='MetaPhlAn4',
                             search='sample-specific nucleotide pangenomes'),
                        dict(stage=2, database_options=['UniRef90', 'UniRef50'], aligner='DIAMOND',
                             translated_frames=6, input='nucleotide-unmapped reads',
                             unclassified='translated functional hits without organism assignment',
                             unmapped='no usable alignment in either search'),
                        dict(stage=3, method='MinPath', criterion='minimum parsimonious pathway set',
                             outputs=['pathabundance', 'pathcoverage'], pathcoverage_range=[0, 1])],
                 normalization=dict(rpk='reads / length_kb', cpm_scaling_factor=1_000_000,
                                    program='humann_renorm_table'),
                 pathway=dict(id=pathway, illustrative=True, unit='CPM', abundance_rows=[
                     dict(feature=feature, cpm=value) for feature, _, value, _ in series],
                              community_abundance_not_necessarily_sum_of_strata=True)))
    return s.save()


def catalog_activity():
    s = SVG('09-04-gene-catalog-rpk-cpm-and-rna-dna.svg', '非冗余基因目录：先校正长度，再区分 DNA 与 RNA',
            '同样的 DNA 相对丰度不代表同样的转录活性；比较配对数据中的 RNA/DNA。', 920)
    pair(s, 678, ('组装 → 基因目录 → 定量', '按开放阅读框预测、聚类去冗余、注释和读段回帖。'),
         ('配对宏基因组与宏转录组｜同一 CPM 刻度', '通路 X 和 Y 的 DNA 均为 100 CPM，但 RNA 丰度不同。'))

    identity, coverage, min_orf = 95, 90, 100
    representative_genes, predicted_proteins = 'nr_genes_rep_seq.fasta', 'proteins.faa'
    length, reads = 1.5, 3000
    rpk = reads / length
    steps(s, 84, 668, (
        (263, 92, SKY, BLUE, '01   Prodigal -p meta 预测 ORF',
         (f'输入组装 contigs；示例先过滤 < {min_orf} bp 的短 ORF。',)),
        (380, 92, MINT, TEAL, f'02   {identity}% 一致性 / {coverage}% 短序列覆盖度',
         ('MMseqs2 linclust 或 CD-HIT 聚类，以最长序列为代表。',)),
        (497, 112, SKY, BLUE, '03   提取代表蛋白、注释并回帖',
         (f'按 {representative_genes} 的 ID 从 Prodigal 的 {predicted_proteins} 提取蛋白。',
          '用 eggNOG-mapper 或 dbCAN 注释，将读段回帖到基因目录。')),
    ))
    card(s, 84, 617, 668, 92, SAND, f'{reads:,} reads ÷ {length:g} kb = {rpk:,.0f} RPK',
         ('RPK：将读段计数除以基因长度（kb）。',), GOLD_INK)
    card(s, 84, 727, 668, 90, PALE, 'TPM / HUMAnN CPM：按样本总 RPK 缩放',
         ('RPK ÷ 全目录 RPK 之和 × 1,000,000；不是 raw-count CPM。',), MUTED)

    pathways = (('X', 100, 500), ('Y', 100, 25))
    ratios = [rna / dna for _, dna, rna in pathways]
    fold = ratios[0] / ratios[1]
    key(s, 853, 288, 'DNA', BLUE)
    key(s, 999, 288, 'RNA', TEAL)
    xp, yp = axes(s, 909, 356, 578, 278, (), (0, 100, 200, 300, 400, 500), 2, 570,
                  '配对样本中的通路', '丰度（CPM）')
    for index, (label, dna, rna) in enumerate(pathways):
        px = xp(index + .5)
        for delta, value, color in ((-43, dna, BLUE), (43, rna, TEAL)):
            s.rect(px + delta - 31, yp(value), 62, yp(0) - yp(value), color, r=3)
            center(s, px + delta, yp(value) - 12, str(value), 19, color, 700)
        center(s, px, 663, f'通路 {label}', 20, INK, 700)
        center(s, px, 729, f'RNA/DNA = {ratios[index]}', 20, TEAL, 700)
    card(s, 848, 752, 668, 65, MINT, f'两条通路 RNA/DNA 比值相除（{fold:g} 倍）', ())
    s.foot('RNA/DNA 是相对转录活性的代理，不是代谢通量；仅看 RNA 时，菌量翻倍可能被误读为转录上调。')
    s.model(dict(example_type='chapter worked examples',
                 catalog=dict(orf_caller='Prodigal -p meta', exclude_orfs_shorter_than_bp=min_orf,
                              cluster_tools=['MMseqs2 linclust', 'CD-HIT'], identity_pct_min=identity,
                              shorter_sequence_coverage_pct_min=coverage, representative='longest sequence',
                              representative_protein_extraction=dict(ids_from=representative_genes,
                                                                     proteins_from=predicted_proteins,
                                                                     match='Prodigal sequence ID'),
                              annotation={'eggNOG-mapper': ['KO', 'COG', 'GO'], 'dbCAN': ['CAZy']}),
                 rpk_example=dict(length_kb=length, reads=reads, rpk=rpk, formula='reads / length_kb'),
                 normalization=dict(formula='RPK / sample_total_RPK * 1000000', scale=1_000_000,
                                    units=['TPM', 'HUMAnN CPM'], raw_count_cpm=False),
                 paired_activity=dict(metric='RNA CPM / DNA CPM', pathways=[
                     dict(pathway=label, dna_cpm=dna, rna_cpm=rna, rna_dna_ratio=ratio)
                     for (label, dna, rna), ratio in zip(pathways, ratios)],
                                      fold_difference=fold, fold_direction='X / Y',
                                      dna_abundance_equal=True, rna_only_population_size_confound_example_fold=2)))
    return s.save()


def context_track(s, y, features):
    s.line(884, y, 1480, y, MUTED, 2)
    for left, right, label, color in features:
        mid = (left + right) / 2
        s.path(f'M {left},{y-11} H {right-13} L {right},{y} L {right-13},{y+11} H {left} Z',
               'none', 0, fill=color)
        center(s, mid, y - 18, label, 17, color, 700)


def rgi_context():
    s = SVG('09-04-card-rgi-strict-vs-loose-and-mge.svg', 'CARD RGI：耐药命中可信度与潜在传播风险分开判读',
            'Perfect / Strict / Loose 是证据分档；在同一 contig 上检查 ARG 邻域，不能把共定位当成转移实证。', 920)
    pair(s, 678, ('CARD RGI｜序列命中的三档证据', '先分级再汇报；不把 Loose 命中计入高置信 ARG。'),
         ('同一 contig 的邻域｜同样丰度，不同线索', '同样的 ARG 丰度不能替代宿主与可移动元件的上下文证据。'))

    perfect_pct = 100
    for bx, top, width, fill, ink, title, lines in (
        (84, 268, 668, SKY, BLUE, f'Perfect  ·  {perfect_pct}% 精确匹配',
         ('与已知耐药参考序列精确匹配；按模型核验所需变异。',)),
        (111, 400, 641, MINT, TEAL, 'Strict  ·  常规分析推荐门槛',
         ('达到该模型特异的比特分数阈值。', '变异模型还需核验指定耐药 SNP。')),
        (138, 549, 614, ROSE, TE_INK, 'Loose  ·  阈值以下的宽泛同源',
         ('不建议启用 --include_loose 作为常规筛选。', '普通 ABC 转运蛋白或野生型拓扑异构酶可能被误报。')),
    ):
        card(s, bx, top, width, 98 if len(lines) == 1 else 116, fill, title, lines, ink)
    card(s, 84, 703, 668, 108, PALE, '已知耐药匹配 ≠ 已证实能传播',
         ('CARD 用于耐药，VFDB 用于毒力；短读段弱命中不等于表型。',), MUTED)

    window = 10
    card(s, 848, 268, 668, 208, SKY, '低移动性线索：固有染色体外排泵',
         ('核心染色体区域邻近持家基因，通常随宿主垂直传递。',), BLUE)
    context_track(s, 418, ((910, 1020, '核糖体基因', BLUE), (1119, 1245, '外排泵 ARG', TEAL),
                           (1344, 1454, '持家基因', BLUE)))
    card(s, 848, 498, 668, 251, ROSE, '较高 HGT 风险线索：ARG 与 MGE 共定位',
         ('邻近质粒复制子、intI1 或转座酶 / IS，需进一步核验。',), TE_INK)
    context_track(s, 641, ((893, 1023, '质粒复制子', TE_INK), (1038, 1124, 'intI1', TE_INK),
                           (1146, 1218, 'ARG', TEAL), (1304, 1460, '转座酶 / IS', TE_INK)))
    s.line(884, 681, 1480, 681, MUTED, 1.5)
    for px, label in ((884, f'−{window} kb'), (1182, 'ARG 中心'), (1480, f'+{window} kb')):
        s.line(px, 674, px, 688, MUTED, 1.5)
        center(s, px, 716, label, 17, MUTED)
    s.text(848, 794, f'检查上下游 ±{window} kb（章节举例 5–10 kb），核验 contig 与元件注释。', 18, INK)
    s.foot('基因排列与距离为示意。共定位只提示潜在移动性；还需核验组装、宿主归属与注释。')
    s.model(dict(example_type='qualitative evidence tiers and schematic contig contexts',
                 database='CARD', tool='RGI', tiers=[
                     dict(name='Perfect', reference_identity_pct=perfect_pct),
                     dict(name='Strict', threshold='model-specific curated bitscore',
                          required_resistance_snps='when specified by variant model', recommended=True),
                     dict(name='Loose', threshold='below model cutoff', include_loose_flag='--include_loose',
                          recommended_for_high_confidence_reporting=False,
                          false_positive_examples=['ordinary ABC transporter', 'wild-type topoisomerase'])],
                 genomic_context=dict(same_contig=True, schematic_not_to_scale=True, arg_center_kb=0,
                                      flank_kb_each_side=window, inspection_window_kb=[-window, window],
                                      chapter_example_proximity_kb=[5, 10],
                                      lower_mobility=dict(arg='intrinsic chromosomal efflux pump',
                                                          neighbors=['ribosomal genes', 'housekeeping genes']),
                                      higher_hgt_signal=dict(neighbors=['plasmid replicon', 'intI1', 'transposase / IS'],
                                                             class_1_integron_marker='intI1'),
                                      equal_arg_abundance_does_not_imply_equal_risk=True,
                                      colocalization_proves_transfer=False), virulence_database='VFDB'))
    return s.save()


FIGURES = (assembly_tradeoff, binning_features, mag_quality, humann_tiers, catalog_activity, rgi_context)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render six PNG previews and write a JSON geometry report')
    args = parser.parse_args()
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit) else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
