"""Chapter 07: deterministic SVG teaching models, Python standard library only.

Uses the same native-text primitives and palette as chapters 01–06. Sequences,
intervals and annotation examples are synthetic, following the chapter brief.
"""
import json


def save_postprocessing(s):
    # These diagrams need only flat fills, as in the chapter 06 figures.
    defs = next(e for e in s.root if e.tag == 'defs')
    for element in list(defs):
        if element.tag == 'linearGradient':
            defs.remove(element)
    s.save()


def bases(s, x, y, sequence, C, step=49, highlight=(), size=23):
    for i, base in enumerate(sequence):
        col = C['coral'] if i in highlight else C['teal']
        s.rect(x+i*step, y, step-5, 39, col, r=6)
        s.text(x+i*step+(step-5)/2, y+28, base, size, 'white', 'middle', 600)


def vcf_logic(SVG, C, axes):
    s = SVG('07-vcf-norm-and-bcftools-logic.svg',
            'VCF 后处理：先统一等位表示，再区分位点与样本',
            '左对齐 / 最简化 / 多等位拆分解决表示歧义；FORMAT 逻辑必须保留同一样本的对应关系', 1480)
    s.root.set('data-normalization', json.dumps({
        'reference': 'GAAAAC', 'alternate': 'GAAAC',
        'representations': [[4, 'AA', 'A'], [2, 'AA', 'A'], [1, 'GA', 'G']],
        'trim': {'pos': 1, 'ref': 'TAC', 'alt': 'TGC', 'normalized': [2, 'A', 'G']},
        'split': {'ref': 'C', 'alts': ['G', 'CA'], 'gt': [1, 2], 'split_gt': [[1, 0], [0, 1]]},
        'samples': [{'id': 'S01', 'DP': 3, 'GQ': 50}, {'id': 'S02', 'DP': 30, 'GQ': 8}]
    }))
    s.panel(48, 158, 1504, 535, 'A', '同一单倍型，统一为可比较的 VCF 记录',
            '最简化并非任意拆散 MNV；拆分后同步重映射等位维度字段，保留原记录追溯信息')
    s.line(850, 267, 850, 657)
    s.text(89, 286, '重复区：GAAAAC → GAAAC（缺失 1 个 A）', 22, weight=600)
    s.text(89, 339, '参考坐标', 18, C['muted'])
    for i in range(6):
        s.text(277+i*65, 336, str(i+1), 17, C['muted'], 'middle')
    bases(s, 247, 354, 'GAAAAC', C, step=65, highlight=(4,))
    s.text(89, 441, 'POS=4  AA→A', 21, C['coral'], weight=600)
    s.line(337, 433, 450, 433, C['muted'], 2, arrow=True)
    s.text(474, 441, 'POS=1  GA→G', 23, C['teal'], weight=700)
    s.text(89, 480, '向左滑动后，替换得到的样本序列仍为 GAAAC', 19, C['muted'])
    s.rect(88, 517, 717, 133, '#EDF4F3', r=12)
    s.text(109, 551, '修剪共同前后缀', 20, C['teal'], weight=700)
    s.text(109, 592, 'TAC → TGC', 24, weight=600)
    s.line(320, 584, 413, 584, C['muted'], 2, arrow=True)
    s.text(439, 592, 'A → G；POS 右移 1', 22, C['teal'], weight=600)
    s.text(109, 627, 'Indel 保留必需锚点；SNV 可修剪为单个碱基', 17, C['muted'])
    s.text(891, 286, '多 ALT 拆分：等位编号随行重编码', 22, weight=600)
    s.rect(891, 314, 615, 77, '#EAF0F5', r=11)
    s.text(913, 347, 'REF=C   ALT=G,CA   GT=1/2', 23, C['blue'], weight=700)
    s.text(913, 377, '1=G；2=CA；示例 ID=var1', 18, C['muted'])
    s.text(891, 429, 'bcftools norm -m -any', 21, C['teal'], weight=600)
    s.path('M 1198 445 L 1198 466 M 1198 466 L 1042 466 L 1042 484 M 1198 466 L 1359 466 L 1359 484', C['muted'], 2)
    for x, alt, gt, col in [(891, 'G', '1/0', C['teal']), (1217, 'CA', '0/1', C['blue'])]:
        s.rect(x, 490, 290, 98, '#EDF4F3' if alt == 'G' else '#EAF0F5', r=11)
        s.text(x+20, 525, f'C→{alt}   GT={gt}', 23, col, weight=700)
        s.text(x+20, 563, 'ID=var1（继承）', 19, C['muted'])
    s.text(891, 621, '按 --multi-overlaps 0 重编码；0 为拆分占位', 18, C['muted'])
    s.text(891, 652, '不能据此推回原始染色体为 REF；ID 不唯一', 18, C['coral'])

    s.panel(48, 720, 1504, 650, 'B', '样本内 & 与位点级 &&：同一矩阵，两种答案',
            '对未掩蔽的原始 FORMAT 值求值；目标是至少一只样本同时达到 DP≥8 且 GQ≥20')
    for x, label in [(90, '样本'), (290, 'DP≥8'), (492, 'GQ≥20')]:
        s.text(x, 857, label, 21, C['muted'], weight=600)
    for y, name, dp, gq in [(918, 'S01', '3  · 不满足', '50  · 满足'), (986, 'S02', '30  · 满足', '8  · 不满足')]:
        s.line(89, y-32, 688, y-32)
        s.text(90, y, name, 24, weight=700)
        s.text(290, y, dp, 22, C['teal'] if name == 'S02' else C['coral'])
        s.text(492, y, gq, 22, C['teal'] if name == 'S01' else C['coral'])
    s.text(90, 1040, '不存在同时通过两列的同一样本', 21, C['ink'], weight=600)
    for y, expr, explanation, col in [
        (849, 'FMT/DP>=8 & FMT/GQ>=20', '同一样本：S01 不过 DP；S02 不过 GQ', C['teal']),
        (969, 'FMT/DP>=8 && FMT/GQ>=20', '跨样本凑数：S02 贡献 DP；S01 贡献 GQ', C['coral'])]:
        s.rect(751, y-29, 757, 103, '#EDF4F3' if col == C['teal'] else '#F7EEEA', r=11)
        s.text(776, y+3, expr, 24, col, weight=700)
        s.text(776, y+40, explanation, 20, C['muted'])
    s.text(777, 1090, '&：位点不保留', 23, C['teal'], weight=700)
    s.text(1130, 1090, '&&：位点被放行', 23, C['coral'], weight=700)
    s.line(89, 1131, 1508, 1131)
    stages = [(89, 376, 'filter -S .', '低 DP / 低 GQ / 缺失值', C['blue']),
              (585, 310, 'GT → ./.', '按样本掩蔽，保留位点', C['coral']),
              (1015, 493, '+fill-tags', '按新 GT 重算 AC / AN / AF', C['teal'])]
    for x, w, title, sub, col in stages:
        s.rect(x, 1171, w, 103, '#EDF2F5', r=11)
        s.text(x+w/2, 1210, title, 26, col, 'middle', 700)
        s.text(x+w/2, 1249, sub, 19, C['muted'], 'middle')
    for a, b in [(479, 570), (909, 1000)]:
        s.line(a, 1221, b, 1221, C['muted'], 2, arrow=True)
    s.text(91, 1321, './. ≠ 0/0；掩蔽不自动刷新 INFO 等位统计，随后按队列缺失率再筛位点。', 21, C['coral'])
    s.foot('教学示例；拆分采用其他 ALT 映射为 0 的约定。原子化与多 ALT 拆分是两项操作，蛋白后果需保留单倍型语境。')
    save_postprocessing(s)


def benchmark_regions(SVG, C, axes):
    s = SVG('07-benchmark-callable-regions.svg',
            '基准评估：先声明区域分母，再计算 TP、FP 与 FN',
            '研究目标区、样本可调用区和基准高置信区是三种不同边界；候选列表交集不能代替完整评估', 1260)
    s.root.set('data-benchmark', json.dumps({
        'truth': ['a', 'b', 'c'], 'calls': ['a', 'b', 'd'],
        'target': [[100, 900]], 'callable': [[200, 700], [800, 950]],
        'confident': [[300, 850]], 'unknown_candidate': 880,
        'evaluation': [[300, 850]], 'conditional_evaluation': [[300, 700], [800, 850]]
    }))
    s.panel(48, 158, 730, 969, 'A', '区域交叠，不是变异列表交集',
            '共享坐标轴；区间仅为合成示意，BED 为半开区间')
    x0 = 92
    scale = .638
    X = lambda v: x0+v*scale
    s.line(X(0), 300, X(1000), 300, C['muted'], 1.5)
    for v in [0, 200, 400, 600, 800, 1000]:
        s.line(X(v), 294, X(v), 306, C['muted'])
        s.text(X(v), 281, str(v), 16, C['muted'], 'middle')
    for y, title, intervals, col in [
        (370, '研究目标区 T：想研究哪里', [(100, 900)], C['ink']),
        (494, '样本可调用区 C：深度 / MAPQ 达标', [(200, 700), (800, 950)], C['blue']),
        (618, '基准高置信区 H：可判定真值的范围', [(300, 850)], C['teal'])]:
        s.text(91, y-24, title, 21, col, weight=600)
        s.rect(X(0), y, X(1000)-X(0), 32, '#E9EEF1', r=6)
        for a, b in intervals:
            s.rect(X(a), y, (b-a)*scale, 32, col, r=5)
    # A candidate can lie inside target and callable regions but outside truth BED.
    xx = X(880)
    s.line(xx, 400, xx, 674, C['coral'], 1.8, dash='5 4')
    s.path(f'M {xx} 677 l 8 8 l -8 8 l -8 -8 Z', C['coral'], 1.5, C['coral'])
    s.text(91, 726, '◆ 880：落在 T 与 C 内，却在 H 外', 21, C['coral'], weight=700)
    s.text(91, 762, '缺少可信真值 → 未知；不能直接计为 FP', 21, C['coral'])
    s.rect(89, 800, 648, 281, '#EDF4F3', r=13)
    for y, text, size, col in [
        (836, '先固定评估区域 E = T ∩ H', 22, C['teal']),
        (875, 'E 内真值若未检出，仍需计入 FN。', 20, C['ink']),
        (921, '若限定 E ∩ C：只是在可调用区内评估。', 20, C['blue']),
        (957, '须同步报告可调用覆盖比例与区域定义，', 19, C['muted']),
        (991, '否则低覆盖区域的漏检会被排除在分母外。', 19, C['muted']),
        (1042, '区域 BED 的交叠 ≠ 只比较共同检出的变异', 19, C['teal'])]:
        s.text(109, y, text, size, col, weight=600 if size == 22 else 400)

    s.panel(804, 158, 748, 969, 'B', '交集完美假象：漏掉了谁？',
            '右侧所有 a / b / c / d 均位于同一预先声明的 E 内')
    for y, label, letters, col in [(326, '真值集', 'abc', C['teal']), (451, '候选集', 'abd', C['blue'])]:
        s.text(847, y+30, label, 22, col, weight=600)
        for i, letter in enumerate(letters):
            x = 1035+i*149
            fill = col if letter in 'ab' else C['coral']
            s.circle(x, y+21, 32, fill)
            s.text(x, y+31, letter, 28, 'white', 'middle', 700)
    for x, label, sub, col in [(906, 'TP = 2', 'a、b：匹配', C['teal']),
                               (1169, 'FN = 1', 'c：漏检', C['coral']),
                               (1413, 'FP = 1', 'd：误报', C['coral'])]:
        s.text(x, 561, label, 24, col, 'middle', 700)
        s.text(x, 600, sub, 19, C['muted'], 'middle')
    s.rect(846, 642, 663, 138, '#EDF4F3', r=12)
    s.text(869, 681, 'Precision = 2/(2+1) = 66.7%', 24, C['teal'], weight=600)
    s.text(869, 722, 'Recall = 2/(2+1) = 66.7%', 24, C['teal'], weight=600)
    s.text(869, 758, 'F₁ = 2TP/(2TP+FP+FN) = 66.7%', 22, C['teal'], weight=600)
    s.rect(846, 816, 663, 265, '#F7EEEA', r=12)
    s.text(869, 855, '错误路径：先取 {a, b}，再比较', 24, C['coral'], weight=700)
    s.line(886, 890, 1470, 890, C['coral'], 2, dash='5 4')
    s.text(869, 934, '删掉 c 与 d → 表面一致率 100%', 25, C['coral'], weight=700)
    s.text(869, 983, '它只描述交集中已检出记录的一致性，', 21, C['muted'])
    s.text(869, 1020, '无法回答漏检率或误报率。', 21, C['muted'])
    s.text(869, 1058, '区域相同，保留两边未匹配项，分母才完整。', 19, C['ink'])
    s.text(54, 1172, '匹配需处理单倍型等价：小变异 hap.py / vcfeval；SV 可用 Truvari；再按 SNV / Indel × 重复上下文分层。', 20, C['muted'])
    s.foot('数值来自合成集合的精确计数，不代表平台性能；基准样本、参考版本、BED 范围与匹配规则须共同报告。')
    save_postprocessing(s)


def gene_model(SVG, C, axes):
    s = SVG('07-gff3-strand-cds-phase.svg',
            '基因模型：坐标、转录方向与 CDS phase 各司其职',
            'gene → transcript → exon / CDS；先按链方向拼接，再按完整 CDS 解释跨边界密码子', 1460)
    s.root.set('data-gene-model', json.dumps({
        'gene': [101, 510],
        'tx1': [[101, 160], [301, 360], [451, 510]],
        'tx2': [[101, 160], [401, 420], [451, 510]],
        'negative_exons': [[101, 104, 'AGTC'], [201, 204, 'TTAC']],
        'negative_transcript': 'GTAAGACT',
        'cds': [[101, 104, 'ATGA', 0], [201, 208, 'AATTTTAA', 2]],
        'codons': ['ATG', 'AAA', 'TTT', 'TAA']
    }))
    s.panel(48, 158, 730, 1176, 'A', '一个基因，四种“长度”',
            'g1 为正链；外显子按基因组坐标比例绘制')
    X = lambda p: 226+(p-101)*1.16
    s.text(89, 298, 'gene g1', 22, weight=700)
    s.line(X(101), 290, X(510), 290, C['ink'], 3, arrow=True)
    s.text(X(101), 327, '101', 17, C['muted'], 'middle')
    s.text(X(510), 327, '510', 17, C['muted'], 'middle')
    for y, title, exons, col in [
        (398, 'tx1', [(101, 160), (301, 360), (451, 510)], C['teal']),
        (532, 'tx2', [(101, 160), (401, 420), (451, 510)], C['blue'])]:
        s.text(89, y+25, title, 24, col, weight=700)
        s.line(X(101), y+14, X(510), y+14, col, 2)
        for a, b in exons:
            s.rect(X(a), y, (b-a+1)*1.16, 29, col, r=4)
            s.text((X(a)+X(b+1))/2, y+62, f'{a}–{b}', 16, C['muted'], 'middle')
    s.text(89, 654, '外显子并集', 21, C['ink'], weight=600)
    for a, b in [(101, 160), (301, 360), (401, 420), (451, 510)]:
        s.rect(X(a), 682, (b-a+1)*1.16, 20, C['ink'], r=3)
    for y, title, value, sub, col in [
        (753, '基因跨度', '410 bp', '510 − 101 + 1', C['ink']),
        (856, '成熟转录本', '180 / 140 nt', 'tx1：60+60+60；tx2：60+20+60', C['teal']),
        (959, '外显子简单累加', '320 bp', '180 + 140；共享首尾被重复计数', C['coral']),
        (1062, '非冗余外显子并集', '200 bp', '60 + 60 + 20 + 60', C['blue'])]:
        s.line(89, y-20, 737, y-20)
        s.text(89, y+12, title, 22, col, weight=600)
        s.text(735, y+12, value, 25, col, 'end', 700)
        s.text(89, y+49, sub, 19, C['muted'])
    s.rect(89, 1173, 648, 119, '#EDF4F3', r=12)
    s.text(109, 1208, 'GFF3 101–160  ⇄  BED [100, 160)', 22, C['teal'], weight=600)
    s.text(109, 1245, '1-based 闭区间 → start−1；end 不变', 19, C['muted'])
    s.text(109, 1277, '负链同样 start ≤ end；链由 strand 字段标记', 18, C['muted'])

    s.panel(804, 158, 748, 499, 'B', '负链：高坐标先转录，再反向互补',
            '两外显子以参考正链书写；此面板结构不按比例')
    for x, pos, seq in [(847, '101–104', 'AGTC'), (1230, '201–204', 'TTAC')]:
        s.text(x, 287, pos, 21, C['muted'])
        bases(s, x, 310, seq, C, step=60)
    s.line(1458, 388, 865, 388, C['blue'], 2.4, arrow=True)
    s.text(1162, 423, '转录方向：高坐标 → 低坐标', 21, C['blue'], 'middle', 600)
    s.rect(846, 449, 663, 101, '#EAF0F5', r=12)
    s.text(866, 486, 'revcomp(TTAC) + revcomp(AGTC)', 23, C['blue'], weight=600)
    s.text(866, 526, '5′– GTAA + GACT = GTAAGACT –3′', 23, C['ink'], weight=700)
    s.text(847, 594, '参考正链 VCF：G>A  →  负链 cDNA：C>T', 21, C['coral'], weight=600)
    s.text(847, 627, '碱基互补方向示例；完整 HGVSc 还需要转录本坐标', 18, C['muted'])

    s.panel(804, 684, 748, 650, 'C', 'CDS phase：下一个完整密码子从哪里开始？',
            '正链两段 CDS；段首碱基可先补齐上一段的残缺密码子')
    s.text(847, 817, '101–104：ATGA', 22, C['teal'], weight=600)
    s.text(1478, 817, 'phase=0', 21, C['teal'], 'end', 700)
    bases(s, 847, 841, 'ATGA', C, step=54, highlight=(3,))
    s.text(1110, 868, 'ATG 完整；余 1 个 A', 21, C['muted'])
    s.text(847, 929, '201–208：AATTTTAA', 22, C['blue'], weight=600)
    s.text(1478, 929, 'phase=2', 21, C['coral'], 'end', 700)
    bases(s, 847, 951, 'AATTTTAA', C, step=54, highlight=(0, 1))
    s.text(847, 1032, '前 2 个 A 补齐 AAA，随后从第 3 个碱基读 TTT', 20, C['muted'])
    s.path('M 1028 884 L 1028 899 L 832 899 L 832 1003 L 900 1003 L 900 995', C['coral'], 2,
           marker_end='url(#arrCoral)')
    for i, (codon, aa, col) in enumerate([('ATG', 'Met', C['teal']), ('AAA', 'Lys · 跨边界', C['coral']),
                                       ('TTT', 'Phe', C['blue']), ('TAA', 'Stop', C['ink'])]):
        x = 847+i*166
        s.rect(x, 1072, 149, 59, col, r=8)
        s.text(x+74, 1111, codon, 29, 'white', 'middle', 700)
        s.text(x+74, 1164, aa, 17, col, 'middle', 600)
    s.text(847, 1220, 'p = (3 − (Lprev mod 3)) mod 3 = 2', 22, C['coral'], weight=600)
    s.text(847, 1256, '本例起始 phase=0；Lprev 为此前累计 CDS 长度', 19, C['muted'])
    s.text(847, 1292, 'phase 碱基参与翻译，不能逐段删去后再拼接！', 20, C['coral'], weight=600)
    s.foot('序列为教学构造；phase 沿转录方向从各段 5′ 端计数，不是基因组坐标 mod 3。转录本模型需与参考组装匹配。')
    save_postprocessing(s)


def annotation_triage(SVG, C, axes):
    s = SVG('07-multi-alt-annotation-and-triage.svg',
            '功能注释：ALT × 转录本是一条关系，不是一个新变异',
            '先把 ANN / CSQ 的 Allele 映射回具体 ALT，再结合单倍型、组织表达和独立证据解释后果', 1430)
    relations = [
        dict(alt='T', transcript='tx1', codon='TAA', consequence='stop_gained', impact='HIGH'),
        dict(alt='T', transcript='tx2', codon=None, consequence='intron_variant', impact='MODIFIER'),
        dict(alt='A', transcript='tx1', codon='AAA', consequence='missense_variant', impact='MODERATE'),
        dict(alt='A', transcript='tx2', codon=None, consequence='intron_variant', impact='MODIFIER')]
    s.root.set('data-annotation', json.dumps({'ref': 'C', 'alts': ['T', 'A'], 'relations': relations,
        'reference_codon': 'CAA', 'haplotype_codons': ['TCT', 'ACT', 'TGT', 'AGT']}))
    s.panel(48, 158, 1504, 592, 'A', '一条多 ALT 记录 → 两个 ALT × 两条转录本 = 四条注释关系',
            'chrA:330   REF=C   ALT=T,A；tx1 为外显子密码子 CAA（Gln），tx2 在此处为内含子')
    s.rect(89, 286, 245, 237, '#EAF0F5', r=12)
    s.text(211, 328, '同一 VCF 行', 23, C['blue'], 'middle', 700)
    s.text(211, 375, 'chrA:330', 25, C['ink'], 'middle', 600)
    s.text(211, 422, 'C → T, A', 27, C['blue'], 'middle', 700)
    s.text(211, 481, '按 Allele 分流', 20, C['muted'], 'middle')
    for y, alt, col in [(343, 'T', C['coral']), (519, 'A', C['teal'])]:
        s.path(f'M 334 405 L 369 405 L 369 {y+20} L 397 {y+20}', col, 2)
        s.rect(399, y, 132, 47, col, r=8)
        s.text(465, y+33, 'ALT='+alt, 23, 'white', 'middle', 700)
        for yy in [y-44, y+44]:
            s.path(f'M 531 {y+23} L 563 {y+23} L 563 {yy+24} L 592 {yy+24}', col, 2)
    for i, row in enumerate(relations):
        y = 285+i*88
        col = C['coral'] if row['impact'] == 'HIGH' else C['teal'] if row['impact'] == 'MODERATE' else C['blue']
        s.rect(595, y, 913, 75, '#F7EEEA' if row['impact'] == 'HIGH' else '#EDF3F4', r=10)
        s.text(616, y+32, f"{row['alt']} | {row['transcript']}", 24, col, weight=700)
        s.text(616, y+60, 'CAA→'+row['codon'] if row['codon'] else '内含子，无此密码子', 17, C['muted'])
        s.text(886, y+45, row['consequence'], 24, col, weight=600)
        s.text(1480, y+45, row['impact'], 22, col, 'end', 700)
    s.text(89, 670, '禁止整行 grep HIGH：HIGH 只属于 T|tx1，不能顺带错标 ALT=A。', 24, C['coral'], weight=700)
    s.text(89, 711, '四条注释关系 ≠ 四个独立变异；IMPACT 描述后果类别，MODIFIER 不等于生物效应更小。', 21, C['muted'])

    s.panel(48, 778, 906, 534, 'B', '同一单倍型：两个错义组合后可为同义',
            '密码子局部位置 1、2；两处替换须已证实处于 cis')
    rows = [('参考', 'TCT', 'Ser · 丝氨酸', C['ink']),
            ('仅第 1 位 T→A', 'ACT', 'Thr · 错义', C['blue']),
            ('仅第 2 位 C→G', 'TGT', 'Cys · 错义', C['blue']),
            ('两处顺式合并', 'AGT', 'Ser · 同义', C['teal'])]
    for i, (label, codon, aa, col) in enumerate(rows):
        y = 921+i*81
        s.text(88, y+28, label, 22, col, weight=600)
        bases(s, 377, y, codon, C, step=59,
              highlight=() if i == 0 else (0,) if i == 1 else (1,) if i == 2 else (0, 1))
        s.line(577, y+19, 626, y+19, col, 2, arrow=True)
        s.text(654, y+28, aa, 25, col, weight=700)
    s.text(89, 1270, '先保留相位与组合序列，再判断蛋白后果。', 22, C['teal'], weight=600)

    s.panel(980, 778, 572, 534, 'C', '候选优先级：逐层补足证据',
            '筛选层级示意；宽度不表示真实候选数量')
    for i, (title, detail, w, col) in enumerate([
        ('注释后果', 'ALT / 转录本 / HGVSc / HGVSp', 488, C['blue']),
        ('表达 / 代表转录本', '组织相关性与转录本选择依据', 444, C['teal']),
        ('IGV 人工复核', '支持度、链偏倚与邻近 MNV', 400, C['ink']),
        ('实验验证', '功能、共分离或独立重复', 356, C['coral'])]):
        x = 1266-w/2
        y = 895+i*91
        s.rect(x, y, w, 71, '#EDF3F4' if i != 3 else '#F7EEEA', r=9)
        s.text(1266, y+29, title, 22, col, 'middle', 700)
        s.text(1266, y+56, detail, 17, C['muted'], 'middle')
        if i < 3:
            s.line(1266, y+74, 1266, y+87, C['muted'], 1.7, arrow=True)
    s.text(54, 1352, '交付候选表：组装版本与等位主键 + GT / DP / GQ / AD + 注释库版本与转录本规则 + 人工复核和验证证据。', 20, C['muted'])
    s.foot('HIGH / MODERATE / LOW / MODIFIER 不是因果性排行榜；本图密码子按标准遗传密码表解释，不代表已验证表型效应。')
    save_postprocessing(s)


def build_postprocessing_figures(SVG, C, axes):
    for draw in (vcf_logic, benchmark_regions, gene_model, annotation_triage):
        draw(SVG, C, axes)
