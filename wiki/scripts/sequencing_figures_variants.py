"""Chapter 04 teaching figures, using the shared SVG primitives (stdlib only).

All sequence alignments and evidence tracks are synthetic teaching examples.
PairHMM refers specifically to GATK HaplotypeCaller, not FreeBayes:
https://gatk.broadinstitute.org/hc/en-us/articles/35967605714075-HaplotypeCaller
https://github.com/freebayes/freebayes
"""
import math


def sequence(s, x, y, seq, col, step=38, highlight=(), fill='#EDF3F5'):
    """Editable bases with a common baseline; y is the text baseline."""
    for i, base in enumerate(seq):
        marked = i in highlight
        s.rect(x+i*step-14, y-24, 28, 33,
               '#F5E8E2' if marked else fill, r=5)
        s.text(x+i*step, y, base, 21, col if marked else '#25384B', 'middle', 600)


def variant_spectrum(SVG, C, axes):
    s = SVG('04-variant-spectrum-evidence-map.svg',
            '基因组变异全景：从碱基差异到染色体剂量',
            '尺度、变异类型与检测证据是三个维度；同一个事件可以同时属于多个类别', 1440)
    s.panel(48, 158, 1504, 690, 'A', '连续的尺度，交叠的类别',
            '横轴为事件跨度 / 长度的 log₁₀ 尺度；范围为概念示意，不是检出能力边界')
    X = lambda n: 400 + 133*math.log10(n)
    s.text(87, 289, '变异类别 / 解释维度', 19, weight=600)
    for n, label in [(1, '1 bp'), (10, '10 bp'), (50, '50 bp'), (1000, '1 kb'),
                     (100000, '100 kb'), (10000000, '10 Mb'), (100000000, '100 Mb+')]:
        xx = X(n)
        s.line(xx, 305, xx, 778, C['coral'] if n == 50 else C['grid'],
               1.5 if n == 50 else 1, dash='5 5' if n == 50 else '2 6')
        s.text(xx, 287, label, 17, C['coral'] if n == 50 else C['muted'], 'middle')
    s.line(X(1), 305, X(100000000), 305, C['muted'])
    rows = [
        ('SNV / MNV', '单碱基 / 邻近联合替换', 1, 5, C['teal'], False),
        ('Indel', '小插入 / 缺失：1–49 bp', 1, 49, C['blue'], False),
        ('STR / VNTR', '重复单元 2–100+ bp；总跨度可更大', 2, 100000, C['blue'], True),
        ('TE 插入', '人类示例：Alu ≈300 bp；LINE ≈6 kb', 300, 6000, C['coral'], False),
        ('SV', '≥50 bp：DEL / INS / INV / DUP / TRA', 50, 10000000, C['teal'], False),
        ('CNV / PAV', '剂量 / 序列有无；无统一长度下限', 1, 10000000, C['blue'], True),
        ('染色体非整倍体', '整条染色体的拷贝数异常', 10000000, 100000000, C['ink'], False),
    ]
    for i, (label, detail, lo, hi, col, dashed) in enumerate(rows):
        y = 353+i*62
        s.text(87, y, label, 21, col, weight=700)
        s.text(87, y+24, detail, 15, C['muted'])
        s.rect(X(lo), y-13, max(9, X(hi)-X(lo)), 24,
               '#E4EEEE' if col == C['teal'] else '#E7EEF4' if col == C['blue'] else '#F4E7E2', r=9)
        s.line(X(lo), y-1, X(hi), y-1, col, 4, dash='9 6' if dashed else None)
        for xx in (X(lo), X(hi)):
            s.circle(xx, y-1, 5, col, 'white', 1.5)
    s.text(X(50)+13, 777, '50 bp：操作分界，不是生物学断点', 17, C['coral'])
    s.text(87, 820, '类别不能相加：TE 插入可同时是 SV / PAV；大片段缺失可同时是 DEL / CNV。', 20, weight=600)

    s.panel(48, 874, 1504, 480, 'B', '从证据选择方法，而不是仅凭变异长度选工具',
            '下列为主要证据与常用工具示例；实际检测常融合多种信号，且依赖参考与模型适配')
    for x, label in [(87, '证据信号'), (550, '主要解释对象'), (1055, '平台与工具（示例）')]:
        s.text(x, 992, label, 18, C['muted'], weight=600)
    rows = [
        ('碱基堆叠 / 局部组装', 'SNV · MNV · 小 Indel', '短读长 / HiFi / ONT', 'bcftools · HaplotypeCaller · Clair3'),
        ('异常读对 / 分裂比对', 'DEL · INS · INV · DUP · TRA', '双端短读长为主', 'Manta · DELLY'),
        ('覆盖深度分段', '拷贝数变化 · 染色体剂量', 'WGS / WES（需匹配模型）', 'CNVnator · CNVkit'),
        ('长读长跨越 / 组装比较', 'SV · 重复扩增 · TE · PAV', 'HiFi / ONT；单倍型组装', 'Sniffles2 · cuteSV · SyRI'),
    ]
    for i, (evidence, target, platform, tools) in enumerate(rows):
        y = 1037+i*79
        s.line(84, y-27, 1517, y-27)
        s.rect(87, y-14, 6, 42, C['teal'] if i % 2 == 0 else C['blue'], r=3)
        s.text(109, y+4, evidence, 21, weight=600)
        s.text(550, y+4, target, 20, C['teal'])
        s.text(1055, y-1, platform, 18, weight=600)
        s.text(1055, y+27, tools, 17, C['muted'])
    s.foot('跨度条为概念范围；STR / VNTR 的重复单元长度不等于整个变异长度。Alu / LINE 为人类示例，不代表鸡的转座子谱。')
    s.save()


def pileup_assembly(SVG, C, axes):
    s = SVG('04-pileup-vs-local-assembly.svg',
            'Indel 旁的错配：逐列计数，还是重建完整单倍型？',
            '同一组含 3 bp 缺失的合成短 reads：错误坐标会制造假 SNV，局部单倍型可恢复一致解释', 1440)
    ref = 'GACTACGTACGTACGATC'
    alt = ref[:8]+ref[11:]
    assert ref[8:11] == 'ACG' and len(ref)-len(alt) == 3
    s.root.set('data-ref-sequence', ref)
    s.root.set('data-alt-sequence', alt)
    s.panel(48, 158, 1504, 500, 'A', '逐列 Pileup：错误比对会把缺失投影成相邻错配',
            '反例示意：4 条 read 均在缺失后不远处结束，错误地不留缺口，末端向前滑移')
    x, step = 244, 40
    s.rect(x+8*step-20, 280, 3*step, 275, '#F7EDE7', r=10)
    s.text(90, 325, 'REF', 20, weight=700)
    sequence(s, x, 325, ref, C['coral'], step, range(8, 11))
    for i, start in enumerate([0, 2, 1, 3]):
        y = 382+i*44
        s.text(90, y, f'read {i+1}', 19, C['muted'])
        # Exactly the same raw sequence is used in the resolved DEL haplotype.
        seq = ref[start:8]+ref[11:14]
        assert seq == alt[start:11]
        sequence(s, x+start*step, y, seq, C['coral'], step,
                 range(8-start, 11-start))
    for j, (a, b) in enumerate(zip(ref[8:11], ref[11:14])):
        xx = x+(8+j)*step
        label_x = 510+j*110
        s.path(f'M {xx} 552 L {xx} 565 L {label_x} 585', C['coral'], 1.5,
               marker_end='url(#arrCoral)')
        s.text(label_x, 618, f'{a}→{b}', 19, C['coral'], 'middle', 700)
    s.text(93, 610, '错误逐列解释', 20, C['coral'], weight=600)
    s.rect(1078, 280, 434, 324, '#F7EDE8', r=14)
    s.text(1102, 321, '真实事件：删除 ACG（3 bp）', 22, C['coral'], weight=700)
    s.text(1102, 371, '错位投影：A→T、C→A、G→C', 20)
    s.text(1102, 417, '3 列错配来自同一个缺失', 21, weight=600)
    s.text(1102, 464, '逐列独立打分可误报 3 个 SNV', 20, C['coral'])
    s.text(1102, 518, '图中是比对错误反例，', 18, C['muted'])
    s.text(1102, 552, '并非所有 Pileup 方法必然报错。', 18, C['muted'])

    s.panel(48, 684, 1504, 646, 'B', '局部重组装 + PairHMM：用整条候选解释 reads',
            '以 GATK HaplotypeCaller 为例；图为压缩 de Bruijn 路径示意，省略内部 k-mer 节点')
    s.text(88, 815, '① 活跃区提取 → ② 两条完整候选单倍型', 21, C['teal'], weight=600)
    # Same prefix and suffix, with two alternative unitig paths.
    s.rect(88, 912, 210, 63, '#E8EFF4', r=11)
    s.text(193, 951, 'GACTACGT', 24, C['ink'], 'middle', 600)
    s.rect(677, 912, 206, 63, '#E8EFF4', r=11)
    s.text(780, 951, 'TACGATC', 24, C['ink'], 'middle', 600)
    s.path('M 298 943 C 350 943 334 876 389 876 L 568 876 C 623 876 625 943 677 943', C['blue'], 3)
    s.rect(398, 854, 163, 45, '#E8EFF4', r=9)
    s.text(480, 885, 'ACG', 24, C['blue'], 'middle', 700)
    s.text(481, 842, 'REF 路径', 18, C['blue'], 'middle', 600)
    s.path('M 298 943 C 361 943 356 1020 425 1020 L 550 1020 C 621 1020 616 943 677 943', C['teal'], 4)
    s.text(481, 1060, 'DEL 路径：跳过 ACG', 21, C['teal'], 'middle', 600)
    s.text(88, 1124, '③ 对齐到参考，统一表示为 1 个缺失', 21, C['teal'], weight=600)
    for y, lab, seq in [(1177, 'REF', ref), (1226, 'DEL', ref[:8]+'–––'+ref[11:])]:
        s.text(89, y, lab, 20, weight=600)
        sequence(s, 245, y, seq, C['teal'], 34, range(8, 11))
    s.text(88, 1293, 'FreeBayes 也利用局部单倍型观测，但不采用图示的完整组装 + PairHMM 流程。', 18, C['muted'])

    s.rect(932, 804, 580, 445, '#EDF4F2', r=14)
    s.text(957, 846, 'PairHMM · read 对候选单倍型的似然', 22, C['teal'], weight=700)
    s.text(957, 882, 'P(read | H)；以下仅作相对大小示意', 18, C['muted'])
    for xx, text in [(960, '原始 read'), (1185, 'REF'), (1393, 'DEL')]:
        s.text(xx, 931, text, 19, C['muted'], 'middle' if xx > 960 else 'start')
    for i in range(4):
        y = 976+i*45
        s.line(956, y-25, 1484, y-25)
        s.text(960, y, f'read {i+1}', 19)
        s.text(1185, y, '较低', 20, C['muted'], 'middle')
        s.text(1393, y, '较高', 20, C['teal'], 'middle', 600)
    s.line(1221, 1130, 1221, 1158, C['teal'], 2, arrow=True)
    s.text(1221, 1196, 'REF = TACG  →  ALT = T', 25, C['teal'], 'middle', 700)
    s.text(1221, 1229, '保留左锚 T；净删除 3 bp', 18, C['muted'], 'middle')
    s.foot('机制反例而非准确率承诺；真实复杂区仍可能组装失败。似然面板为定性示意，不是实际运行 PairHMM 的数值。')
    s.save()


def binomial_probabilities(n):
    return [math.comb(n, k)/2**n for k in range(n+1)]


def mnv_ab(SVG, C, axes):
    s = SVG('04-mnv-phasing-and-ab.svg',
            '相位决定蛋白后果，深度决定等位平衡的波动',
            '左：同样两处碱基替换，不同相位产生不同密码子；右：独立二倍体杂合 reads 的精确二项分布', 1230)
    s.panel(48, 158, 720, 954, 'A', 'MNV：必须按单倍型解释后果',
            '示例为编码正链密码子；两处替换分别在第 2、3 位')
    s.rect(81, 278, 654, 103, '#EAF0F4', r=13)
    s.text(103, 320, '参考', 20, C['muted'])
    sequence(s, 269, 342, 'TGG', C['blue'], 46)
    s.text(447, 342, 'Trp · 色氨酸', 23, weight=600)
    s.text(88, 434, '反式：两个替换分居两条同源染色体', 22, C['coral'], weight=700)
    for y, lab, seq, consequence, marked in [
        (493, '单倍型 1', 'TAG', 'Stop · 提前终止', (1,)),
        (555, '单倍型 2', 'TGC', 'Cys · 半胱氨酸', (2,))]:
        s.text(103, y, lab, 19)
        sequence(s, 287, y, seq, C['coral'], 46, marked)
        s.text(464, y, consequence, 21, C['coral'] if seq == 'TAG' else C['ink'], weight=600)
    s.line(87, 602, 731, 602)
    s.text(88, 655, '顺式：同一条染色体携带 G→A 与 G→C', 22, C['teal'], weight=700)
    for y, lab, seq, consequence, marked in [
        (717, '单倍型 1', 'TAC', 'Tyr · 酪氨酸', (1, 2)),
        (779, '单倍型 2', 'TGG', 'Trp · 色氨酸', ())]:
        s.text(103, y, lab, 19)
        sequence(s, 287, y, seq, C['teal'], 46, marked)
        s.text(464, y, consequence, 21, C['teal'], weight=600)
    s.rect(81, 842, 654, 153, '#F6ECE7', r=13)
    s.text(103, 880, '未定相、拆分注释可误报终止 / LoF', 23, C['coral'], weight=700)
    s.text(103, 923, '顺式 TAC 为错义；不存在 TAG 中间翻译产物。', 20)
    s.text(103, 964, '两处杂合 SNV 的未定相记录本身不能区分顺反式。', 18, C['muted'])
    s.text(408, 1061, '先定相 → 合并 MNV → 功能注释', 23, C['teal'], 'middle', 700)

    s.panel(794, 158, 758, 954, 'B', 'AB：真实杂合子也会抽样偏斜',
            'K ∼ Binomial(n, 0.5)；AB = K/n；假设 reads 独立')
    for xx, n, col, dash in [(838, 10, C['coral'], '7 4'), (1165, 30, C['teal'], None)]:
        s.line(xx, 286, xx+35, 286, col, 3, dash=dash)
        s.circle(xx+17, 286, 4, col)
        s.text(xx+49, 293, f'n = {n}×', 21, col, weight=700)
    X, Y = axes(s, 888, 390, 578, 360, [0, .2, .5, .8, 1], [0, .1, .2, .3],
                1, .3, '观测 ALT 比例 AB（0–1）', '离散概率 P(K=k)')
    for lo, hi, fill in [(0, .2, '#F6EAE4'), (.2, .8, '#EAF2EF'), (.8, 1, '#F6EAE4')]:
        s.rect(X(lo), Y(.3), X(hi)-X(lo), 360, fill, r=0, opacity='.65')
    for ab in [.2, .8]:
        s.line(X(ab), Y(.3), X(ab), Y(0), C['coral'], 1.3, dash='5 5')
    s.text(X(.5), 423, '0.2–0.8 参考窗口', 19, C['teal'], 'middle', 600)
    for n, col, dash in [(30, C['teal'], None), (10, C['coral'], '7 4')]:
        ps = binomial_probabilities(n)
        s.poly([(X(k/n), Y(p)) for k, p in enumerate(ps)], col, 2.5, stroke_dasharray=dash)
        for k, p in enumerate(ps):
            s.line(X(k/n), Y(0), X(k/n), Y(p), col, .9)
            s.circle(X(k/n), Y(p), 4 if n == 10 else 2.8, col, 'white', 1)
        tail = sum(p for k, p in enumerate(ps) if 5*k <= n or 5*k >= 4*n)
        s.root.set(f'data-ab{n}-tail', f'{tail:.15g}')
    exact = binomial_probabilities(10)[5]
    s.root.set('data-ab10-balanced', f'{exact:.15g}')
    s.text(836, 856, f'10×：恰好 5:5 仅 {100*exact:.1f}%', 23, C['coral'], weight=700)
    for i, (n, col) in enumerate([(10, C['coral']), (30, C['teal'])]):
        tail = sum(p for k, p in enumerate(binomial_probabilities(n)) if 5*k <= n or 5*k >= 4*n)
        yy = 899+i*78
        s.rect(832, yy, 680, 62, '#F6ECE7' if n == 10 else '#E8F2EF', r=11)
        s.text(853, yy+40, f'{n}×：AB ≤0.2 或 ≥0.8', 21, col, weight=600)
        s.text(1487, yy+40, f'{100*tail:.1f}%' if n == 10 else f'{100*tail:.2f}%', 27, col, 'end', 700)
    s.text(836, 1080, '风险概率含边界；固定硬阈值会丢失真实杂合子。', 18, C['muted'])
    s.foot('右图点为精确离散 PMF，连线仅引导视线；窗口不是可靠性保证。真实 AB 还受参考偏倚、拷贝数与污染等影响。')
    s.save()


def gvcf_joint(SVG, C, axes):
    s = SVG('04-gvcf-joint-genotyping.svg',
            '联合分型：没有变异记录，究竟是参考还是没测到？',
            'chr1:101–150 的合成例子；121 位 REF=A。普通变异型 VCF 不保留完整的非变异位点证据', 1440)
    s.panel(48, 158, 1504, 290, 'A', '相同参考区间，三种不同的证据状态',
            '仅标出示例位点，其余参考碱基省略；横向位置按参考坐标排列')
    X = lambda pos: 407+(pos-101)*13
    for pos in [101, 121, 150]:
        xx = X(pos)
        s.text(xx, 281, str(pos), 17, C['muted'], 'middle')
        s.line(xx, 290, xx, 426, C['grid'], 1, dash='3 5')
    for i, (name, summary, col) in enumerate([
        ('样本 A', '121：A/G 杂合', C['blue']),
        ('样本 B', '全区间：24× 高质量参考', C['teal']),
        ('样本 C', '121 附近：0× 深度脱落', C['coral'])]):
        yy = 326+i*47
        s.text(89, yy+6, name, 21, col, weight=700)
        if i == 2:
            s.rect(X(101), yy-9, X(117)-X(101), 15, '#D9E5EC', r=3)
            s.rect(X(125), yy-9, X(150)-X(125), 15, '#D9E5EC', r=3)
            s.line(X(117), yy-2, X(125), yy-2, C['coral'], 2, dash='4 4')
        else:
            s.rect(X(101), yy-9, X(150)-X(101), 15, '#BBD5D1' if i == 1 else '#C5D5E3', r=4)
            if i == 0:
                s.circle(X(121), yy-2, 12, C['blue'], 'white', 2)
                s.text(X(121), yy+4, 'G', 14, 'white', 'middle', 700)
        s.text(1122, yy+6, summary, 21, col, weight=600)

    s.panel(48, 474, 732, 610, 'B', '普通 VCF + bcftools merge',
            '问题来自输入仅含变异记录；合并本身不会补回证据')
    for i, (sample, record, col) in enumerate([
        ('A', '121  A→G   GT=0/1', C['blue']),
        ('B', '121 无变异记录', C['muted']),
        ('C', '121 无变异记录', C['muted'])]):
        yy = 609+i*55
        s.rect(86, yy-27, 650, 43, '#EAF0F4' if i == 0 else '#F0F2F3', r=8)
        s.text(106, yy, sample, 21, col, weight=700)
        s.text(169, yy, record, 21, col)
    s.line(411, 751, 411, 778, C['muted'], 2, arrow=True)
    s.text(88, 819, '合并后 chr1:121', 21, weight=700)
    for i, (sample, gt, col) in enumerate([('A', '0/1', C['blue']), ('B', './.', C['muted']), ('C', './.', C['muted'])]):
        xx = 163+i*224
        s.rect(xx-68, 847, 136, 76, '#EAF0F3', r=10)
        s.text(xx, 875, sample, 18, col, 'middle', 600)
        s.text(xx, 909, gt, 26, col, 'middle', 700)
    s.rect(86, 952, 650, 99, '#F6ECE7', r=12)
    s.text(108, 988, '误区：把所有 ./. 直接填为 0/0', 23, C['coral'], weight=700)
    s.text(108, 1028, 'B 与 C 无法区分；C 的 0× 盲区被伪造为参考。', 19, C['coral'])

    s.panel(806, 474, 746, 610, 'C', 'GVCF 参考置信信息 → 联合分型',
            '保留参考块与 <NON_REF> 的似然，再按队列等位重估')
    s.text(844, 608, 'A', 22, C['blue'], weight=700)
    s.text(895, 608, '121：A → G,<NON_REF>；GT=0/1', 21, C['blue'])
    s.rect(837, 638, 684, 97, '#E7F1EE', r=11)
    s.text(855, 671, 'B   101–150：高置信参考块', 22, C['teal'], weight=600)
    s.text(855, 712, 'END=150 · DP=24 · GQ=40', 22, C['teal'])
    s.text(844, 779, 'C   121 附近 DP=0 → 保留缺失', 22, C['coral'], weight=600)
    s.text(844, 821, '<NON_REF>：未明确替代等位的似然占位', 19, C['muted'])
    s.line(1178, 839, 1178, 864, C['teal'], 2, arrow=True)
    for i, (sample, gt, col) in enumerate([('A', '0/1', C['blue']), ('B', '0/0', C['teal']), ('C', './.', C['coral'])]):
        xx = 924+i*253
        s.rect(xx-65, 880, 130, 76, '#E8F1EF' if i == 1 else '#EAF0F3', r=10)
        s.text(xx, 907, sample, 18, col, 'middle', 600)
        s.text(xx, 942, gt, 26, col, 'middle', 700)
    s.text(844, 1002, 'HaplotypeCaller → GenomicsDBImport → GenotypeGVCFs', 18, C['teal'])
    s.text(844, 1042, 'DeepVariant / Clair3 GVCF → GLnexus（匹配配置）', 18, C['muted'])

    s.panel(48, 1110, 1504, 230, 'D', '统一等位列表时，基因型数字也要随之重编码',
            '同一位置新增样本 D 的 T 等位后，第二个 ALT 的索引为 2；AD / PL 也须与等位集合协调')
    s.text(88, 1253, 'A：A→G  0/1     D：A→T  0/1', 24, weight=600)
    s.line(650, 1245, 747, 1245, C['teal'], 2.5, arrow=True)
    s.text(794, 1253, 'ALT=G,T    A：0/1    D：0/2', 26, C['teal'], weight=700)
    s.text(88, 1311, '重编码也可由 bcftools merge 完成；联合分型的额外价值是利用参考置信信息重新推断基因型。', 20, C['muted'])
    s.foot('示例块的 DP / GQ 为给定教学值，非实际测序结果；缺失判定须结合覆盖与置信信息，不能仅凭缺行或群体先验补为参考。')
    s.save()


def build_variant_figures(SVG, colors, axes):
    for build in (variant_spectrum, pileup_assembly, mnv_ab, gvcf_joint):
        build(SVG, colors, axes)
