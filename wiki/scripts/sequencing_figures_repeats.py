"""Chapter 06 repeat-variant teaching figures; shared SVG primitives, stdlib only.

Sequences, read layouts and tool branches follow the chapter and figure brief.
All molecules and evidence tracks are synthetic; no performance is inferred.
"""
import json


def save_repeat(s):
    """Omit unused legacy gradient definitions; these four figures use flat fills."""
    defs = next(e for e in s.root if e.tag == 'defs')
    for element in list(defs):
        if element.tag == 'linearGradient':
            defs.remove(element)
    s.save()


def motif_blocks(s, x, y, units, C, step=61, height=35):
    """One editable label per complete, interrupted or partial motif."""
    for i, unit in enumerate(units):
        key = 'teal' if unit == 'CAG' else 'blue' if unit == 'CCG' else 'coral'
        s.rect(x+i*step, y, step-5, height, C[key], r=6)
        s.text(x+i*step+(step-5)/2, y+height/2+7, unit,
               19 if len(unit) == 3 else 18, 'white', 'middle', 600)


def flank(s, x, y, w, label, C):
    s.rect(x, y, w, 32, '#DFE8EF', r=6)
    s.text(x+w/2, y+23, label, 18, C['blue'], 'middle', 600)


def repeat_band(s, x, y, w, C, interruption=None):
    s.rect(x, y, w, 32, '#D1E6E1', r=5)
    for j in range(1, int(w/15)):
        s.line(x+j*15, y+5, x+j*15, y+27, '#98BFBA', 1)
    if interruption is not None:
        s.rect(x+w*interruption-6, y, 12, 32, C['coral'], r=2)


def str_structure(SVG, C, axes):
    s = SVG('06-str-interruptions-and-catalog.svg',
            'STR 等位基因：相同长度，不同内部结构',
            '阵列长度、完整 motif 数与最长纯段分别描述序列；循环移位和目录边界决定等位表示', 1440)
    alleles = [
        dict(label='(CAG)6', units=['CAG']*6, sequence='CAG'*6, array_bp=18, cag=6, longest=6, padding=0),
        dict(label='(CAG)3 CAA (CAG)2', units=['CAG']*3+['CAA']+['CAG']*2,
             sequence='CAG'*3+'CAA'+'CAG'*2, array_bp=18, cag=5, longest=3, padding=0),
        dict(label='(CAG)3 (CCG)3', units=['CAG']*3+['CCG']*3,
             sequence='CAG'*3+'CCG'*3, array_bp=18, cag=3, longest=3, padding=0),
        dict(label='(CAG)3 CA', units=['CAG']*3+['CA'], sequence='CAG'*3+'CA',
             array_bp=11, cag=3, longest=3, padding=0),
        dict(label='A(CAG)6', units=['CAG']*6, sequence='A'+'CAG'*6,
             array_bp=18, cag=6, longest=6, padding=1),
    ]
    s.root.set('data-alleles', json.dumps(alleles, ensure_ascii=False))
    s.panel(48, 158, 1504, 626, 'A', '三种计数，五种序列结构',
            '青绿：CAG；钢蓝：相邻 CCG；珊瑚：中断 / 末端残基 / padding。第 5 行的锚点不计入阵列。')
    for x, t in [(88, '等位序列'), (427, '内部 motif 模块'), (1003, '所示总长'),
                 (1202, '完整 CAG'), (1401, '最长纯段')]:
        s.text(x, 285, t, 19, C['muted'], 'middle' if x > 900 else 'start', 600)
    for i, a in enumerate(alleles):
        y = 329+i*83
        s.line(85, y-18, 1516, y-18)
        s.text(88, y+26, a['label'], 21, weight=600)
        motif_blocks(s, 427, y, a['units'], C)
        if a['padding']:
            s.rect(383, y, 32, 35, C['coral'], r=5)
            s.text(399, y+25, 'A', 19, 'white', 'middle', 700)
            s.text(427, y+58, 'A 为 VCF 锚点；阵列仍为 18 bp', 17, C['coral'])
        else:
            notes = ['纯重复', 'CAA 中断；最长纯段降至 3', '相邻 CCG 构成复合重复', 'CA：末端 2 bp 不完整单元']
            s.text(427, y+58, notes[i], 17, C['muted'] if i == 0 else C['coral'] if i in (1, 3) else C['blue'])
        total = len(a['sequence'])
        s.text(1003, y+27, f'{total} bp', 24, anchor='middle', weight=700)
        s.text(1202, y+27, str(a['cag']), 26, C['teal'], 'middle', 700)
        s.text(1401, y+27, f"{a['longest']} / {3*a['longest']} bp", 23, C['teal'], 'middle', 600)
    s.panel(48, 810, 732, 520, 'B', '同链循环移位 ≠ 新的重复家族',
            '周期性相同；有限阵列仍需同时核对起止坐标')
    nodes = [(231, 970, 'CAG'), (594, 970, 'AGC'), (413, 1125, 'GCA')]
    for x, y, label in nodes:
        s.rect(x-57, y-28, 114, 52, '#E1EEEE', r=12)
        s.text(x, y+7, label, 26, C['teal'], 'middle', 700)
    s.line(302, 968, 520, 968, C['teal'], 2, arrow=True)
    s.line(568, 1014, 469, 1095, C['teal'], 2, arrow=True)
    s.line(354, 1095, 255, 1014, C['teal'], 2, arrow=True)
    s.text(413, 1048, '起点平移 1 nt', 20, C['muted'], 'middle')
    s.text(88, 1213, '正链：CAGCAGCAG…', 23, C['teal'], weight=600)
    s.text(88, 1262, '反向互补：CTGCTGCTG…', 23, C['blue'], weight=600)
    s.text(88, 1302, '方向、相位与边界一起定义可比较的位点。', 18, C['muted'])
    s.panel(806, 810, 746, 520, 'C', '同一序列，两套目录边界',
            '示例为 0-based 半开区间；AL 仅统计目录内等位长度')
    motif_blocks(s, 857, 973, ['CAG']*3+['CCG']*3, C, step=100, height=40)
    s.text(857, 948, '100', 18, C['muted'])
    s.text(1157, 948, '109', 18, C['muted'], 'middle')
    s.text(1452, 948, '118', 18, C['muted'], 'end')
    for y, stop, label, value, col in [
        (1070, 1152, '目录 1：[100,109) · 仅 CAG', 'AL = 9 bp', C['teal']),
        (1188, 1452, '目录 2：[100,118) · CAG + CCG', 'AL = 18 bp', C['blue'])]:
        s.path(f'M 857 {y-21} V {y-5} H {stop} V {y-21}', col, 2)
        s.text(857, y+32, label, 20, col, weight=600)
        s.text(1490, y+75, value, 25, col, 'end', 700)
    s.text(857, 1302, '比较 AL 前：统一参考版本、目录、motif 与边界。', 18, C['muted'])
    s.root.set('data-catalog-lengths', '[9, 18]')
    s.foot('合成等位序列；最长纯段以完整 CAG 单元计。padding 属于 VCF 表示，不属于重复阵列；AL 的比较必须匹配目录。')
    save_repeat(s)


def str_reads(SVG, C, axes):
    s = SVG('06-str-short-vs-long-reads.svg',
            'STR 分型：短 reads 推断，长 reads 解析单倍型',
            '独特侧翼提供位点锚定；完整跨越决定能否直接观察阵列全长与内部中断', 1600)
    s.panel(48, 158, 732, 1316, 'A', '150 bp 短读长｜ExpansionHunter',
            'PCR-free WGS + JSON 目录；联合多类证据估计次数')
    s.panel(806, 158, 746, 1316, 'B', '15 kb HiFi｜TRGT',
            'HiFi + BED 目录；按跨越 reads 聚类等位共识')
    # A: the 60 bp and 300 bp arrays share the same 1.25 px / bp scale.
    s.text(88, 293, '60 bp 阵列：单条 150 bp read 可跨越', 22, C['teal'], weight=700)
    for x, w, lab in [(199, 112.5, 'L'), (386.5, 112.5, 'R')]:
        flank(s, x, 334, w, lab, C)
    repeat_band(s, 311.5, 334, 75, C)
    s.text(349, 319, '60 bp', 18, C['teal'], 'middle', 600)
    for y, x in [(411, 255.25), (445, 265.25)]:
        s.line(x, y, x+187.5, y, C['teal'], 6)
        s.circle(x, y, 4, C['blue']); s.circle(x+187.5, y, 4, C['blue'])
    s.text(88, 493, 'Spanning：左右独特侧翼 + 完整阵列', 20, C['teal'])
    s.line(88, 529, 738, 529)
    s.text(88, 579, '300 bp 扩增：150 bp read 无法完整跨越', 22, C['coral'], weight=700)
    flank(s, 139, 635, 92, 'L', C)
    repeat_band(s, 231, 635, 375, C)
    flank(s, 606, 635, 92, 'R', C)
    s.text(418.5, 618, '300 bp', 19, C['teal'], 'middle', 700)
    for x, y, col in [(171, 711, C['blue']), (482, 750, C['blue'])]:
        s.line(x, y, x+187.5, y, col, 6)
    s.text(88, 795, 'Flanking：锚定一侧；仅给出长度下限', 20, C['blue'])
    s.line(150, 853, 206, 853, C['blue'], 6, arrow=True)
    s.line(214, 853, 349, 853, C['muted'], 1.5, dash='4 5')
    s.line(357, 853, 544.5, 853, C['teal'], 6)
    s.text(178, 893, '唯一侧翼 mate', 17, C['blue'], 'middle')
    s.text(457, 893, 'IRR：150 bp 全在重复内', 17, C['teal'], 'middle')
    s.text(88, 941, 'IRR 需配对锚定；单独落在重复内不能定位。', 19, C['muted'])
    # Explicit graph branch and loop encode variable copy number.
    s.rect(88, 980, 650, 245, '#EDF4F3', r=12)
    s.text(110, 1017, '序列图 + 深度 + 插入片段分布', 22, C['teal'], weight=700)
    for x, lab, col in [(183, 'L', C['blue']), (413, 'CAG', C['teal']), (643, 'R', C['blue'])]:
        s.rect(x-45, 1073, 90, 43, col, r=10)
        s.text(x, 1102, lab, 22, 'white', 'middle', 700)
    s.line(232, 1094, 358, 1094, C['teal'], 2, arrow=True)
    s.line(462, 1094, 588, 1094, C['teal'], 2, arrow=True)
    s.path('M 438 1060 C 488 1019 338 1019 388 1060', C['teal'], 2,
           marker_end='url(#arrTeal)')
    s.text(413, 1177, '重复次数 CN + 置信区间', 23, C['teal'], 'middle', 700)
    s.text(88, 1281, '推断扩增 ≠ 完整测到扩增序列', 24, C['coral'], weight=700)
    s.text(88, 1326, '此短读长证据不能解析完整内部中断结构。', 20, C['muted'])
    s.text(88, 1383, '跨越条件：read 长度 ≥ 阵列 + 两侧有效锚。', 19, C['muted'])
    s.text(88, 1426, '此处 CN 为 motif 次数，不能当作 CNV 拷贝数。', 19, C['coral'])
    # B: distinct haplotype lengths and an explicit CAA interruption.
    s.text(846, 293, '单条 HiFi 同时跨过阵列并锚定 L / R', 22, C['teal'], weight=700)
    s.text(846, 335, '下方为局部展开；15 kb read 的其余序列省略。', 18, C['muted'])
    haplotypes = [dict(al=300, cag=100, caa=0), dict(al=330, cag=109, caa=1)]
    s.root.set('data-haplotypes', json.dumps(haplotypes))
    for i, (y, length, motif_count, interrupted) in enumerate([
        (408, 300, 100, False), (710, 330, 109, True)]):
        s.text(846, y, f'单倍型 {i+1}', 22, C['blue'] if i == 0 else C['teal'], weight=700)
        start, end = 972, 972+length
        for j in range(3):
            yy = y+46+j*33
            s.line(860, yy+16, 1488, yy+16, C['blue'] if i == 0 else C['teal'], 3)
            flank(s, 873, yy, 85, 'L', C)
            repeat_band(s, start, yy, length, C, .51 if interrupted else None)
            flank(s, end+15, yy, 85, 'R', C)
        s.line(1160, y+153, 1160, y+176, C['teal'], 1.8, arrow=True)
        repeat_band(s, start, y+195, length, C, .51 if interrupted else None)
        s.text(846, y+221, '共识', 18, C['muted'])
        s.text(846, y+267, '(CAG)100' if i == 0 else '(CAG)55 CAA (CAG)54', 21, C['teal'], weight=600)
        if interrupted:
            s.text(1455, y+223, 'CAA', 20, C['coral'], 'middle', 700)
            s.line(start+length*.51+9, y+210, 1419, y+210, C['coral'], 1.4)
    s.rect(840, 1030, 678, 193, '#EAF1F4', r=12)
    for x, lab in [(864, '等位'), (1053, 'AL（bp）'), (1291, 'MC（CAG）')]:
        s.text(x, 1066, lab, 19, C['muted'], weight=600)
    for i, a in enumerate(haplotypes):
        yy = 1120+i*61
        s.text(864, yy, f'H{i+1}', 23, weight=700)
        s.text(1089, yy, str(a['al']), 25, C['teal'], 'middle', 700)
        s.text(1346, yy, str(a['cag']), 25, C['teal'], 'middle', 700)
    s.rect(840, 1260, 678, 183, '#F6ECE7', r=12)
    s.text(864, 1299, '极长扩增：短等位基因跨越抽样偏高', 23, C['coral'], weight=700)
    s.text(864, 1344, '长等位更易失去完整跨越支持；检查侧翼读段。', 19, C['muted'])
    s.text(864, 1384, '报告两条等位、支持数与置信度，保留未知状态。', 19, C['muted'])
    s.text(864, 1421, 'AL 不含 padding；MC 按目录 motif 定义读取。', 18, C['muted'])
    s.foot('合成序列与 read 布局；左侧阵列 / reads 使用相同 bp 比例，右侧为局部展开。是否可跨越还取决于有效锚、覆盖与比对。')
    save_repeat(s)


def te_signatures(SVG, C, axes):
    s = SVG('06-te-insertion-signatures.svg',
            '非参考 TE 插入：位置、家族与净长度需要不同证据',
            '非 LTR 反转录转座子的教学例子；TSD、poly(A) 与 5′ 截短并非所有 TE 的通用结构', 1480)
    s.root.set('data-te-lengths', json.dumps(dict(body=300, tsd=5, net_without_poly_a=305)))
    s.panel(48, 158, 1504, 590, 'A', '参考只有一份 q；插入后两侧各有一份 q',
            '结构示意不按比例；q = 5 bp，TE 主体 = 300 bp，poly(A) 额外长度记为 a')
    s.text(88, 318, '参考等位', 21, weight=700)
    flank(s, 281, 292, 170, 'L · 独特侧翼', C)
    s.rect(468, 292, 85, 32, C['coral'], r=6)
    s.text(510.5, 315, 'q', 21, 'white', 'middle', 700)
    flank(s, 570, 292, 170, 'R · 独特侧翼', C)
    s.text(510, 361, '5 bp', 18, C['coral'], 'middle')
    s.text(88, 442, '插入等位', 21, weight=700)
    flank(s, 281, 416, 170, 'L · 独特侧翼', C)
    s.rect(468, 416, 85, 32, C['coral'], r=6)
    s.text(510.5, 439, 'q', 21, 'white', 'middle', 700)
    s.rect(570, 416, 485, 32, C['teal'], r=6)
    s.text(812, 439, 'TE 主体 · 300 bp', 21, 'white', 'middle', 700)
    s.rect(1072, 416, 143, 32, '#E7E0D2', r=6)
    s.text(1143, 439, 'poly(A)', 20, C['ink'], 'middle', 600)
    s.rect(1232, 416, 85, 32, C['coral'], r=6)
    s.text(1274.5, 439, 'q', 21, 'white', 'middle', 700)
    flank(s, 1334, 416, 170, 'R', C)
    for xx in [510.5, 1274.5]:
        s.line(xx, 462, xx, 496, C['coral'], 1.6)
    s.line(510.5, 496, 1274.5, 496, C['coral'], 1.6)
    s.text(893, 535, 'TSD：两端序列相同；相对参考仅额外增加一份 q', 21, C['coral'], 'middle', 600)
    s.rect(88, 578, 1425, 134, '#EDF4F2', r=12)
    s.text(111, 618, '不计 poly(A)：ΔL = 300 + (2 − 1) × 5 = 305 bp', 28, C['teal'], weight=700)
    s.text(111, 665, '计入尾长 a 时：ΔL = 305 + a bp。整合结果前，核对软件报的是主体长还是净插入长。', 21, C['muted'])
    s.panel(48, 774, 732, 589, 'B', '定位与家族：两侧接缝 + 配对锚定',
            '钢蓝：独特侧翼；青绿：匹配 TE 序列；虚线：配对关系')
    s.text(88, 900, '① 双侧接缝分裂读段', 22, weight=700)
    for x, labels in [(105, ('L', 'TE')), (435, ('TE', 'R'))]:
        for j, lab in enumerate(labels):
            col = C['teal'] if lab == 'TE' else C['blue']
            s.rect(x+j*127, 933, 124, 32, col, r=4)
            s.text(x+j*127+62, 956, lab, 20, 'white', 'middle', 700)
        s.line(x+125.5, 919, x+125.5, 980, C['coral'], 1.5, dash='3 4')
    s.text(88, 1018, '独特侧翼定坐标；TE 片段定家族。', 20, C['muted'])
    s.line(88, 1051, 738, 1051)
    s.text(88, 1102, '② 异常读对', 22, weight=700)
    s.line(112, 1153, 215, 1153, C['blue'], 6, arrow=True)
    s.line(228, 1153, 506, 1153, C['muted'], 1.5, dash='5 5')
    s.line(635, 1153, 525, 1153, C['teal'], 6, arrow=True)
    s.text(164, 1196, 'L / R 唯一锚', 19, C['blue'], 'middle')
    s.text(579, 1196, 'TE 共识库', 19, C['teal'], 'middle')
    s.text(88, 1262, '仅有 TE 内部 read：不能定位到具体拷贝。', 20, C['coral'])
    s.text(88, 1314, '两侧接缝是否都被重建，应单独记录支持数。', 19, C['muted'])
    s.panel(806, 774, 746, 589, 'C', '结构完整性：检查 5′ 截短与 3′ 尾',
            '以 LINE-1 为例；家族归属不能证明全长或自主转座活性')
    s.text(848, 912, '全长共识', 20, C['muted'])
    s.text(1058, 912, '5′', 19, C['teal'])
    s.text(1484, 912, '3′', 19, C['teal'], 'end')
    s.line(1059, 945, 1482, 945, C['teal'], 8, arrow=True)
    s.text(848, 1022, '截短插入', 20, C['muted'])
    s.line(1059, 1051, 1234, 1051, C['coral'], 3, dash='5 5')
    s.line(1241, 1051, 1412, 1051, C['teal'], 8, arrow=True)
    s.rect(1426, 1035, 70, 32, '#E7E0D2', r=4)
    s.text(1461, 1058, 'A(n)', 18, C['ink'], 'middle')
    s.text(1146, 1103, '5′ 缺失', 19, C['coral'], 'middle')
    s.text(1360, 1103, '保留 3′ 端', 19, C['teal'], 'middle')
    s.rect(840, 1148, 678, 177, '#F6ECE7', r=12)
    s.text(863, 1190, '单侧接缝 ≠ 全长已被证实', 25, C['coral'], weight=700)
    s.text(863, 1235, '可定家族，仍需完整序列判断另一端与截短。', 20, C['muted'])
    s.text(863, 1280, '优先用跨越长 read / 局部组装还原完整插入。', 19, C['muted'])
    s.foot('300 bp 为净长度计算的教学值；下方 5′ 截短为独立 LINE-1 概念例。参考 TE 注释本身不代表样本间插入多态性。')
    save_repeat(s)


def workflow(SVG, C, axes):
    s = SVG('06-repeat-variant-workflow-map.svg',
            '重复区变异工作流：先分证据，再分解与归类',
            'STR 目录分型与全基因组 TE 检测并行；完整单倍型序列负责解析混合与嵌套插入', 1660)
    s.rect(330, 157, 940, 94, '#EAF1F4', r=14)
    s.text(800, 194, '原始观测：reads / 比对 / 新增插入序列', 26, anchor='middle', weight=700)
    s.text(800, 230, '统一参考版本、物种 TE 库与样本标识；记录覆盖与可调用区', 19, C['muted'], 'middle')
    s.path('M 800 254 V 274 H 414 V 294', C['teal'], 2, marker_end='url(#arrTeal)')
    s.path('M 800 274 H 1180 V 294', C['blue'], 2, marker_end='url(#arrow)')
    s.panel(48, 303, 732, 645, 'A', '已知位点 STR｜目录分型',
            '目录外位点不会自动成为新发现；目录需匹配参考坐标')
    s.panel(806, 303, 746, 645, 'B', '全基因组 TE｜发现插入证据',
            '位置依赖独特侧翼；家族依赖插入序列与匹配的 TE 库')
    for x, w, title, rows in [
        (82, 664, '短读长 · PCR-free + JSON', ['ExpansionHunter', 'CN：motif 次数 + 置信区间']),
        (82, 664, 'HiFi · BED 目录', ['TRGT', 'AL：bp；MC：motif 计数']),
        (840, 678, '短读长 · 接缝 / 异常读对', ['ngs_te_mapper2 / McClintock / xTea', '保留左右接缝与样本分型证据']),
        (840, 678, 'HiFi / ONT · 跨越 / 组装', ['xTea（匹配长读长模式）', '或 Sniffles2 → 完整 INS 序列', '→ RepeatMasker / BLAST → TE 家族'])]:
        long_branch = title.startswith(('HiFi ·', 'HiFi /'))
        y = 657 if long_branch else 423
        s.rect(x, y, w, 238 if long_branch else 202, '#EAF3F0' if x < 800 else '#EAF0F5', r=12)
        s.text(x+24, y+37, title, 22, C['teal'] if x < 800 else C['blue'], weight=700)
        s.line(x+w/2, y+51, x+w/2, y+76, C['muted'], 1.7, arrow=True)
        for j, label in enumerate(rows):
            s.text(x+24, y+117+j*44, label, 22 if j == 0 and x < 800 else 20,
                   C['ink'] if j == 0 else C['muted'], weight=700 if j == 0 else 400)
    s.text(106, 929, 'CN ≠ CNV 拷贝数；AL ÷ motif 长不能替代 MC。', 18, C['coral'])
    s.text(864, 929, '未重建插入序列时，不凭 <INS> 标签猜测 TE 家族。', 18, C['coral'])
    for x in [414, 1180]:
        s.line(x, 956, x, 983, C['muted'], 1.8, arrow=True)
    s.panel(48, 996, 1504, 302, 'C', '融合：全类型 SV + 靶向 STR + 插入序列 TE 注释',
            'TE 插进 STR，或 TE 的 poly(A) 自身扩增：先重建完整单倍型，再对序列逐段注释')
    segments = [('L', 110, C['blue']), ('STR', 250, C['teal']), ('TE', 350, C['ink']),
                ('poly(A) 扩增', 260, C['coral']), ('STR', 220, C['teal']), ('R', 110, C['blue'])]
    x = 124
    for label, w, col in segments:
        s.rect(x, 1124, w-8, 44, col, r=7)
        s.text(x+(w-8)/2, 1153, label, 21, 'white', 'middle', 600)
        x += w
    s.line(800, 1181, 800, 1205, C['teal'], 1.7, arrow=True)
    s.text(800, 1248, '完整序列 → STR / TE 分段 → 断点与序列比对 → 重叠记录去重 → 复合事件归类',
           23, C['teal'], 'middle', 700)
    s.panel(48, 1324, 1504, 231, 'D', '统一结果表：保留证据与未知状态',
            '断点 / TSD 区间 · 方向 · TE 家族与完整性 · STR 两条等位 · 接缝支持 · 样本基因型')
    s.rect(82, 1429, 900, 88, '#F6ECE7', r=11)
    s.text(106, 1464, '禁止把未做序列分解与去重的 SV、STR、TE 行数相加。', 24, C['coral'], weight=700)
    s.text(106, 1499, '同一个插入事件可以携带多个类别标签，统计前统一事件定义。', 19, C['muted'])
    s.rect(1006, 1429, 512, 88, '#EAF1F4', r=11)
    s.text(1262, 1466, '覆盖不足 → unknown / NA', 25, C['blue'], 'middle', 700)
    s.text(1262, 1501, '证据不足时不能强填“无插入 / 0”。', 19, C['muted'], 'middle')
    s.foot('工具名为正文给定的选型示例，不是性能排名；运行时须匹配平台模式、物种 TE 库、参考版本与软件字段定义。')
    save_repeat(s)


def build_repeat_figures(SVG, colors, axes):
    for build in (str_structure, str_reads, te_signatures, workflow):
        build(SVG, colors, axes)
