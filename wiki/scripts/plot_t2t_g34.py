#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 12 Chapters 03–04."""

from argparse import ArgumentParser
from pathlib import Path
import sys

sys.dont_write_bytecode = True

from plot_t2t_g12 import T2TSVG
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, pair,
)

OUT = ROOT / '12-T2T基因组与图泛基因组/assets'


def dorado_mm_ml():
    s = T2TSVG('12-03-nanopore-dorado-mm-ml-0to255.svg',
               '长读长原生修饰编码：ONT Dorado / HiFi 动力学与 BAM MM/ML 标签规范',
               '跳过亚硫酸盐化学断链直接从原生电信号读出 5mCG/5hmCG/6mA，封装入 MM（跳隔）与 ML（0–255）字段', 920)
    pair(s, 678,
         ('标准 BAM MM / ML (0–255) 编码解剖与转码陷阱', 'p_mod ≈ ML / 255（例：0.80 概率对应 ML = 204）'),
         ('区分 5mC 与 5hmC 联合模型及全链防标签丢失规则', 'samtools fastq -T "*" | minimap2 -y：杜绝转格式把标签丢光！'))

    smart_card(s, 78, 266, 678, 178, SKY, '原位信号直接解码（未扩增 Native DNA 上机）',
               ('• ONT Dorado：纳米孔阻塞离子流波动直接调用 5mCG_5hmCG / 6mA；',
                '• PacBio HiFi kinetics：聚合酶停顿间隔时间（IPD）推算单分子 CpG 修饰。'), BLUE)
    smart_card(s, 78, 462, 678, 184, MINT, 'SAM / BAM 标准修饰标签双字段协同机制',
               ('• MM:Z:C+m?,2,0,5;  指定修饰碱基链向及连续“跳过未修饰同碱基数目”；',
                '• ML:B:C,230,210,18;  严格按 unsigned byte 0–255 存概率（ML = 204 ⇒ p = 0.80）。'), TEAL)
    smart_card(s, 78, 664, 678, 150, PALE, '不篡改标准序列字符 SEQ',
               ('SEQ 字段仍旧纯洁保持 A/C/G/T 四字母，完全兼容全部现有比对器与索引生态。',), MUTED)

    smart_card(s, 842, 266, 678, 184, ROSE, '致命工程事故：重比对转 FASTQ 时把 MM / ML 丢光！',
               ('老旧管道若运行常规 samtools fastq 再 minimap2，由于默认丢弃所有辅助 Tag，修饰瞬间归零！',
                '合规全链保留命令：samtools fastq -T "*" mod.bam | minimap2 -y -ax map-ont ref.fa -'), CORAL)
    smart_card(s, 842, 468, 678, 174, SAND, '5mC vs 5hmC 上下文千万不可混为一谈',
               ('运行 Dorado 5mCG_5hmCG 联合模型会同时输出 C+m 与 C+h；',
                '大脑神经元与胚胎细胞富含活跃去甲基化中间态 5hmC，下游汇总必单独切开计算。'), GOLD_INK)
    smart_card(s, 842, 660, 678, 154, MINT, '严禁拿 PCR 扩增普通 DNA 强跑内源修饰提取',
               ('PCR 扩增已洗掉一切体内真实甲基；在纯 PCR 产物跑 Dorado 正好用作 1–2% 噪声阴性对照。',), TEAL)

    s.foot('定量比例：204 / 255 = 0.8000；全流程参见 ONT Dorado 与 SAMtags 规范。')
    return s.save(dict(
        ml_scale_max=255, example_prob=0.80, example_ml=204,
        required_preserve_flags=['samtools fastq -T "*"', 'minimap2 -y'],
        contexts=['5mC (C+m)', '5hmC (C+h)', '6mA (A+a)'],
    ))


def modkit_phased_asm():
    s = T2TSVG('12-03-modkit-pileup-and-phased-asm.svg',
               '碱基修饰汇总 modkit pileup 与深入暗区的单倍型特异甲基化 ASM',
               '利用几十 kb 长读段携带的 HP=1/2 标签穿越重复盲区，测定父母源印记与着丝粒 CDR 凹谷', 920)
    pair(s, 678,
         ('modkit pileup 阈值处理与 --partition-tag HP 拆分', '过滤阈值 0.80 (ML≥204) 生成分相母/父源 bedMethyl'),
         ('深入 WGBS 无法映射重复区与着丝粒 CDR 发现', '长读段锚定邻近杂合 SNP 将全印记区与重复段一并分相'))

    smart_card(s, 78, 266, 678, 184, SKY, 'modkit pileup 典型防混算合规指令',
               ('modkit pileup aligned_haptagged.bam out_dir/ --ref T2T_CHM13.fa \\',
                '  --cpg --combine-strands --partition-tag HP --filter-threshold 0.80',
                '直接按 HP=1 与 HP=2 输出互不混杂的两套分相 bedMethyl。'), BLUE)
    smart_card(s, 78, 468, 678, 166, SAND, '自动阈值估计陷阱（Auto-thresholding vs 显式 0.80）',
               ('注意检查默认 10% 低置信丢弃分布：跨低覆盖深度对比组间时，须手动锁死统一阈值',
                '避免高深度组与低深度组因为分位点微漂造成统计假偏移。'), GOLD_INK)
    smart_card(s, 78, 652, 678, 162, PALE, '正负链合并口径（--combine-strands）',
               ('仅针对对称 CpG 双链合并覆盖；分析非对称 CHG/CHH 或 6mA 时严禁随便合并正负链。',), MUTED)

    smart_card(s, 842, 266, 678, 174, MINT, '突破短读长盲区 1：印记制御区（ICR）与 X 失活分相 ASM',
               ('几十 kb 读段只要顺带路过附近杂合 SNP，就能把纯合重复或长距离控制区归入父源或母源，',
                '清晰测得单拷贝高甲基沉默 vs 另一拷贝低甲基活跃（Allele-Specific Methylation）。'), TEAL)
    smart_card(s, 842, 458, 678, 178, SKY, '突破短读长盲区 2：CHM13 着丝粒低甲基化凹谷（CDR）',
               ('T2T-CHM13 依靠原生 5mC 图谱在原本“全不可比对”的着丝粒活跃 HOR 内核发现明显低甲基化谷',
                '（Centromere Dip Region, CDR），精准标志动粒 CENP-A 组装位点（Gershman 2022）。'), BLUE)
    smart_card(s, 842, 654, 678, 160, ROSE, '参考协调一致警告',
               ('在传统 GRCh38 跑 modkit 完全漏掉 200 Mb 新暗区；涉及着丝粒/rDNA 务必映射至配对 T2T 个人组装！',), CORAL)

    s.foot('Gershman et al., Science 2022 (CHM13 CDR 发现); modkit 参数基于 ONT 官方工具链规范。')
    return s.save(dict(
        tool='modkit pileup',
        partition_tag='HP',
        threshold=0.80,
        discoveries=['Allele-Specific Methylation (ASM)', 'Centromere Dip Region (CDR)'],
    ))


def fiberseq_dual_read():
    s = T2TSVG('12-03-fiberseq-6ma-and-5mc-cooccupancy.svg',
               'Fiber-seq 染色质纤维测序：单分子同测内源 5mC 与外源 6mA 足迹',
               '体外 Hia5 酶为核小体间隙“盖章” 6mA，单条几十 kb 长链直看顺式协同与着丝粒可及性；必配 WGA 阴性对照', 920)
    pair(s, 678,
         ('Fiber-seq（Stergachis 实验室, Science 2020）工作原理', '保留核小体结构体外盖章 → 一条单分子输出双重表观轨迹'),
         ('超越常规 ATAC-seq 的分子尺度洞察与 WGA 阴性红线', '告别跨细胞均质化平均，直接验证同一染色质链协同开关'))

    smart_card(s, 78, 266, 678, 174, SKY, '第一步：核小体完整下用外源 6mA 转移酶（Hia5）盖章',
               ('被核小体 (~147 bp) 或转录因子紧紧抱住的 DNA 酶无法接近；',
                '裸露开放区及调控连接区腺嘌呤（A）被密密麻麻涂上外源 6mA 印记作为可及性足迹。'), BLUE)
    smart_card(s, 78, 458, 678, 174, MINT, '第二步：提纯超长裸 DNA 上机并行读取双重修饰',
               ('在同一条几万 bp 长单分子序列上，同步检出：① 体内原生 CpG 5mC（沉默状态）与',
                '② 体外人为印记 6mA 核小体足迹图谱（开放调控窗口）！'), TEAL)
    smart_card(s, 78, 650, 678, 164, PALE, '穿透人类 10% 难比对暗区',
               ('完美落入同源旁系基因复制段与着丝粒核心内部，定位真正在物理上裸露结合蛋白的单个调控原件。',), INK)

    smart_card(s, 842, 266, 678, 174, MINT, '直接辨析“细胞群体均值幻觉” vs “单分子协同（Co-occupancy）”',
               ('常规 ATAC 只能测出“50% 启动子开 + 50% 增强子开”，无法得知是不是在同一条分子上协同打开；',
                'Fiber-seq 在同一条单链上一眼判定它们到底共占有（Co-occupied）还是相互排斥。'), TEAL)
    smart_card(s, 842, 458, 678, 184, ROSE, '致命假阳性红线：必配 PCR 扩增无修饰阴性对照（WGA）！',
               ('不管测序平台电信号还是酶动力学，邻近序列上下文噪音总会制造约 1%–2% 的虚假 6mA 背景；',
                '任何低丰度修饰比例发现或新建阈值，未跑 WGA 全基因组扩增阴性基线校准均不可信！'), CORAL)
    smart_card(s, 842, 660, 678, 154, SAND, '实验质控自检',
               ('计算外源酶盖章效率曲线（核小体 ~147 bp 周期性排布波峰强度）验证体外反应适中无过消化。',), GOLD_INK)

    s.foot('Stergachis et al., Science 2020 (368:1449–1454); 同分子双修饰直读推动单分子表观进入重复暗区。')
    return s.save(dict(
        method='Fiber-seq', reference='Stergachis et al., Science 2020',
        enzyme='Hia5 (exogenous 6mA methyltransferase)',
        nucleosome_footprint_bp=147,
        background_false_positive_pct=[1, 2],
        requires_wga_negative_control=True,
    ))


def gfa_and_refbias():
    s = T2TSVG('12-04-pangenome-gfa-rgfa-and-refbias.svg',
               '告别单一参考偏倚：泛基因组变异图格式 GFA 与 rGFA 坐标系',
               '单线性参考丢弃大插入与发散免疫簇；GFA 用 S/L/W/P 表达分叉气泡，rGFA 用 SN/SO/SR 锚定回参考线', 920)
    pair(s, 678,
         ('线性参考偏倚（Reference Bias）如何遗漏功能序列？', '不含于单线参考的大插入读段惨遭丢弃或错误强制帖到旁系拷贝'),
         ('GFA v1 节点连边轨迹与 rGFA 稳定坐标系统', '同时实现多态无损收纳与原有参考基因定位无缝对照'))

    smart_card(s, 78, 266, 678, 174, ROSE, '线性参考局限：GRCh38 只是一位嵌合供体的单向铁轨',
               ('遇到群体里多态存在的 10 kb 新插入或超变区（如 HLA / KIR / 作物抗病 R 基因簇）：',
                '二代测序短读长无路可走而被直接抛弃为未比对（Unmapped），彻底屏蔽掉最关键多样性信号。'), CORAL)
    smart_card(s, 78, 458, 678, 174, MINT, '泛基因组图解法：同源主干共享 + 变异位置分化成气泡（Bubble）',
               ('• 共同序列存储 1 份为共享铁轨片段；',
                '• 遇到 SNP/DEL/大插入/倒位时分支出多条并行轨道，让来自任何个体的读段都能贴上归属单倍型！'), TEAL)
    smart_card(s, 78, 650, 678, 164, SKY, 'HPRC 实践发现（Liao 等, Nature 2023）',
               ('47 份人类二倍体组装就在 GRCh38 常染色质之外多出约 119 Mb 全新序列（约 90 Mb 源于 SV）。',), BLUE)

    smart_table(s, (842, 988, 1236, 1520), 270, 62,
                ('GFA 核心记录', '语法与存储承载内容', '对图泛基因组工具的关键意义'),
                [('S (Segment)', '节点编号与纯碱基序列片段', '图颗粒度越高、多态越多，S 节点越碎'),
                 ('L (Link)', '节点间 +/- 链有向连接边与 CIGAR', '反向链连接允许天然表示大片段倒位'),
                 ('W / P (路径)', '某单倍型有序经过的全部节点链', '建 GBWT 索引与区分真假单倍型的根本'),
                 ('rGFA 拓展标', '附加 SN(源)、SO(偏移)、SR(秩)', 'SR=0 标主参考，便于图与线性坐标互转')],
                color=BLUE, highlights=(2, 3), font_size=15)

    smart_card(s, 842, 594, 678, 220, SAND, '警惕无 Walk/Path 的纯拓扑 GFA 残缺图',
               ('某些早期简易图谱只输出 S 与 L 节点拓扑却没写进每个人造组装体的完整 P/W 单倍型行走路线：',
                '这会导致 10 个二等位气泡组合出 2¹⁰ = 1,024 条现实里从未存在过的嵌合假路径，直接拖爆下游比对！',), GOLD_INK)

    s.foot('HPRC 草案见 Liao et al., Nature 2023 (47 基因组, +119 Mb); GFA/rGFA 见 vg 与 minigraph 规范。')
    return s.save(dict(
        hprc_genomes=47, hprc_added_euchromatic_mb=119, hprc_sv_mb=90,
        gfa_records=['S', 'L', 'W_or_P', 'rGFA_SN_SO_SR'],
    ))


def minigraph_cactus_vs_pggb():
    s = T2TSVG('12-04-minigraph-cactus-vs-pggb-topology.svg',
               '两大建图流程交锋：Minigraph-Cactus vs PGGB（参考锚定 DAG vs 全比有环）',
               'Minigraph-Cactus 有向无环图极度适配人群坐标与 vg 比对；PGGB 全对全无偏构建完美消融参考先入偏倚', 920)
    pair(s, 678,
         ('Minigraph-Cactus（Nat Biotechnol 2024）', '参考主导渐进挂载：minigraph 大结构骨架 + Cactus 全碱基对齐'),
         ('PGGB（Nat Methods 2024）', 'wfmash 全对全映射 + seqwish + smoothxg 无参无偏图构建'))

    smart_table(s, (78, 240, 488, 756), 270, 62,
                ('比较核心维度', 'Minigraph-Cactus', 'PGGB'),
                [('构造驱动逻辑', '以指定主参考为树根渐进扩展', '全基因组所有个体两两互比无主参考偏见'),
                 ('结构与拓扑类型', '严格剪枝输出有向无环图 (DAG)', '原生允许倒位环 (Cycle) 与折叠对称串联'),
                 ('处理着丝粒能力', '通常裁剪极致卫星重复免建图崩', '可包全区，但超高同源易于局部成极复杂环'),
                 ('最适配生态场景', '人群重测序 vg giraffe / 标准 VCF 回投', '极多态区域拓扑解析、演化倒位精细剖析')],
                highlights=(0, 3), font_size=15)

    smart_card(s, 78, 594, 678, 220, SKY, '怎么在科研项目里做 Minigraph-Cactus vs PGGB 决策？',
               ('• 面向临床队列与大规模作物重测序分型：首选 Minigraph-Cactus（输出 .gbz 与可直出 VCF 完美对接 PanGenie/giraffe）；',
                '• 研究特定超高多态进化岛或全染色体无先入倒位重排结构：切用 PGGB + odgi 解剖真相！',), BLUE)

    steps_mc = [
        (268, 126, SKY, BLUE, 'Minigraph-Cactus 三阶管线（Hickey 等, 2024）',
         ('1. minigraph 吸纳 ≥50 bp SV 搭粗骨架 → 2. 底座回比填齐 SNP → 3. 裁剪高重复强保严格 DAG。',)),
        (412, 126, MINT, TEAL, 'PGGB 三阶管线（Garrison 等, 2024）',
         ('1. wfmash 全两两对齐 → 2. seqwish 诱导出全比对图 → 3. smoothxg 局部 POA 梳理与 GFAffix 压缩。',)),
        (556, 124, SAND, GOLD_INK, '切忌未分染色体全局硬混建图',
         ('多条近端着丝粒异源片段极易诱发错误跨染色体连接，务必先 Partition 分出同源染色体社区再各自建图！',)),
        (696, 118, PALE, MUTED, '核心工具引用',
         ('输出标准 gfa / gbz / odgi (.og) 多路互换，避免死锁在不可导出路径的单格式私有文件内。',)),
    ]
    for top, h, fill, ink, title, lines in steps_mc:
        smart_card(s, 842, top, 678, h, fill, title, lines, ink)

    s.foot('Hickey et al., Nat Biotechnol 2024 (Minigraph-Cactus); Garrison et al., Nat Methods 2024 (PGGB)。')
    return s.save(dict(
        minigraph_cactus=dict(dag=True, sv_min_bp=50, pipeline=['minigraph', 'Cactus', 'clip_repeats']),
        pggb=dict(reference_free=True, cycle_capable=True, pipeline=['wfmash', 'seqwish', 'smoothxg']),
    ))


def graph_cycles_odgi():
    s = T2TSVG('12-04-graph-cycles-and-coordinate-anchoring.svg',
               '图拓扑复杂度治理：倒位有环节点、“毛球坍塌”与 odgi 梳理',
               '将千份 99.9% 相同着丝粒折叠成单节点自环会让下游映射爆炸失灵；须按区间分区与 odgi 诊断清理', 920)
    pair(s, 678,
         ('为何“零压缩有环全囊括”有时变成比对性能噩梦？', '极端串联重复叠作自环节点（Hairball），令路径枚举呈指数爆破'),
         ('现代分区工程策略与 odgi 拓扑自检工具链', '常染色质进人群图谱，超同源着丝粒与短臂卫星隔离专研'))

    smart_card(s, 78, 266, 678, 174, ROSE, '“毛球坍塌”（Hairball）形成物理原理',
               ('当 50 个单倍型的着丝粒含有两万份几乎完全相同的 171 bp 单体却未做拷贝限制或剪枝：',
                'seqwish 把两万次串联全都塌进这同一个短短的环状节点，导致边连边出入度达上万次！'), CORAL)
    smart_card(s, 78, 458, 678, 174, SAND, '下游算法崩溃：无环假设失效 + 指数路径搜索',
               ('1. 许多把图强行投影回线性坐标系的工具碰到倒位反向自环立刻报错终止；',
                '2. 读段延伸遇到高入度枢纽被迫尝试天文数字级绕环路径，比对耗时暴涨千倍甚至内存溢出。'), GOLD_INK)
    smart_card(s, 78, 650, 678, 164, PALE, '合理图颗粒度裁剪权衡',
               ('建图并不是节点越少越好或环越完整越好——务必平衡局部表达忠实度与下游群体比对可用性。',), MUTED)

    smart_card(s, 842, 266, 678, 174, MINT, '策略 1：构建前同源染色体分群（Community Partition）',
               ('预先根据单拷贝直系锚点把整副组装拆按独立染色体分群（如拆为 chr1..chr22 各自建子图），',
                '杜绝异源近端短臂 rDNA 或边缘卫星错牵拉线。'), TEAL)
    smart_card(s, 842, 458, 678, 174, SKY, '策略 2：用 odgi sort / stats / viz 执行三维体检',
               ('• odgi stats -S 检查图节点总数、边数与总长度；',
                '• odgi sort 优化 1D 图上路径有序性并借助 odgi viz 一维展开条带图直观看清孤岛断链或大倒位！'), BLUE)
    smart_card(s, 842, 650, 678, 164, MINT, '策略 3：功能区 vs 超高拷贝分离研究',
               ('将常染色体多态区交给泛基因组图与 PanGenie 分型；超级重复区回归第 02 篇 StainedGlass 与独立拷贝定量。',), TEAL)

    s.foot('odgi 与 PGGB 工具生态详见 Guarracino / Garrison 等，专为超大规模多单倍型 1D/2D 拓扑分析优化。')
    return s.save(dict(
        topology_hazards=['hairball_self_loops', 'non_dag_inversion_cycles', 'cross_chromosome_rDNA_tangles'],
        odgi_commands=['odgi stats', 'odgi sort', 'odgi viz'],
    ))


FIGURES = (
    dorado_mm_ml,
    modkit_phased_asm,
    fiberseq_dual_read,
    gfa_and_refbias,
    minigraph_cactus_vs_pggb,
    graph_cycles_odgi,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='t2t-g34-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
