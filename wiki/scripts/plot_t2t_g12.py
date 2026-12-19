#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 12 Chapters 01–02."""

from argparse import ArgumentParser
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_spatial_g12 import audit, badge, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, SVG as StructSVG, axes, center, pair,
)

OUT = ROOT / '12-T2T基因组与图泛基因组/assets'
WHITE = '#FFFFFF'


class T2TSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def verkko_hifiasm():
    s = T2TSVG('12-01-t2t-assembly-verkko-and-hifiasm-ul.svg',
               'T2T 混合组装双重引擎：HiFi 构图 + ONT 超长读段穿环解结',
               '以 HiFi（15–20 kb, Q30）建造高精无歧义串图骨架，再投喂 ≥100 kb ONT Ultra-Long 贯穿大型串联重复', 920)
    pair(s, 678,
         ('为何仅靠单一测序技术无法做到染色体 T2T 零间隙？', 'HiFi 精但短于百万级卫星阵；ONT 超长但早年连续同聚物多'),
         ('两大主流 T2T 混合组装器：Verkko vs hifiasm --ul', '分别代表稀疏 DBG 先建骨架再穿过 vs 单倍型分相同步穿图'))

    smart_card(s, 78, 266, 678, 174, SKY, '第一阶段底盘：PacBio HiFi（15–20 kb, ≥Q30 / 99.9%）',
               ('凭借高单分子准确率区分仅有 0.1% 微小体细胞差异的旁系同源片段（SD）与着丝粒单倍型，',
                '输出绝大多数常染色质与分叉精准骨架（Unitig / Multiplex de Bruijn Graph）。'), BLUE)
    smart_card(s, 78, 458, 678, 174, MINT, '第二阶段破壁：ONT Ultra-Long（≥100 kb 物理跨桥）',
               ('把超长单分子读段直接对齐（GraphAligner / 直接映射）投射进高精度 HiFi 图谱中，',
                '从重复入口单义穿梭直达唯一出口，无需苛求 ONT 自身碱基完美即可物理打通几百 kb 闭环！'), TEAL)
    smart_card(s, 78, 650, 678, 164, PALE, '双模态互补阈值基准（典型 T2T 人类/植物配置）',
               ('推荐 ≥30× HiFi（15–20 kb, Q30）配比 ≥30× N50 ≥100 kb ONT Ultra-Long + 父母本或 Hi-C 分相信号。',), INK)

    smart_table(s, (842, 1020, 1272, 1520), 270, 64,
                ('主流引擎', '图构建与混合穿过机理', '典型生态与适用强项'),
                [('Verkko', 'MBG 构建稀疏 DBG + ONT 对图穿路径解绕', 'Rautiainen 等 2023；人类 T2T 旗舰标配'),
                 ('hifiasm --ul', '同步整合 HiFi 弦图 + UL + Hi-C/Trio 单倍型分相', 'Cheng 等 2024；端到端速度内存极优'),
                 ('单平台纯装', '只凭纯 HiFi 无法越过长过 20 kb 的同源串阵', '高频在着丝粒与 rDNA 断裂留 N 间隙')],
                color=TEAL, highlights=(0, 1), font_size=15)

    smart_card(s, 842, 608, 678, 206, ROSE, '千万别把旧版超长读段直接与短孤岛强行混拼',
               ('若 ONT Read N50 < 50 kb 或含大量嵌合低质量接头，强行接入串图只会诱导假桥错误，',
                '在组装前需过滤低质嵌合、核查超长段 ≥100 kb 有效覆盖厚度是否足以横跨最长重复块！'), CORAL)

    s.foot('Rautiainen et al., Nat Biotechnol 2023 (Verkko); Cheng et al., Nat Methods 2024 (hifiasm --ul)。')
    return s.save(dict(
        reads=dict(hifi_kb=[15, 20], hifi_q=30, ont_ul_kb=100),
        assemblers=['Verkko', 'hifiasm --ul'],
    ))


def phasing_switch_hamming():
    s = T2TSVG('12-01-haplotype-phasing-switch-vs-hamming.svg',
               '单倍型分相核心质控陷阱：Switch Error 极低却伴随 50% Hamming Error',
               '10,000 个杂合位点中间仅错切 1 次（Switch=0.01%），就能让后半段整条父/母源全盘倒反产生 50% 汉明误差', 920)
    pair(s, 678,
         ('两种完全不同维度的分相错配度量', '局部相邻跳变（Switch） vs 整条染色体全局归属误差（Hamming）'),
         ('Trio（父母本 k-mer）与 Hi-C（三维染色质接触）防翻车实战', 'yak / Merqury 联合评估：单靠极低 Switch 绝不代表真正全臂分相！'))

    smart_card(s, 78, 266, 678, 286, ROSE, '数值反差演示：10,000 杂合 SNP 中央发生 1 次跳变', (), CORAL)
    xp, yp = axes(s, 196, 356, 440, 126, (), [0, 25, 50], 3, 60, '', '分相错误率 (%)', xmin=0)
    s.rect(xp(0.8) - 44, yp(0) - 3, 88, 3, BLUE, r=2)
    center(s, xp(0.8), yp(0) - 18, '0.01% (1/9999)', 15, BLUE, 700)
    center(s, xp(0.8), yp(0) + 24, 'Switch Error', 15, INK, 700)
    s.rect(xp(2.2) - 44, yp(50), 88, yp(0) - yp(50), CORAL, r=5)
    center(s, xp(2.2), yp(50) - 12, '50% (5000/10000)', 15, CORAL, 700)
    center(s, xp(2.2), yp(0) + 24, 'Hamming Error', 15, INK, 700)

    smart_card(s, 78, 568, 678, 120, SAND, '物理直观图景：单点错切导致父源/母源在臂中段交换轨道',
               ('前半条 contig 归父源，跨过一次未桥接纯合长区间后整条后半段变成母源，局部只多 1 次 switch！',), GOLD_INK)
    smart_card(s, 78, 702, 678, 112, PALE, '判断全染色体真分相唯一铁律',
               ('必须同时报告 Switch Error 与 Hamming Error < 1%，严禁只报看似亮眼的 0.01% Switch 报喜不报忧。',), MUTED)

    smart_card(s, 842, 266, 678, 174, MINT, '黄金标准 Trio Binning（父母本短读长 k-mer 先导分舱）',
               ('收集双亲 WGS 抽取仅见于父方或母方特异性 k-mer（yak 计数），无需担心跨染色体物理长度，',
                '在整个基因组甚至高重复着丝粒边缘均可获得极低 Hamming Error（<0.5%）的真实双单倍体。'), TEAL)
    smart_card(s, 842, 458, 678, 174, SKY, '无双亲样本替代路线：同一细胞 Hi-C 染色质三维接触分相',
               ('依托同一条染色体内部顺式互作概率呈数个量级高于反式姐妹染色体的天然物理特性（hifiasm --h1/--h2），',
                '跨过几十 kb 纯合沙漠将同一整条长臂链锁至统一单倍体，克服双亲缺失难点。'), BLUE)
    smart_card(s, 842, 650, 678, 164, SAND, '注意无 Trio 无 Hi-C 的纯读段分相局限（HiFi-only）',
               ('没有长距离锚定时只能分出局部 phase block，N50 通常仅数百 kb，极易发生频繁翻相交换。',), GOLD_INK)

    s.foot('定量算例：10,000 het SNPs 发生 1 次 switch ⇒ 0.01% switch vs 50% hamming；用 yak/Merqury 核验。')
    return s.save(dict(
        phasing_example=dict(
            het_snps=10000, switches=1, misassigned_snps=5000,
            switch_rate_pct=0.01, hamming_error_pct=50.0,
        ),
        strategies=['Trio binning (yak)', 'Hi-C chromatin contact'],
    ))


def chm13_telomere_check():
    s = T2TSVG('12-01-chm13-200mb-and-telomere-check.svg',
               'CHM13v2.0 填补 GRCh38 约 200 Mb 暗区与 tidk 端粒双端闭环核验',
               '近 8% 被线性参考丢弃或留 N 缺口的卫星重复、近端短臂与 Y 异染色质得以现身，并用端粒基序检出端到端', 920)
    pair(s, 678,
         ('T2T-CHM13v2.0 新解锁约 200 Mb 真暗区版图（Nurk 2022）', '填满 GRCh38 长达 20 年全部着丝粒、p-arm rDNA 阵与段重复缺口'),
         ('tidk（Telomere Identification Toolkit）实操端到端核验', '从端粒 TTAGGG（脊椎动物）到植物 TTTAGGG 验证真无间隙'))

    smart_card(s, 78, 266, 678, 174, SKY, 'T2T-CHM13 填补 GRCh38 约 200 Mb（~8%）未解析区域构成',
               ('• 1–22 号染色体的全部着丝粒 α-卫星高阶重复阵与臂间大异染色质块（如 chr9 巨型异染色质）；',
                '• 5 条近端着丝粒染色体（chr13/14/15/21/22）整段短臂 rDNA 阵与随体区域（+ CHM13v2.0 配对完整 T2T-Y）。'), BLUE)
    smart_card(s, 78, 458, 678, 174, MINT, '为什么完全闭合的“Ns = 0”远不止美观数字？',
               ('以前大量致病关联基因簇（如免疫拷贝数变异与神经发育重复基座）就埋藏在这些断头序列与人造假拼接内，',
                '完整闭合意味着每条染色体成为一条物理连续碱基链，终结参考缺失诱导的比对假阴性。'), TEAL)
    smart_card(s, 78, 650, 678, 164, PALE, '工程基准对比',
               ('GRCh38.p14 仍残存上百 Mb 未定位锚段及大量 N 间隙；CHM13v2.0 实现全部常/性染色体 Ns = 0 全通。',), MUTED)

    smart_table(s, (842, 998, 1234, 1520), 270, 66,
                ('进化类群', '经典端粒重复基序', 'tidk search 关键查验标准'),
                [('脊椎动物 / 人类', '5\'-TTAGGG-3\' (CCCTAA)', '左端密集 CCCTAA，右端密集 TTAGGG'),
                 ('绝大多数植物', '5\'-TTTAGGG-3\' (拟南芥/水稻)', '用 tidk search -s TTTAGGG 验双端簇'),
                 ('间隙与假端排查', '核查非末端内部残留 (ITS)', '双端均见成簇端粒信号且内部 Ns = 0')],
                color=BLUE, highlights=(0, 1), font_size=15)

    smart_card(s, 842, 594, 678, 220, SAND, '防虚假“假 T2T”自查：仅双端出现 1–2 个基序不算端粒闭合',
               ('真实哺乳动物端粒在断点处通常延伸数 kb 至 10+ kb 连续阵列且伴随明确覆盖阶梯下降；',
                '结合 tidk explore / tidk search 高峰值定位并用染色质原位锚点核对两端确实抵达染色体物理极点！',), GOLD_INK)

    s.foot('Nurk et al., Science 2022 (CHM13 +200 Mb); Rhie et al., Nature 2023 (T2T-Y); tidk 端粒检测。')
    return s.save(dict(
        chm13_added_mb=200,
        telomere_motifs=dict(vertebrate='TTAGGG', plant='TTTAGGG'),
        ns_count=0,
    ))


def polishing_false_errors():
    s = T2TSVG('12-02-short-read-polishing-false-errors.svg',
               '高警觉陷阱：短读长抛光（Pilon 等）在高重复区如何“好心办坏事”制造假错误',
               'McCartney 等（2022）证明 Illumina 150 bp 跨多拷贝旁系错误比对会将原本正确的 HiFi 共识覆盖并改出假移码', 920)
    pair(s, 678,
         ('为何传统“三代+Illumina抛光”在T2T危险？', '在复杂 SD / rDNA / HOR 阵内短读长无法分辨微弱真实差异'),
         ('McCartney et al. (Nat Methods 2022) 经典案例与现代替代法', 'FAM156B 遭邻近假基因误改，转向高精 k-mer 过滤抛光路线'))

    smart_card(s, 78, 266, 678, 174, ROSE, '灾难发生机理：150 bp 短读长的同源串阵“错配张冠李戴”',
               ('当基因组存在 99.5% 相似的多拷贝 rDNA、着丝粒 HOR 或片段重复时：',
                '来源拷贝 B 带着微小差异（1 bp 缺失/错位）的 150 bp 短读段因比对分值打平被强贴到拷贝 A 头上！'), CORAL)
    smart_card(s, 78, 458, 678, 174, SAND, '真实临床/功能基因受害实例（McCartney 等, 2022）',
               ('即使原始 HiFi 长读长已经正确组装出功能基因 FAM156B，拿传统盲目短读长 Pilon / Racon 一滚，',
                '来自其他重复拷贝的错误短读段高深度投票反而硬生生在原本正确的基因区生造出虚假移码突变！'), GOLD_INK)
    smart_card(s, 78, 650, 678, 164, PALE, '错误评估盲区',
               ('如果你用同一批短读长回头再算一遍回帖一致度，假改造区居然显得“更匹配”，完全欺骗常规自检脚本。',), MUTED)

    smart_card(s, 842, 266, 678, 174, MINT, '现代正确策略 1：只用跨越单一多态锚定的长读长或高精 k-mer 抛光',
               ('借助只在当前唯一拷贝才独有的 21-mer / 31-mer（Merfin）严格校验任何碱基改动候选：',
                '凡是把单拷贝独有 k-mer 打坏或未提高 k-mer 多重数匹配度的抛光编辑一概当场驳回拦截！'), TEAL)
    smart_card(s, 842, 458, 678, 174, SKY, '现代正确策略 2：只在确认有同聚物小误差的非重复真纯合区微修',
               ('结合 DeepConsensus 高精 HiFi 自身或 NextPolish2 / Racon-HiFi 分单倍型单独映射，',
                '确保短读段在启用抛光前经过严格分相隔离与高 MAPQ 过滤（如 MAPQ ≥ 60 且唯一配对锚定）。'), BLUE)
    smart_card(s, 842, 650, 678, 164, MINT, '经验红线总结',
               ('在已达到 QV 50+ 的高纯度 HiFi+UL T2T 组装上：严禁盲目全基因组无过滤跑老旧短读长强行覆盖！',), TEAL)

    s.foot('McCartney et al., Nat Methods 2022 (CHM13 抛光评估); Formenti et al., Nat Biotechnol 2022 (Merfin)。')
    return s.save(dict(
        paper='McCartney et al., Nat Methods 2022',
        example_gene='FAM156B',
        short_read_len_bp=150,
        hazard_regions=['rDNA', 'HOR', 'Segmental Duplications'],
    ))


def merqury_and_flagger():
    s = T2TSVG('12-02-merqury-qv-and-flagger-duplications.svg',
               'T2T 质控双核心：Merqury QV 精度量化与 Flagger 覆盖深度折叠诊断',
               'QV 50 即 99.999% 碱基准确率；配合 Flagger 拆解正常 1.0× 单倍体峰与 2.0× 塌陷重复（Collapsed）或 0.5× 假重复', 920)
    pair(s, 678,
         ('无参考标尺：Merqury k-mer 共有率 QV 公式剖析', 'QV = −10 log₁₀(P_error)，QV 50 = 10⁻⁵ (99.999%)'),
         ('空间完整性验尸官：Flagger 读段深度混合模型分解', '揪出只看 N50 与 QV 根本看不出来的折叠塌陷与假双倍段'))

    smart_table(s, (78, 224, 490, 756), 270, 58,
                ('Merqury QV', '单碱基误差概率 P_error', '碱基准确率 (%) 与定位基准'),
                [('QV 40', '10⁻⁴ (1 / 10,000)', '99.99%（常规三代草图常见门槛）'),
                 ('QV 50', '10⁻⁵ (1 / 100,000)', '99.999%（T2T 发表常规基准门槛）'),
                 ('QV 60', '10⁻⁶ (1 / 1,000,000)', '99.9999%（人类参考级超高纯净度）')],
                color=BLUE, highlights=(1, 2), font_size=15)

    smart_card(s, 78, 536, 678, 128, PALE, '为何 Merqury 比单一 BUSCO 更关键？',
               ('BUSCO 只检查几千个保守外显子，即使整个着丝粒彻底破碎塌陷、碱基满是移码，BUSCO 照样显示 99% 完整；',
                'Merqury 用全基因组无偏读段 k-mer 精准量化全组装真实残余碱基误差与单倍型完整性！'), INK)
    smart_card(s, 78, 680, 678, 134, SAND, '警惕仅看 QV 忽视结构错误',
               ('就算一个着丝粒 HOR 阵被整块错压缩成 1 份（Collapsed），碱基对上了，QV 照样虚高！必须叠加 Flagger！',), GOLD_INK)

    smart_table(s, (842, 1020, 1272, 1520), 270, 62,
                ('Flagger 深度状态', '相对于单倍型均值 D_hap 倍数', '结构生物学误差含义与后果'),
                [('Normal Haploid', '1.0 × D_hap（标准单拷贝基线）', '分相完全成功、组装真实可靠区间'),
                 ('Collapsed 塌陷', '≥ 2.0 × D_hap（倍增尖峰）', '真实的多拷贝重复或纯合块被错误压成 1 份'),
                 ('False dup 假重复', '0.5 × D_hap（半深度分裂）', '杂合单倍型未能正确归并折叠拆成了两条'),
                 ('Error / Low', '< 0.3 × D_hap 或断崖缺口', '人工嵌合拼接接缝、污染或极低置信区域')],
                color=TEAL, highlights=(1, 2), font_size=15)

    smart_card(s, 842, 608, 678, 206, MINT, 'HPRC 全二倍体组装实战闭环',
               ('把 HiFi 读段映射回个人二倍体双单倍体合体组装（Mat + Pat）运行 Flagger + NucFreq 拟合混合高斯覆盖，',
                '自动生成全基因组可靠区块 BED 掩膜（Reliable regions），只在 1.0 × D_hap 绿灯区放心报新变！'), TEAL)

    s.foot('Rhie et al., Genome Biol 2020 (Merqury); Liao et al., Nature 2023 (HPRC Flagger); D_hap 为单倍体平均覆盖度。')
    return s.save(dict(
        qv_table=[
            dict(qv=40, error_rate=1e-4, accuracy_pct=99.99),
            dict(qv=50, error_rate=1e-5, accuracy_pct=99.999),
            dict(qv=60, error_rate=1e-6, accuracy_pct=99.9999),
        ],
        flagger_regimes=['Normal 1.0x D_hap', 'Collapsed >= 2.0x D_hap', 'False dup 0.5x D_hap'],
    ))


def centromere_stainedglass():
    s = T2TSVG('12-02-centromere-hor-and-stainedglass.svg',
               '着丝粒重复暗区解码：171 bp 单体阶梯、HOR 分层与 StainedGlass 热图',
               '从 α-卫星 171 bp 基本单位串联跃迁至几千 bp 高阶重复（HOR），再用 StainedGlass 与 HumAS-HMMER 剖解', 920)
    pair(s, 678,
         ('人类着丝粒多级自相似结构解剖', '171 bp 单体 → 多种单体拼成高阶重复单元 HOR → 数百万 bp 串联阵'),
         ('为何必须选用 StainedGlass + HumAS-HMMER 剖析着丝粒？', '普通小窗口 Dot plot 面对几百万 bp 全黑成片完全失明！'))

    steps = [
        (268, 124, SKY, BLUE, '第 1 级结构：171 bp α-卫星基本重复单体（Monomer）',
         ('每片约 171 bp 组成着丝粒 DNA 的基本积木块，单体之间序列分歧度通常在 10%–40% 左右。',)),
        (410, 126, MINT, TEAL, '第 2 级结构：高阶重复单元（HOR, Higher-Order Repeat）',
         ('4 至 30+ 个有区别的 171 bp 单体首尾定序串成一个周期大模块（如 D1Z7 活跃阵），HOR 与下一套 HOR 之间相似度高达 98%–99.9%！',)),
        (554, 126, SAND, GOLD_INK, '第 3 级结构：活跃 HOR 核心与两侧老旧散落单体系（Monomeric）',
         ('中央最年轻高一致性活跃 HOR 阵负责招募动粒 CENP-A 蛋白与纺锤丝，边缘逐级演化退化为分歧大的古老单体区。',)),
        (696, 118, PALE, MUTED, '跨物种提示',
         ('非人灵长类、小鼠 minor/major 卫星及植物着丝粒遵循相似“核心高度均质串联 + 边缘散裂”分级建筑律。',)),
    ]
    for top, h, fill, ink, title, lines in steps:
        smart_card(s, 78, top, 678, h, fill, title, lines, ink)

    smart_card(s, 842, 266, 678, 184, SKY, 'StainedGlass（Vollger 等, Bioinformatics 2022）：全尺度彩色一致性三角热图',
               ('按固定分窗（如 2–5 kb）把整段数兆碱基着丝粒自两两比对，并用红-黄-绿-蓝渐变色编码百分比相似度，',
                '一眼看清最新近高均一扩增子核心（深红高一致三角块）、倒位反转带及两侧老旧分层！'), BLUE)
    smart_card(s, 842, 468, 678, 174, MINT, 'HumAS-HMMER（Altemose 等, Science 2022）：单体亚家族精准分层标注',
               ('借助隐马尔可夫模型自动为每一个 171 bp 单体打上超家族（SF1–SF5）与特定染色体特异 HOR 编号标签，',
                '精准切分“活跃功能 HOR 阵（Live HOR）”与周缘“灭活假同源层（Divergent HOR）”。'), TEAL)
    smart_card(s, 842, 660, 678, 154, ROSE, '严禁沿用普通无分层短读 Dot plot 解读着丝粒',
               ('几百万 bp 中如果按单核苷酸画常规黑白 Dot plot，整屏立刻糊成一块全黑，毫无周期与演化层次信息。',), CORAL)

    s.foot('Altemose et al., Science 2022 (CHM13 着丝粒 & HumAS-HMMER); Vollger et al., Bioinformatics 2022 (StainedGlass)。')
    return s.save(dict(
        monomer_bp=171,
        tools=['HumAS-HMMER', 'StainedGlass'],
        structure_hierarchy=['171 bp monomer', 'HOR array', 'Live vs Divergent HOR'],
    ))


FIGURES = (
    verkko_hifiasm,
    phasing_switch_hamming,
    chm13_telomere_check,
    polishing_false_errors,
    merqury_and_flagger,
    centromere_stainedglass,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='t2t-g12-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
