#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 14 Chapters 01–02."""

from argparse import ArgumentParser
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, SVG as StructSVG, axes, center, key, pair,
)

OUT = ROOT / '14-表观基因组与三维染色质架构/assets'


class Epi3DSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def atac_tn5_shift():
    s = Epi3DSVG('14-01-atac-tn5-9bp-shift.svg',
                 'ATAC-seq 转座酶机制：Tn5 9 bp 错位切割与 +4 bp / -5 bp 居中偏移',
                 'Tn5 二聚体上下链错位 9 bp 切开开放 DNA，须对正链 +4 bp、负链 -5 bp 校准中心点；宽峰调用使用 --shift -100 --extsize 200', 920)
    pair(s, 678,
         ('Tn5 9 bp 交错切割形成双峰假分裂', '上下链 5′ 端横向偏开，足迹分析直接失焦 9 bp'),
         ('生信坐标偏移与 MACS2 开放宽峰标准参数', '+4 / -5 bp 居中锁定单碱基插入；--shift -100 --extsize 200'))

    smart_card(s, 78, 266, 678, 184, SKY, '物理机制：Tn5 二聚体交错 9 bp 双链切割（TSD）',
               ('1. 超活 Tn5 携带测序接头切入无核小体阻挡的裸露区；',
                '2. 上下链并非平切对齐，而是横向错开整整 9 bp（经缺口修复形成 9 bp 串联重复）；',
                '3. 正链 5′ 端偏在结合中心左侧，负链 5′ 端偏在中心右侧！'), BLUE)
    smart_card(s, 78, 468, 678, 174, MINT, '精细足迹（Footprinting）必备矫正：+4 bp / −5 bp',
               ('• 比对至正链（+）读段起点坐标：+4 bp；',
                '• 比对至负链（−）读段起点坐标：−5 bp；',
                '校准后双链读段严丝合缝重合到同一个单碱基 Tn5 物理作用中心！'), TEAL)
    smart_card(s, 78, 660, 678, 154, PALE, '错误不做偏移的后果',
               ('在 TOBIAS 等转录因子足迹曲线图上会出现差 9 bp 的畸形双尖峰，直接淹没真因子保护凹槽。',), MUTED)

    smart_card(s, 842, 266, 678, 184, SAND, '宽开放峰呼吁：MACS2 标准指令与参数原理',
               ('macs2 callpeak -t shifted.bed -f BED --nomodel \\',
                '  --shift -100 --extsize 200 --keep-dup all',
                '以切割点为中心向左右均等延伸 100 bp 成 200 bp 窗捕捉局部开放切口富集区！'), GOLD_INK)
    smart_card(s, 842, 468, 678, 174, ROSE, '千万别拿默认单端 ChIP-seq 模式跑 ATAC！',
               ('传统 ChIP 默认沿 3′ 单向延 200 bp 寻找抗体拉取碎片中心；',
                'ATAC-seq 测的不是片段中点而是碎片“两端切口”，单向延伸会让真开放峰中心歪向一侧！'), CORAL)
    smart_card(s, 842, 660, 678, 154, SKY, '去重复前注意',
               ('PCR 重复由 Picard MarkDuplicates 在比对后、偏移前统一移除；核外 chrM 需最先删除。',), BLUE)

    s.foot('Buenrostro et al., Nat Methods 2013 (ATAC-seq); Tn5 产生 9 bp 重复，单链偏移规则为 +4 bp / -5 bp。')
    return s.save(dict(
        tn5_stagger_bp=9,
        plus_strand_shift_bp=4,
        minus_strand_shift_bp=-5,
        macs2_flags=['--nomodel', '--shift -100', '--extsize 200'],
    ))


def atac_nucleosome_periodicity():
    s = Epi3DSVG('14-01-atac-nucleosome-periodicity.svg',
                   'ATAC-seq 插入片段大小周期图谱：NFR 与单/双核小体阶梯诊断',
                   '双端测序片长精确呈现 <100 bp 核小体游离区（NFR）、~180–200 bp 单核小体与 ~380–400 bp 双核小体周期条带', 920)
    pair(s, 678,
         ('健康文库锯齿周期阶梯：NFR + 单/双核小体峰', '证明染色质完整且 Tn5 反应温和精准停留在连接区'),
         ('死细胞与过消化畸形图谱（切勿强行分析）', '无周期光滑斜坡代表核内蛋白散架或核酸酶彻底碎化'))

    smart_card(s, 78, 266, 678, 286, SKY, '典型 ATAC-seq 双端插入片段分布（健康周期 vs 破碎）', (), BLUE)
    xp, yp = axes(s, 178, 348, 460, 114, [100, 200, 400, 600], [0, 50, 100], 650, 114, '插入片段长度 TLEN (bp)', '相对峰度', xmin=0)
    pts_good = [(30, 12), (65, 92), (105, 22), (145, 20), (190, 68), (245, 18), (315, 14), (390, 42), (470, 10), (585, 22), (640, 5)]
    pts_bad = [(30, 25), (80, 72), (150, 54), (240, 38), (350, 24), (480, 14), (620, 7)]
    s.poly([(xp(x), yp(y)) for x, y in pts_good], TEAL, 3.2)
    s.poly([(xp(x), yp(y)) for x, y in pts_bad], CORAL, 2.6, stroke_dasharray='7 5')
    key(s, 360, yp(84), '健康文库（周期清晰）', TEAL)
    key(s, 360, yp(64), '破碎死细胞（无周期斜坡）', CORAL)

    smart_card(s, 78, 568, 678, 120, MINT, '第一强峰解读（< 100 bp, 40–80 bp 为主）',
               ('核小体游离区（NFR）：代表没有核小体阻碍的高活性启动子与强增强子；提取 NFR 片段做 TF 结合极具优势。',), TEAL)
    smart_card(s, 78, 702, 678, 112, PALE, '单 / 双核小体周期来源',
               ('~180–200 bp 代表跨切 1 颗核小体（~147 bp + 两翼接头）；~380–400 bp 为跨切相邻 2 颗核小体。',), MUTED)

    smart_card(s, 842, 266, 678, 184, ROSE, '信号报警：完全看不到 200 bp 与 400 bp 周期台阶！',
               ('如果直方图坍塌成一条单调向右下滑的平坡：说明样品发生严重细胞凋亡死亡或 Tn5 酶过消化；',
                '核内DNA暴露导致随处乱切、信号背景彻底糊死——通常 TSS Enrichment < 5，建议直接淘汰重测！'), CORAL)
    smart_card(s, 842, 468, 678, 174, SAND, '反向失衡：只有庞大 200 bp 却不见 < 100 bp NFR 主峰',
               ('提示转座酶浓度偏低或细胞核穿透不充分，导致游离连接区未切充分，灵敏度大幅跳水。',), GOLD_INK)
    smart_card(s, 842, 660, 678, 154, SKY, '分片段筛选高级操作',
               ('部分下游 TF 足迹分析会仅保留 <100 bp NFR 片段建峰，同时拿 ~180–247 bp 片段专门反推核小体精确占定位相（NucleoATAC）。',), BLUE)

    s.foot('健康周期峰位：<100 bp (NFR)、~180–200 bp (mono)、~380–400 bp (di); Picelli / Buenrostro 标准。')
    return s.save(dict(
        nfr_lt_bp=100, mononucleosome_bp=[180, 200], dinucleosome_bp=[380, 400],
    ))


def encode_atac_qc():
    s = Epi3DSVG('14-01-encode-atac-qc-frip-tss.svg',
                   'ENCODE ATAC-seq 质控红线：chrM 剥离、TSS Enrichment 与 FRiP',
                   '未除 chrM 会虚耗 50%–80% 算力；ENCODE 规定 TSS Enrichment <5 报废、>7 合格、>10 优秀，FRiP 宜 >0.2', 920)
    pair(s, 678,
         ('线粒体 chrM 去污红线（比对后第一要务）', '无核小体环状线粒体可吞掉半数读段，Omni-ATAC 压至 <15%'),
         ('ENCODE ATAC-seq 两大金标准指标标尺', 'TSS Enrichment（>7 合格, >10 优秀）+ FRiP（>0.2）'))

    smart_card(s, 78, 266, 678, 184, ROSE, '为什么常规 ATAC-seq 常被 50%–80% 线粒体 reads 刷屏？',
               ('细胞质里的线粒体 DNA（chrM）既多拷贝又完全裸露无任何组蛋白保护！',
                '若冻存解冻或温和去垢未踢净细胞质，Tn5 会疯狂优先切割 chrM；',
                '改进版 Omni-ATAC 配多种去污剂清洗可将 chrM 比率安全压降至 5%–15% 以内。'), CORAL)
    smart_card(s, 78, 468, 678, 174, MINT, '强制生信去污顺序（严防分母作假！）',
               ('必须先按染色体剔除 chrM（samtools idxstats 核查比例后过滤）、再筛 MAPQ≥30 与去 Blacklist，',
                '之后才能计算实际有效核测序深度与 FRiP——绝不可把几十 M 线粒体废段计入核深度！'), TEAL)
    smart_card(s, 78, 660, 678, 154, PALE, '最低测序深度建议',
               ('剔除 chrM 与重复后，ENCODE 建议 bulk ATAC 保留 ≥25M–50M 条有效双端核读段（仅做开放目录可用 25M）。',), MUTED)

    smart_table(s, (842, 1020, 1246, 1520), 270, 68,
                ('ENCODE 核心质控', '不合格 / 报废线', '合格与优秀理想区间'),
                [('TSS Enrichment', '< 5 （信噪失控，建议弃库）', '> 7（合格）；> 10（优秀高信噪）'),
                 ('FRiP (峰内读段)', '< 0.1 （大多读段散落背景）', '> 0.2（20% 以上，理想常达 0.4+）'),
                 ('chrM 线粒体占比', '> 50% （浪费算力与覆盖深度）', '< 15% （Omni-ATAC 稳定标准）')],
                color=BLUE, highlights=(0, 1), font_size=15)

    smart_card(s, 842, 588, 678, 226, SKY, '为什么 TSS Enrichment 比单一 FRiP 更稳健可比？',
               ('FRiP 的数值高度依赖你自己选用了宽峰还是窄峰阈值、以及库深度到底跑多厚（测得越深容易被稀释），',
                '而 TSS Enrichment 永远直接比对固定的参考转录起始位点集合，同一参数跨实验室直接具备绝对横向可比性！',), BLUE)

    s.foot('遵循 ENCODE ATAC-seq Data Standards: TSS Enrichment (>7 ideal >10), FRiP (>0.2), chrM removal prior to calling。')
    return s.save(dict(
        tss_thresholds=dict(fail_lt=5, acceptable_gt=7, ideal_gt=10),
        frip_gt=0.2,
        traditional_chrm_pct=[50, 80],
    ))


def chip_cutrun_cuttag():
    s = Epi3DSVG('14-02-chip-cutrun-cuttag-comparison.svg',
                   '蛋白–DNA 捕捉进化：ChIP-seq vs CUT&RUN vs CUT&Tag (pA-Tn5)',
                   'Kaya-Okur (Nat Commun 2019) 构建抗体引导 pA-Tn5 原位切标，告别交联超声，将细胞起始量压至单细胞且背景骤降', 920)
    pair(s, 678,
         ('三代蛋白结合图谱捕获原理演进', '超声全打断高噪音 → pA-MNase 靶切 → pA-Tn5 一步切标免连库'),
         ('实验选型红线与各自固有偏倚边界', '极低背景适合稀疏组蛋白；TF 高盐冲洗警惕 pA-Tn5 假开放偏好'))

    smart_table(s, (78, 226, 474, 756), 270, 66,
                ('核心维度', 'ChIP-seq / CUT&RUN', 'CUT&Tag (Kaya-Okur 2019)'),
                [('捕捉机械酶', 'ChIP 超声 / pA-MNase 切割', 'pA-Tn5 融合酶原位切割+嵌接头'),
                 ('起始细胞量', '10⁶–10⁷ / 数千–10⁵ 细胞', '可低至单细胞至数万，免交联免连库'),
                 ('背景噪底特征', '极高全局背景 / 极低背景', '近乎零空白噪底，3–8M reads 即清晰'),
                 ('周期与成本', '3–5 天 / 2 天', '1 天单管直出（自带微量大肠杆菌DNA）')],
                color=TEAL, highlights=(2,), font_size=15)

    smart_card(s, 78, 598, 678, 216, MINT, '为什么 CUT&Tag 能将测序需求压低 5–10 倍？',
               ('传统 ChIP 超声会把基因组里 99% 无关背景全敲碎悬浊进免疫沉淀管，强迫测 30–50M 读段才能压出峰；',
                'CUT&Tag 仅在完整细胞核内让抗体绑定目标点就近激活 Tn5，未绑定的 99% 染色体压根没切口也带不上测序接头！'), TEAL)

    smart_card(s, 842, 266, 678, 174, ROSE, 'CUT&Tag 两大致命注意：高盐漂洗防 pA-Tn5 黏附开放染色质！',
               ('由于 Tn5 天生对极其裸露的启动子/增强子存在轻微静电亲和倾向：',
                '如果洗脱盐浓度偏低（如 <300 mM NaCl），组蛋白修饰峰值里会混进一圈伪增强子 ATAC 影！'), CORAL)
    smart_card(s, 842, 458, 678, 174, SAND, '难交联转录因子与稀少复合物怎么选？',
               ('某些亲和力弱或间接结合染色质的转录因子复合物，在轻度交叉交联的 CUT&RUN 或 ChIP-seq 中可能比 CUT&Tag 保留更稳；',
                '而针对 H3K4me3 / H3K27ac / H3K27me3 等丰度修饰，CUT&Tag 是绝对效率王者。'), GOLD_INK)
    smart_card(s, 842, 650, 678, 164, SKY, '同系阴性对照不可省',
               ('每批次务必同步跑相同酶量的非特异 IgG 对照管，用于标识和剔除开放区非特异假粘连热点。',), BLUE)

    s.foot('Kaya-Okur et al., Nat Commun 2019 (CUT&Tag, pA-Tn5); 测序需求可由 ChIP 30–50M 骤降至 ~3–8M reads。')
    return s.save(dict(
        methods=['ChIP-seq', 'CUT&RUN (pA-MNase)', 'CUT&Tag (pA-Tn5)'],
        cuttag_ref='Kaya-Okur et al., Nat Commun 2019',
        chip_cells=[1000000, 10000000],
    ))


def cuttag_spikein():
    s = Epi3DSVG('14-02-cuttag-ecoli-spikein-norm.svg',
                   '全局表观丢失陷阱：CPM 标准化失真与 E. coli 残留 DNA 内标救星',
                   '药物全局清除 80% H3K27me3 时普通 CPM 反向放大残余峰；借 pA-Tn5 挟带 1%–5% E. coli 内标比例反推还原真实降幅', 920)
    pair(s, 678,
         ('为何抑制全基因组组蛋白修饰后普通 CPM 看上去反而涨了？', '总 reads 固定迫使处理组剩余 20% 顽固区均分比例膨胀'),
         ('pA-Tn5 / pA-MNase 残留 1%–5% E. coli DNA 内标定标公式', 'Scale = 10,000 / E. coli reads，不加果蝇亦还原真实全局暴跌'))

    smart_card(s, 78, 266, 678, 286, ROSE, '处理组总修饰暴跌 80% 后宿主 vs E. coli 测序份额倒置', (), CORAL)
    xp, yp = axes(s, 196, 342, 440, 124, (), [0, 3, 6.5], 3, 7.2, '', 'E. coli 内标占比 (%)', xmin=0)
    s.rect(xp(0.8) - 44, yp(1.0), 88, yp(0) - yp(1.0), TEAL, r=4)
    center(s, xp(0.8), yp(1.0) - 9, '1% (宿主丰富)', 15, TEAL, 700)
    center(s, xp(0.8), yp(0) + 22, '对照正常组', 15, INK, 700)
    s.rect(xp(2.2) - 44, yp(4.2), 88, yp(0) - yp(4.2), CORAL, r=5)
    center(s, xp(2.2), yp(4.2) - 9, '4.8% (宿主骤空4.8倍)', 15, CORAL, 700)
    center(s, xp(2.2), yp(0) + 22, '全局抑制处理组', 15, INK, 700)

    smart_card(s, 78, 568, 678, 120, SAND, '普通 CPM 为什么在这里酿成彻底颠倒的反事实大错？',
               ('固定总深度均除以 100 万后，处理组残余难洗掉的 20% 位点信号强度在图纸上显得和对照组持平乃至反超 4 倍！',), GOLD_INK)
    smart_card(s, 78, 702, 678, 112, PALE, '内标物理起源',
               ('重组融合酶 pA-Tn5/pA-MNase 均纯化自大肠杆菌系统，天然带有恒定微量菌体 DNA 伴随共转座。',), MUTED)

    smart_card(s, 842, 266, 678, 184, MINT, '大肠杆菌内标精确校正数学执行流',
               ('1. 将同一份 FASTQ 同时比对到目标基因组（如 hg38）与大肠杆菌参考基因组（如 E. coli K-12）；',
                '2. 统计每个样本唯一比对至大肠杆菌的片段数 N_ecoli（典型占总体约 1%–5%）；',
                '3. 算取校正尺度因子：S_i = C / N_ecoli,i（如 C=10,000），供 bedtools genomecov -scale 缩放 BigWig！'), TEAL)
    smart_card(s, 842, 468, 678, 174, SKY, '商用零残留酶替代策略：手动加定量外参（Spike-in Chromatin）',
               ('若购买经核酶超纯洗净去除了 E. coli 残留的高纯 pA-Tn5，则必须每管手动掺入等量固定比例的',
                '果蝇 Drosophila S2 细胞染色质或合成条形码核小体（SNAP-ChIP），切勿硬套极低噪声底的假 E. coli 计数！'), BLUE)
    smart_card(s, 842, 660, 678, 154, PALE, '局部单点对比提示',
               ('若仅探索无全局量变的一维局部重分布变化（A 降 B 升总量不变），校验 E. coli 比例各组持平后再用常规 DESeq2 亦可。',), MUTED)

    s.foot('大肠杆菌 carry-over DNA 通常占总读段 1%–5%，Scale_i ∝ 1 / N_ecoli,i 是矫正全局修饰增减的关键尺度。')
    return s.save(dict(
        ecoli_carryover_pct=[1, 5],
        scale_formula='Scale = C / E_coli_reads',
        global_depletion_example_pct=80,
    ))


def seacr_sparse_peaks():
    s = Epi3DSVG('14-02-seacr-sparse-peaks-and-input.svg',
                   '低背景稀疏图谱峰调用策略：SEACR vs MACS2 及 IgG/Blacklist 过滤',
                   '在近乎零空白噪底的 CUT&Tag 上，MACS2 泊松背景假设极易失效打碎宽峰；SEACR 按连续块总面积与 IgG 经验阈值校准', 920)
    pair(s, 678,
         ('为什么面向 ChIP 的 MACS2 在 CUT&Tag 有时会“水土不服”？', 'MACS2 假定背景 λ 均匀充足，遇大片纯零空白容易误切宽峰'),
         ('稀疏信号专属引擎 SEACR + 阴性 IgG 与黑名单清理', '利用经验零分布筛选连续富集区块，完美抓捕宽广异染色质大域'))

    smart_card(s, 78, 266, 678, 184, ROSE, 'MACS2 泊松滑窗在极低背景下的数学困境',
               ('ChIP-seq 在背景区每秒都能数出大量均匀分布的随机 reads（λ_bg > 0）；',
                '而在高质量 CUT&Tag 里，几万个碱基的未绑定区常常连 1 条背景 read 都没有（λ_bg → 0）！',
                '一旦偶遇 1–2 条随机噪音，局部泊松 P 值立刻暴跌误报，同时如 H3K27me3 宽域极易被碎裂切散。'), CORAL)
    smart_card(s, 78, 468, 678, 174, MINT, 'SEACR（Meers 等, Epigenetics Chromatin 2019）原理直觉',
               ('不再逐小固定窗计算泊松 p 值，而是直接锁定全部连续有覆盖的非零信号块整体积分面积（AUC），',
                '利用对照样本（IgG 经验累积分布曲线，或 top 百分比经验门槛）划定全局精准切割线！'), TEAL)
    smart_card(s, 78, 660, 678, 154, PALE, '窄峰 vs 宽峰运行模式选型',
               ('转录因子或 H3K4me3 尖峰可用 MACS2（调宽 p/q 值配 --keep-dup all）或 SEACR stringent；H3K27me3 宽域优选 SEACR。',), MUTED)

    smart_card(s, 842, 266, 678, 184, SKY, 'CUT&Tag / ChIP 下游通用除伪三把锁',
               ('1. 同管匹配阴性对照（IgG 对照必须一起测序）：识别开放染色质区域残存的非特异黏连“鬼峰”；',
                '2. ENCODE Blacklist 强屏蔽表：一刀清理端粒/着丝粒高拷伪富集；',
                '3. 检查片段分布与 PCR 重复率：CUT&Tag 允许适度同起止天然真切割重复，勿粗暴全删丢峰尖。'), BLUE)
    smart_card(s, 842, 468, 678, 174, SAND, 'SEACR 输入准备标准格式陷阱：必须转成有效 BedGraph！',
               ('SEACR 要求提供精确记录双端完整插入片段覆盖高度（Fragment coverage，非仅单端延展！）的 BedGraph 文件，',
                '并建议剔除超 1,000 bp 极端异常跨界大碎片，以免拉偏单块累积总信号。'), GOLD_INK)
    smart_card(s, 842, 660, 678, 154, MINT, '多组差异峰（DiffBind / DESeq2）整合提示',
               ('先对全套重复样本取合并并集峰区间（Consensus peaks），在各自 BAM 上计数后再配 Spike-in 因子运行统计检验！',), TEAL)

    s.foot('Meers et al., Epigenetics & Chromatin 2019 (SEACR); 面向极低背景 CUT&RUN / CUT&Tag 数据优化。')
    return s.save(dict(
        peak_caller='SEACR',
        alternative='MACS2 (noisy/broad caveats on zero background)',
        safeguards=['IgG control', 'ENCODE Blacklist', 'Fragment bedGraph'],
    ))


FIGURES = (
    atac_tn5_shift,
    atac_nucleosome_periodicity,
    encode_atac_qc,
    chip_cutrun_cuttag,
    cuttag_spikein,
    seacr_sparse_peaks,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='epi3d-g12-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
