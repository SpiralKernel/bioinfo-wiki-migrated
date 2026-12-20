#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 17 Chapters 01–02."""

from argparse import ArgumentParser
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, SVG as StructSVG, axes, center, key, pair,
)

OUT = ROOT / '17-全长异构体与表观转录组/assets'


class FullRNASVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def isoseq_pipeline():
    s = FullRNASVG('17-01-isoseq-lima-refine-pipeline.svg',
                   'PacBio Iso-Seq 前处理流水线：lima 剥引物与 isoseq refine 产出纯正 FLNC',
                   'HiFi CCS 读段先经 lima --isoseq 验证并剥除 5′ TSO 与 3′ oligo-dT 接头，再通过 isoseq refine --require-polya 剪尾去双分子嵌合输出 FLNC', 920)
    pair(s, 678,
         ('Step 1: lima 剥离双端接头并检验 FL 全长性', '须同时匹配 5′ TSO 与 3′ 接头；缺少一侧直接剔除废段'),
         ('Step 2: isoseq refine 校验 poly(A) 并切离人工嵌合', '清除假基因拼接 concatemer，输出严格正义链 FLNC 分子'))

    smart_card(s, 78, 266, 678, 286, SKY, 'PacBio Iso-Seq 从 CCS 到高质量 FLNC 全长流图', (), BLUE)
    for idx, (x0, w, fill, col, t1, t2) in enumerate([
        (106, 128, PALE, MUTED, 'HiFi CCS', 'Q20–Q30+'),
        (258, 146, SKY, BLUE, 'lima --isoseq', '切5′TSO+3′dT'),
        (428, 154, SAND, GOLD_INK, 'isoseq refine', '验polyA+去嵌合'),
        (606, 122, MINT, TEAL, 'FLNC 池', '纯全长单分子'),
    ]):
        s.rect(x0, 354, w, 68, fill, r=8, stroke=col, stroke_width=2)
        center(s, x0 + w / 2, 384, t1, 13, col, 700)
        center(s, x0 + w / 2, 406, t2, 12, INK)
        if idx < 3:
            s.line(x0 + w + 2, 388, x0 + w + 22, 388, col, 2.2, arrow=True)
    s.text(106, 466, '• 参数 --require-polya：严格验证真实 3′ 腺苷酸尾巴并锁定正义链方向；', 13, INK)
    s.text(106, 504, '• ONT 对应引擎为 Pychopper：依靠接头识别把双链反转录读段整齐翻正。', 13, BLUE)

    smart_card(s, 78, 572, 678, 224, ROSE, '不跑 refine 去嵌合（Concatemer Removal）的致命危害',
               ('• 建库偶发将两段原本无关基因的 cDNA 首尾错粘在同一个哑铃环内；',
                '• 若直接比对基因组，同一读段两端分别贴到两条不同染色体上，瞬间制造出',
                '  成百上千条根本不存在的“虚假新型致癌基因融合（False Fusion）”！'), CORAL)

    smart_card(s, 842, 266, 678, 252, MINT, '全长（FL）与非全长（NFL）的核心判别门禁',
               ('1. Full-Length (FL)：同时看到 5′ 与 3′ 引物且方向匹配正确；',
                '2. Non-Full-Length：反转录中断或接头断裂缺一侧，不得用于定义新结构边界；',
                '3. Iso-Seq3 聚类（cluster）只拿高纯 FLNC 聚拢成高可信参考转录本骨架。'), TEAL)

    smart_card(s, 842, 538, 678, 258, SAND, '注意短片段读长偏倚与线粒体去噪',
               ('• 传统 PCR 扩增阶段短片段（<1 kb）效率远高于 >5 kb 长基因导致比例歪曲；',
                '• 下游分析前建议按参考线粒体高拷贝与核糖体杂音先行核查，再进入',
                '  IsoQuant / Bambu 与 SQANTI3 定性质量过滤流水线。'), GOLD_INK)

    s.foot('PacBio Iso-Seq3 / Kinnex upstream QC: lima + isoseq refine (--require-polya) → FLNC.')
    return s.save(dict(
        steps=['HiFi CCS', 'lima', 'isoseq refine', 'FLNC'],
        ont_equivalent='Pychopper',
        flag='--require-polya',
    ))


def internal_intrapriming():
    s = FullRNASVG('17-01-internal-oligodt-intrapriming.svg',
                   '寡聚 dT 错误内引发（Intrapriming）制造大量假短转录本机理与排雷',
                   'oligo-dT 引物常在内含子或外显子 8–15 nt 富 A 基因组区偷跑起扩，冒充真实 FLNC；下游 20 bp 基因组腺苷酸 %A ≥ 60%–75% 须剔除', 920)
    pair(s, 678,
         ('物理偷跑：Oligo(dT) 退火在基因内 A-rich 序列', '带人工接头外貌酷似 FLNC，实为半途腰斩的假 3′ 截断！'),
         ('SQANTI3 生信防线：扫描下游 20 bp 基因组 %A', '只要紧邻 3′ 下游基因组含 ≥ 60%–75% A 即标伪清除'))

    smart_card(s, 78, 266, 678, 286, ROSE, '基因组对照拓扑：真成熟 mRNA 加尾 vs 基因内假引物偷跑', (), CORAL)
    s.text(112, 326, '真实全长（poly(A) 尾巴在基因组上根本不存在）：', 14, TEAL, weight=700)
    s.rect(112, 344, 340, 34, MINT, r=6, stroke=TEAL, stroke_width=2)
    center(s, 282, 366, 'Exon 1 + Exon 2 + 真实 3′ UTR', 13, TEAL, 700)
    s.rect(458, 344, 240, 34, SKY, r=6, stroke=BLUE, stroke_width=1.5)
    center(s, 578, 366, '转录后酶加 AAAAA... 尾（基因组无 A）', 12, BLUE, 700)

    s.text(112, 412, 'Intrapriming 假截断（内含子内部天然含连续 AAAAAAAA 序列）：', 14, CORAL, weight=700)
    s.rect(112, 432, 184, 34, PALE, r=6, stroke=MUTED, stroke_width=1.5)
    center(s, 204, 454, 'Exon 1 + 截断内含子', 12, INK, 700)
    s.rect(306, 432, 392, 34, ROSE, r=6, stroke=CORAL, stroke_width=2)
    center(s, 502, 454, '基因组自有 AAAAAAAA 骗来 oligo-dT！', 12, CORAL, 700)
    s.text(112, 504, '• 投影回基因组检查 3′ 下游 20 bp：%A ≥ 60%–75% 或 ≥6 连续 A 即抓获！', 13, INK)

    smart_card(s, 78, 572, 678, 224, PALE, '如果不清洗 Intrapriming 会发生什么灾难？',
               ('• 高达半数标注在参考列表外的新“3′ UTR 极短未知转录本”与“内含子',
                '  新亚型”其实全部都是同一个 pre-mRNA 上的内部错误引物产物，直接',
                '  污染下游 APA 切换分析并将新基因发现假阳性拉高数倍！'), MUTED)

    smart_card(s, 842, 266, 678, 286, SKY, '实验测算：新发现短 3′ 端下游 20 bp 基因组腺苷酸 %A 分布', (), BLUE)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 30, 60, 90], [0, 60, 120], 100, 138, '3′ 末梢下游 20 bp 基因组 %A 比例', '密度分布 %', xmin=0)
    real_c = [(10, 65), (25, 92), (40, 45), (55, 12), (70, 3)]
    fake_c = [(50, 6), (65, 38), (78, 86), (88, 72), (96, 25)]
    s.poly([(xp(x), yp(y)) for x, y in real_c], TEAL, 3)
    s.poly([(xp(x), yp(y)) for x, y in fake_c], CORAL, 2.8, stroke_dasharray='6 4')
    s.line(xp(60), yp(0), xp(60), yp(120), GOLD_INK, 2, dash='5 4')
    center(s, xp(25), yp(104), '真 PAS 峰', 11, TEAL, 700)
    center(s, xp(82), yp(100), 'Intrapriming 假峰', 11, CORAL, 700)

    smart_card(s, 842, 572, 678, 224, MINT, '如何真·免疫 Intrapriming？正交对比 ONT Direct RNA (DRS)',
               ('• 因为 ONT DRS 不经任何体外寡聚 dT 反转录扩增，而是拿蛋白接头直接贴在天然',
                '  末端带电的 poly(A) 尾巴牵引穿孔——内含子里的基因组内部 A 根本没尾可接，',
                '  天然完全免疫 Intrapriming 伪影！'), TEAL)

    s.foot('SQANTI3 intrapriming audit: inspect downstream 20 bp genomic %A >= 60-75% & A-stretch.')
    return s.save(dict(
        downstream_window_bp=20,
        genomic_a_cutoff_pct=[60, 75],
        immune_platform='ONT Direct RNA (DRS)',
    ))


def pacbio_vs_ont_drs():
    s = FullRNASVG('17-01-pacbio-hifi-vs-ont-drs-cdna.svg',
                   '全长三大路线选型对比：PacBio Iso-Seq (HiFi) vs ONT cDNA vs ONT Direct RNA',
                   'Iso-Seq Q20–Q30+ 最稳妥界定微外显子剪接但丢掉修饰；ONT DRS RNA004 零反转录直测原生 m6A/ψ 与真实 poly(A) 尾长', 920)
    pair(s, 678,
         ('cDNA 反转录路线（PacBio Iso-Seq & ONT cDNA）', '精度极高或通量极大，但必然携带 RT 伪影且抹掉 RNA 修饰'),
         ('Direct RNA (DRS RNA004)：原生态零 RT 单分子穿孔', '唯一真·免疫 PCR/RT 偏倚，直读 poly(A) 长与 m6A/假尿嘧啶'))

    smart_card(s, 78, 266, 678, 168, SKY, '1. PacBio Iso-Seq / Kinnex (HiFi CCS)',
               ('• 读长精度高达 Q20–Q30+ (>99.9%)，几乎无 Indel 误差；',
                '• 最擅长单碱基微剪接边界确认、体细胞突变等位定相与融合基因精校。'), BLUE)
    smart_card(s, 78, 452, 678, 168, SAND, '2. ONT PCR-cDNA / Direct cDNA',
               ('• 成本低廉且 PromethION 单片输出千万级海量全长数，极利定量统计功效；',
                '• 注意精度略低（约 Q14–Q20）且同样存在反转录内引发及模板跳转伪影。'), GOLD_INK)
    smart_card(s, 78, 638, 678, 158, MINT, '3. ONT Direct RNA Sequencing (DRS, RNA004)',
               ('• 全平台唯一不经过任何 RT 逆转录与 PCR！原生保留真实 m6A / ψ 与 poly(A) 长度。',), TEAL)

    smart_card(s, 842, 266, 678, 252, ROSE, '科研避坑：不同实验目的到底该选谁？',
               ('1. 要做精细转录本参考注释重构（LRS-GENCODE 更新）：选 PacBio Iso-Seq / Kinnex',
                '   （或 ONT + Illumina 短读矫正）保住零错剪接界；',
                '2. 要做海量单细胞/差异定量兼控预算：Kinnex 单细胞或 ONT cDNA；',
                '3. 要测定“修饰 m6A 化学计量比 + poly(A) 尾动态 + 剪接协同”：必选 ONT DRS！'), CORAL)

    smart_card(s, 842, 538, 678, 258, PALE, 'ONT DRS 的两大物理局限边界',
               ('• 起始核酸投入要求相对较高（经典需微克级总 RNA / 数百 ng 纯化 polyA RNA）；',
                '• 因为测序马达蛋白从 3′ 端向 5′ 端牵拉读穿，超长分子途中偶发停孔断裂，',
                '  致使极大跨度转录本的 5′ 最前端出现略高于 HiFi 的缓慢读段覆盖衰减。'), MUTED)

    s.foot('Long-read RNA platform selection: HiFi Q20-Q30+ splice fidelity vs ONT DRS RNA004 native RNA.')
    return s.save(dict(
        platforms=['PacBio Iso-Seq (HiFi)', 'ONT cDNA', 'ONT Direct RNA (DRS)'],
        hifi_quality='Q20-Q30+',
        drs_chemistry='RNA004',
    ))


def sqanti3_categories():
    s = FullRNASVG('17-02-sqanti3-fsm-ism-nic-nnc.svg',
                   'SQANTI3（Tardáguila / Pardo-Palacios）四大结构分类：FSM / ISM / NIC / NNC',
                   'SQANTI3 将长读长模型分为全匹配 FSM、不完全匹配 ISM、已知位点新组合 NIC（新亚型富矿）与含未知剪接点 NNC（兼含高危伪影）', 920)
    pair(s, 678,
         ('对照已知参考剪接链（GENCODE）四大结构类别', '一眼区别高可信注释（FSM）、截断残片（ISM）与真假新异构'),
         ('关键警示：ISM 多为 5′/3′ 碎片，NNC 必须查 GT-AG 与短读', '未经 SQANTI3 清洗的长读长列表可含 40%–70% 建库拼接假货'))

    smart_card(s, 78, 266, 678, 286, SKY, '剪接链结构示意图（对比 Reference Exon 1–2–3–4）', (), BLUE)
    for y0, col, fill, lbl, desc in [
        (332, BLUE, SKY, 'FSM', '1 — 2 — 3 — 4 全部内含子剪接链完全一模一样！'),
        (386, GOLD_INK, SAND, 'ISM', '      2 — 3 — 4 缺失 5′ 端（警惕建库中断/Intrapriming）'),
        (440, TEAL, MINT, 'NIC', '1 —     3 — 4 仅含已知供/受体接头的新跳接组合！'),
        (494, CORAL, ROSE, 'NNC', '1 — [新接头2b] — 4 至少包含 1 个参考未收录的新位点'),
    ]:
        s.rect(108, y0, 74, 38, fill, r=6, stroke=col, stroke_width=2)
        center(s, 145, y0 + 24, lbl, 13, col, 700)
        s.text(196, y0 + 24, desc, 13, INK, weight=700 if lbl in ('FSM', 'NIC') else 400)

    smart_card(s, 78, 572, 678, 224, MINT, '哪几类能放心收进新转录本列表？SQANTI3 筛选金律',
               ('• FSM：最高可信骨干，直接遗传注释功能与定量主力；',
                '• ISM：除非带 CAGE-seq TSS 支持 + 保守 PAS，默认不作独立新短异构体申报；',
                '• NIC：已知剪接点重新配对组合，假阳率低、新功能蛋白域发掘金矿！'), TEAL)

    smart_card(s, 842, 266, 678, 168, ROSE, 'NNC（Novel Not In Catalog）的双刃剑警示',
               ('• 既隐藏真·肿瘤异常隐蔽外显子激活与跨物种进化新接头；',
                '• 又是比对错位、ONT 同聚物误差与 RT-Switching 假剪接最大重灾区！'), CORAL)
    smart_card(s, 842, 452, 678, 168, SKY, 'SQANTI3 自动融合四类正交验证证据（Rules / ML）',
               ('1. 5′ TSS 距离实测 CAGE / ATAC 峰；  2. 3′ 下游 %A（防 Intrapriming）；',
                '3. 规范 GT-AG 接头与 RTS_stage；     4. 配套 Illumina 短读 SJ 全横跨验证。'), BLUE)
    smart_card(s, 842, 638, 678, 158, PALE, '为何 LRGASP 国际评测警告“未经滤波长读库含 40%–70% 伪型”？',
               ('• 长读本身不自动等于正确全长模型，必须叠加 SQANTI3 质控过滤器才可发榜。',), MUTED)

    s.foot('Tardáguila et al., Genome Res 2018; Pardo-Palacios et al., Nat Methods 2024 (SQANTI3 & LRGASP).')
    return s.save(dict(
        categories=['FSM', 'ISM', 'NIC', 'NNC'],
        artifact_fraction_unfiltered_pct=[40, 70],
        canonical_splice_signal='GT-AG',
    ))


def rt_switching_splice():
    s = FullRNASVG('17-02-rt-switching-noncanonical-splice.svg',
                   '反转录模板切换假剪接（RT-Switching）机理与非规范剪接红线过滤',
                   'RT 酶遇 RNA 茎环与 4–10 bp 同向直接重复 DR 时跨环抄近路切掉中间序列，伪造出非规范假内含子；SQANTI3 扫描 RTS 并核查 GT-AG 与短读 SJ 拦截', 920)
    pair(s, 678,
         ('RT-Switching 作案过程：同向直接重复（DR）诱发跳环', 'RT 酶把外显子中间那段直接绕过，比对器当成假内含子切割'),
         ('四道拦截锁：DR 扫描 + GT-AG + 短读 SJ + 禁用单读段', '凡命中 RT_switching = TRUE 且无短读支撑一律剔除'))

    smart_card(s, 78, 266, 678, 286, ROSE, '单链 RNA 发卡环抄近路图解：直接重复序列 DR（4–10 bp）骗过 RT 酶', (), CORAL)
    s.rect(112, 344, 150, 40, SKY, r=6, stroke=BLUE, stroke_width=2)
    center(s, 187, 369, '外显子左半 (含 DR1)', 12, BLUE, 700)
    s.rect(282, 344, 184, 40, PALE, r=6, stroke=MUTED, stroke_width=1.5)
    center(s, 374, 369, '发卡二级结构被跳过!', 12, CORAL, 700)
    s.rect(486, 344, 198, 40, SKY, r=6, stroke=BLUE, stroke_width=2)
    center(s, 585, 369, '外显子右半 (含相同 DR2)', 12, BLUE, 700)
    s.line(235, 392, 520, 392, CORAL, 2.5, dash='5 4', arrow=True)
    center(s, 378, 424, 'RT 酶从 DR1 直接跳槽到 DR2 继续扩增！', 13, CORAL, 700)
    s.text(112, 470, '• 生成的 cDNA 比对回基因组时中间凭空少掉一大块：既不是真内含子，两端也没有', 13, INK)
    s.text(112, 508, '  真核剪接体识别的经典 GT-AG 二核苷酸，完美伪装成一个“奇特新 NNC 剪接位点”！', 13, INK)

    smart_card(s, 78, 572, 678, 224, MINT, 'SQANTI3 如何抓获这种天衣无缝的“分子剪辑魔术”？',
               ('• RTS_stage 自动化检查：逐一比对每个新假内含子上游末端邻近 vs 下游末端',
                '  邻近区间，只要找到 ≥ 4–8 bp 100% 完全一样的同向直接重复序列（Direct Repeats）',
                '  立即标注 RT_switching = TRUE 报警清除！'), TEAL)

    smart_card(s, 842, 266, 678, 168, SKY, '防线一：强制筛选规范剪接信号（GT-AG / GC-AG / AT-AC）',
               ('• 真核 U2/U12 剪接体 99%+ 严守上述三种二核苷酸边界；非规范新接头几乎',
                '  全是对齐错误、ONT 移码滑移或 RT 跳环！除非带高深度短读验证否则一票否决。'), BLUE)
    smart_card(s, 842, 452, 678, 168, SAND, '防线二：配套同源短读长（Illumina Short-Read SJ）交叉保真',
               ('• 拿高准确度短读 STAR SJ.out.tab 验证新长读接头是否有 ≥ 2–3 条精确跨剪读段',
                '  零错配支持——瞬间清扫长读低覆盖带来的大部分假剪接边缘！'), GOLD_INK)
    smart_card(s, 842, 638, 678, 158, PALE, '防线三：淘汰“孤儿单分子支持”（Singleton Exclusion）',
               ('• 凡跨样本均只有 1 条 FLNC 孤零零支持的新结构一律踢出，通常建议 ≥ 2–3 条起。',), MUTED)

    s.foot('Houseley & Tollervey 2010 (RT template switching at 4-10 bp direct repeats); SQANTI3 RTS_stage filter.')
    return s.save(dict(
        direct_repeat_bp=[4, 10],
        canonical_junctions=['GT-AG', 'GC-AG', 'AT-AC'],
        sqanti_flag='RT_switching',
    ))


def isoquant_bambu_flair():
    s = FullRNASVG('17-02-isoquant-bambu-flair-benchmark.svg',
                   '长读长转录本发现与定量三巨头对比：IsoQuant、Bambu 与 FLAIR',
                   'IsoQuant（Prjibelski, Nat Biotechnol 2023）以内含子拓扑图严压假阳性；Bambu 用 NDR 校准新发现率；FLAIR 善借短读修正低精度边缘', 920)
    pair(s, 678,
         ('发现精密度 vs 灵敏度之战（LRGASP 权威基准）', '截断碎片会误导常规外显子拼接产生巨量假异构体'),
         ('三大引擎核心机制对照与生产选型决策指南', 'IsoQuant 控假最优，Bambu 调 NDR 极灵活，FLAIR 适混修'))

    smart_card(s, 78, 266, 678, 168, SKY, 'IsoQuant（Prjibelski et al., Nat Biotechnol 2023）',
               ('• 首创以内含子链结构图（Intron Graphs）替代易碎的外显子拼图；',
                '• 对 ONT 剪接偏移与 5′ 轻微截断极为鲁棒，同时支持参考与完全无参考从头重构。'), BLUE)
    smart_card(s, 78, 452, 678, 168, MINT, 'Bambu（Chen et al., Nat Methods 2023）',
               ('• R/Bioconductor 主力：汇总全队列样本新接头构建统一增强上下文预测模型；',
                '• 通过直观单旋钮 NDR（Novel Discovery Rate）严格卡住新亚型假阳性比例！'), TEAL)
    smart_card(s, 78, 638, 678, 158, SAND, 'FLAIR（Tang et al., Nat Commun 2020）',
               ('• align → correct → collapse → quantify 模块流；支持输入同源短读 SJ 纠偏边缘。',), GOLD_INK)

    smart_card(s, 842, 266, 678, 286, ROSE, 'LRGASP 评测定性边界：精确率（Precision）vs 假新发现爆炸', (), CORAL)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 60, 120], 2.5, 138, '长读长组装定量工具比较', '已知模型精确率 %', xmin=0)
    for x0, val, fill, lbl in [(0.55, 88, BLUE, 'IsoQuant'), (1.30, 84, TEAL, 'Bambu(NDR调)'), (2.05, 36, GOLD_INK, '未滤波粗聚类')]:
        bx = xp(x0) - 28
        by = yp(val)
        s.rect(bx, by, 56, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 842, 572, 678, 224, PALE, '工程实战组合推荐（2024+ 最佳实践）',
               ('• 单样本/多队列发现 + 单细胞长读长兼容：首选 IsoQuant（或 Bambu NDR ≤ 0.2）；',
                '• 完成后务必串联 SQANTI3 检查 FSM/ISM/NIC/NNC 占比、清除 RT-Switching 与',
                '  Intrapriming 后再以高质量滤波目录回算表达计数做下游 DTU 切换分析！'), MUTED)

    s.foot('Prjibelski et al., Nat Biotechnol 2023 (IsoQuant); Chen et al., Nat Methods 2023 (Bambu); Tang et al. (FLAIR).')
    return s.save(dict(
        isoquant_ref='Prjibelski et al., Nat Biotechnol 2023',
        bambu_ref='Chen et al., Nat Methods 2023',
        flair_ref='Tang et al., Nat Commun 2020',
        intron_graph=True,
    ))


FIGURES = [
    isoseq_pipeline,
    internal_intrapriming,
    pacbio_vs_ont_drs,
    sqanti3_categories,
    rt_switching_splice,
    isoquant_bambu_flair,
]

if __name__ == '__main__':
    p = ArgumentParser()
    p.add_argument('--no-audit', action='store_true')
    args = p.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    for fn in FIGURES:
        path = fn()
        if not args.no_audit:
            audit(path)
        print('OK', path.name)
