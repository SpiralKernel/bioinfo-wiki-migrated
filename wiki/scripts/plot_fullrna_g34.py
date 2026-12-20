#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 17 Chapters 03–04."""

from argparse import ArgumentParser
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_spatial_g12 import audit, smart_card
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


def mas_isoseq_kinnex():
    s = FullRNASVG('17-03-mas-isoseq-kinnex-concatenation.svg',
                   'MAS-ISO-seq / PacBio Kinnex（Al’Khafaji 2023）：编程串联使通量飙升 12–32 倍',
                   '单细胞 cDNA 仅 ~1.0–1.5 kb 严重浪费 15–20 kb HiFi 读长；MAS-ISO-seq 编程串联 8–16 个 cDNA 经 skera 拆分输出 12–32× 通量增益', 920)
    pair(s, 678,
         ('传统单细胞 Iso-Seq 效率困境：大炮打蚊子', '每次聚合酶能力跑 15–20 kb，单测 1.2 kb 小分子太贵'),
         ('MAS-ISO-seq / Kinnex 编程串联拼车（12–32× 通量）', 'USER 酶定向连接 8–16 分子，测后按接头标签 skera 精准拆包'))

    smart_card(s, 78, 266, 678, 286, SKY, 'cDNA 编程串联阵列（MAS Array）与 skera 无损解码架构', (), BLUE)
    for k in range(4):
        x0 = 104 + k * 155
        s.rect(x0, 344, 128, 48, MINT, r=6, stroke=TEAL, stroke_width=2)
        center(s, x0 + 64, 372, f'cDNA #{k+1} (CB+UMI)', 11, TEAL, 700)
        if k < 3:
            s.rect(x0 + 130, 354, 22, 28, SAND, r=3, stroke=GOLD_INK, stroke_width=1.5)
            center(s, x0 + 141, 372, 'L', 10, GOLD_INK, 700)
    s.text(104, 434, '• 依次串联 8 至 16 个单细胞短分子 → 凑足 ~12–20 kb 最优高产 PacBio HiFi 阵列！', 13, BLUE, weight=700)
    s.text(104, 470, '• 测完经 skera 工具识别各连接标签 L，瞬间无损拆回各自携带 CB + UMI 的独立全长分子！', 13, TEAL)
    s.text(104, 506, '• 全长通量瞬间暴增 12–32×，单颗测序芯片就能喂饱大规模单细胞发育/肿瘤图谱！', 13, INK)

    smart_card(s, 78, 572, 678, 224, PALE, '串联长度为何刚好定在 8–16 个 cDNA（12–20 kb）？',
               ('• PacBio Revio / Sequel IIe 环形共识测序存在最佳插入片段物理曲线：过短则',
                '  大部分单圈时间浪费在跑接头上；而长至 12–20 kb 既能保障 >Q20–Q30 CCS 精度',
                '  又让每个 ZMW 零模波导孔每小时吐出的有效信息量达到最高峰！'), MUTED)

    smart_card(s, 842, 266, 678, 286, MINT, '全长转录本有效通量增益对比（标准单细胞 vs MAS-ISO-seq）', (), TEAL)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 15, 30], 2.5, 36, '测序方案比较', '相对有效全长产出 (×)', xmin=0)
    for x0, val, fill, lbl in [(0.7, 1.0, MUTED, '传统单分子: 1×'), (1.7, 22.0, BLUE, 'Kinnex / MAS: 12–32×')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 12, fill, 700)

    smart_card(s, 842, 572, 678, 224, SAND, '警惕串联环节的假连接与低效率片段偏差',
               ('• 确保 skera 严格设定匹配接头评分阈值；若因标签残留污染未能完整切开的二联体',
                '  读段，后续必须由 isoseq refine 与 SQANTI3 再次排查剔除假融合！'), GOLD_INK)

    s.foot("Al'Khafaji et al., Nat Biotechnol 2023 (MAS-ISO-seq / PacBio Kinnex, 8-16x concatenation, 12-32x gain).")
    return s.save(dict(
        mas_ref="Al'Khafaji et al., Nat Biotechnol 2023",
        concatenation_fold=[8, 16],
        throughput_gain_fold=[12, 32],
        deconcat_tool='skera',
    ))


def sc_barcode_umi_rescue():
    s = FullRNASVG('17-03-sc-longread-barcode-umi-rescue.svg',
                   '单细胞长读长细胞条码（Cell Barcode）与 UMI 容错编辑距离找回机制',
                   '长读长直接零容错匹配 10x 16 bp 条码将丢失大量分子；须以同源短读白名单为靶，借 Edit Distance ≤ 1–2 召回并做定向 UMI 去重', 920)
    pair(s, 678,
         ('零容错精确匹配陷阱：长读小错 1 碱基丢掉整条全长', '16 bp 细胞条码加上 10–12 bp UMI 只要落进 1 个 Indel 就废'),
         ('短读白名单引导 + 编辑距离容错找回（Edit Distance ≤ 2）', '以同批 Illumina 建出的高可信细胞盘为靶心定向纠偏'))

    smart_card(s, 78, 266, 678, 252, ROSE, '为什么长读段里的 Cell Barcode 不能拿短读零容错硬配？',
               ('• 10x 芯片每条分子同时绑定了 16 bp 细胞条码 (CB) 与 10–12 bp UMI；',
                '• 当测序精度稍弱（如早期 ONT 单读 Q12–Q15）或聚酶出现局部同聚物滑移时，',
                '  CB 内部仅缺 1 个碱基（1 bp Indel）就会导致精确哈希查表完全落空；',
                '• 不做容错匹配，极易白白废弃 30%–70% 最昂贵的全长异构体信号！'), CORAL)

    smart_card(s, 78, 538, 678, 258, SKY, '生信挽救标准流（wf-single-cell / FLAMES / Sicelore）',
               ('1. 建议：分取同管 10x cDNA 的一小份加跑低深度廉价 Illumina 建短读高纯细胞白名单；',
                '2. 纠偏召回：把长读条码与白名单做全局编辑距离搜索（Edit Distance ≤ 1–2）；',
                '3. 若存在极少数唯一最佳候选匹配且距离合格，立即强行修正挂回对应细胞 ID！',
                '4. 若恰好与两个不同白名单并列同等近距（Ambiguous），果断丢弃绝不串细胞！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '长读下 UMI 去重必须防止“把同一 PCR 副本数两遍”',
               ('• 问题：同一颗原始 mRNA 分子扩增出来的 5 条副本，其中 1 条在 12 bp UMI 里',
                '  恰巧多出一个碱基替换错误；直接做 exact string set 去重就会错算成 2 个！',
                '• 对策：对同基因/同异构体+同细胞下 UMI 聚簇执行定向编辑距离去重（1–2 mismatch /',
                '  Levenshtein 合并），严守单分子真实 UMI 拷贝唯一计数。'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '无短读辅助时的自举白名单方案（Knee-plot 自检）',
               ('• 当预算受限只有纯 Kinnex / ONT 数据而无配套 Illumina 短读白名单时，先统计',
                '  精确命中官版 737K/3M 通用 10x 条码池的 UMI 膝形曲线找出高置信真细胞核心，',
                '  再拿这批自身收敛出的高信噪真细胞名单作内部参考盘回捞其余微偏长读段！'), MUTED)

    s.foot('Long-read scRNA-seq rescue: guided short-read whitelist + Levenshtein edit distance <= 1-2 & directional UMI dedup.')
    return s.save(dict(
        cb_length_bp=16,
        umi_length_bp=[10, 12],
        edit_distance_cutoff=[1, 2],
        tools=['wf-single-cell', 'FLAMES', 'Sicelore'],
    ))


def isoform_switching():
    s = FullRNASVG('17-03-isoform-switching-masks-gene-fc.svg',
                   '异构体切换（Isoform Switching）：基因总表达不变下的生死功能大逆转',
                   '例如 BCL2L1 从抗凋亡 Bcl-xL (100+0) 切换为促凋亡 Bcl-xS (20+80) 时，总基因 log2FC = 0.0 完全瞒过 DESeq2，需用 DTU 模型检测', 920)
    pair(s, 678,
         ('传统 Gene-level 统计盲区：正负相抵（log2FC = 0）', '无论如何深测，两个反向异构体相加永远得出“基因无差异”'),
         ('差异转录本使用率 DTU（IsoformSwitchAnalyzeR / satuRn）', '检验各亚型占比变动并映射至 Pfam 蛋白功能结构域丢失'))

    smart_card(s, 78, 266, 678, 286, ROSE, 'BCL2L1 (Bcl-x) 经典静默切换算例：总数同为 100 却走向细胞凋亡！', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0, 50, 100], 2.5, 115, '条件组与异构体组成', '分子计数', xmin=0)
    for x0, val, fill, lbl in [
        (0.45, 98, BLUE, 'Ctrl Bcl-xL:100'),
        (0.95, 2, TEAL, 'xS:0'),
        (1.65, 20, BLUE, 'Trt xL:20'),
        (2.15, 80, CORAL, 'Trt Bcl-xS:80!'),
    ]:
        bx = xp(x0) - 20
        by = yp(val)
        s.rect(bx, by, 40, max(yp(0) - by, 4), fill, r=3, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, PALE, '为什么不能直接拿异构体矩阵硬套普通 DESeq2？',
               ('• 普通基因差异表达只问“绝对计数高没高”，一旦整个基因总转录上涨 3 倍、但各亚型',
                '  比例依旧 50% vs 50%，普通检验也会误报“两条亚型全显著上调”，实则毫无剪接切换；',
                '• DTU（Differential Transcript Usage）聚焦亚型使用比例变化：ΔIF = 0.0 → 0.8！'), MUTED)

    smart_card(s, 842, 266, 678, 252, SKY, '专业 DTU 检验模型矩阵与单细胞适配工具',
               ('• 批量/伪混池层面：IsoformSwitchAnalyzeR (整合 DEXSeq / satuRn) 检验比例显著偏移；',
                '• 极稀疏单细胞维度：将同簇细胞汇总成 Pseudobulk 再跑 satuRn / Swish / DTUrtle，',
                '  兼顾单细胞稀疏零膨胀控制与生物重复假阳性隔离（防细胞间自相关）。'), BLUE)

    smart_card(s, 842, 538, 678, 258, MINT, '结构域命运注释：把剪接切换真正翻译成生物机制',
               ('1. 蛋白结构域（Pfam / InterPro）：是否刚好剪掉了核心激酶域或跨膜锚定域？',
                '2. NMD 敏感预测：引入提前终止密码子（PTC > 50–55 nt 于末接头上游）导致快速降解？',
                '3. 信号肽 / 无序区（SignalP / IUPred）：原本分泌蛋白是否变成了留在胞质的截短变体？'), TEAL)

    s.foot('Vitting-Seerup & Sandelin, Bioinformatics 2019 (IsoformSwitchAnalyzeR); Gilis et al. (satuRn DTU).')
    return s.save(dict(
        example_gene='BCL2L1',
        gene_total_count_ctrl=100,
        gene_total_count_trt=100,
        gene_log2fc=0.0,
        dtu_tools=['IsoformSwitchAnalyzeR', 'satuRn', 'DEXSeq', 'Swish'],
    ))


def apa_escape_mechanism():
    s = FullRNASVG('17-04-apa-proximal-distal-mirna-escape.svg',
                   '可变多聚腺苷酸化（APA）：近端位点缩短 3′ UTR 逃逸 miRNA 抑制机理',
                   '超 70% 哺乳动物基因存在多个 PAS；细胞癌变与激活切换至近端位点切短 3′ UTR，甩掉 miRNA 与 RBP 降解区令蛋白产量大幅飙升', 920)
    pair(s, 678,
         ('静息分化组织偏好远端 PAS（长 3′ UTR 严格控稳）', '保留完整 3′ UTR 上的大量抑癌 miRNA（let-7）及 ARE 降解开关'),
         ('癌变/增殖激活切换近端 PAS（短 3′ UTR 疯狂产蛋白）', 'CDS 蛋白编码分毫不改，却甩脱上游全部转录后刹车间！'))

    smart_card(s, 78, 266, 678, 286, SKY, '结构对照：远端 Distal PAS vs 近端 Proximal PAS 的分子开关结局', (), BLUE)
    s.text(112, 326, '远端 PAS（正常静息细胞 — 长尾巴严控蛋白输出）：', 14, TEAL, weight=700)
    s.rect(112, 344, 180, 34, SKY, r=5, stroke=BLUE, stroke_width=2)
    center(s, 202, 366, 'CDS 编码区', 12, BLUE, 700)
    s.rect(294, 344, 390, 34, ROSE, r=5, stroke=CORAL, stroke_width=1.5)
    center(s, 489, 366, '长 3′ UTR（密布 miRNA let-7 与 RBP 降解靶点 → 翻译被抑制!）', 12, CORAL, 700)

    s.text(112, 412, '近端 PAS（肿瘤/快速分裂 — 砍短尾巴逃逸降解与微RNA拦截）：', 14, CORAL, weight=700)
    s.rect(112, 432, 180, 34, SKY, r=5, stroke=BLUE, stroke_width=2)
    center(s, 202, 454, 'CDS 编码区', 12, BLUE, 700)
    s.rect(294, 432, 92, 34, MINT, r=5, stroke=TEAL, stroke_width=2)
    center(s, 340, 454, '短 3′ UTR', 12, TEAL, 700)
    s.text(398, 454, '+ AAAAA... （甩掉所有抑癌刹车，蛋白暴涨数倍！）', 13, TEAL, weight=700)
    s.text(112, 504, '• 常规仅定量基因总数或外显子覆盖时，此类极高威胁 APA 转换极易隐身错过！', 13, INK)

    smart_card(s, 78, 572, 678, 224, SAND, '两大 APA 生物学分支：串联 3′ UTR APA vs 内含子 APA (IPA)',
               ('• 串联 3′ UTR APA（最普遍）：不改任何编码氨基酸，纯靠改 3′ UTR 调控半衰期与核输出；',
                '• 内含子 APA（Intronic APA, IPA）：切刀落在内部内含子直接砍出截短甚至无功能的',
                '  截断变体蛋白（常见于白血病抑癌基因失活机制，无需 DNA 突变即可失能！）。'), GOLD_INK)

    smart_card(s, 842, 266, 678, 252, MINT, '全局长度迁移规律（Global 3′ UTR Shortening / Lengthening）',
               ('• 快速增殖与肿瘤微环境：普遍发生全局 3′ UTR 缩短（Proximal shift），',
                '  解除众多周期调控基因与原癌基因的外在抑制；',
                '• 神经分化与脑组织成熟：反呈全局显著 3′ UTR 极度延长（Distal shift），',
                '  利用长尾巴上丰富定位信号把特定 mRNA 精准运往远端轴突突触！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '超过 70% 的哺乳动物基因携多重 PAS',
               ('• Sandberg et al., Science 2008 & Mayr / Bartel 2009 确立短 3′ UTR 逃逸抑癌规律；',
                '• 评估 APA 不仅要测出位点移位，还建议对切掉区段跑 TargetScan / RBPmap 富集。'), MUTED)

    s.foot('Sandberg et al., Science 2008; Mayr & Bartel, Cell 2009 (3′ UTR shortening escapes miRNA repression).')
    return s.save(dict(
        genes_with_multiple_pas_pct=70,
        apa_types=['Tandem 3′ UTR APA', 'Intronic APA (IPA)'],
        miRNA_escape=True,
    ))


def dapars_qapa_apalyzer():
    s = FullRNASVG('17-04-dapars-vs-qapa-apalyzer-short-read.svg',
                   '短读长 RNA-seq 推算 APA 算法对比：DaPars、QAPA 与 APAlyzer',
                   '无已知注释可用时 DaPars 找覆盖落差拐点算 PDUI；QAPA 借 PolyASite+Salmon 稳健定量 PAU；APAlyzer 则结合 PolyA_DB 同步兼顾内含子 IPA', 920)
    pair(s, 678,
         ('覆盖台阶派 DaPars vs 特征库伪比对派 QAPA / APAlyzer', '普通 150 bp RNA-seq 无 polyA 捕获能力，全凭数学模型反演'),
         ('短读反演最大盲区：建库 3′ 衰减与近距 PAS 模糊混叠', '当两 PAS 相距 < 150 bp 时必须依靠长读或 3′-end 测序破局'))

    smart_card(s, 78, 266, 678, 168, ROSE, '1. DaPars / DaPars2（Xia et al., Nat Commun 2014）',
               ('• 不预设库：搜索 3′ UTR 上高覆盖跌向低覆盖的最佳两段线性断点算出 PDUI；',
                '• 优势是能发现未收录近端转变；劣势是极其脆弱于 3′ 建库衰变斜坡假拐点！'), CORAL)
    smart_card(s, 78, 452, 678, 168, SKY, '2. QAPA（Ha et al., Genome Biology 2018）',
               ('• 拿 PolyASite 精准末端库建候选异构索引并交 Salmon 极速伪比对出 PAU 占比；',
                '• 抗随机波动与建库斜面性能大幅胜过 DaPars，但不识别库外新奇未知 PAS。'), BLUE)
    smart_card(s, 78, 638, 678, 158, MINT, '3. APAlyzer（Wang & Tian, Bioinformatics 2020）',
               ('• 依赖 PolyA_DB 比较公共 cUTR 与远端 aUTR 覆盖比（RE），同时直接检验内含子 IPA！',), TEAL)

    smart_card(s, 842, 266, 678, 286, SAND, 'DaPars 两段阶梯拟合直觉与建库衰减假象预警', (), GOLD_INK)
    xp, yp = axes(s, 952, 350, 290, 116, [0, 500, 1000, 1500], [0, 50, 100], 1600, 115, '3′ UTR 坐标 (bp)', '深度 %', xmin=0)
    step_c = [(50, 92), (480, 90), (560, 28), (1100, 26), (1480, 24)]
    slope_c = [(50, 94), (400, 74), (800, 54), (1200, 32), (1480, 12)]
    s.poly([(xp(x), yp(y)) for x, y in step_c], BLUE, 3)
    s.poly([(xp(x), yp(y)) for x, y in slope_c], CORAL, 2.5, stroke_dasharray='6 4')
    key(s, 1265, 382, '真实近端拐点', BLUE)
    key(s, 1265, 414, '建库衰减假坡', CORAL)

    smart_card(s, 842, 572, 678, 224, PALE, '短读长反演两条必查质量过滤底线',
               ('• 对总表达极低基因（覆盖度平均 < 10–20×）严禁汇报任何 PDUI 或 PAU 差异！',
                '• 若研究主要关注距离仅相差 50–150 bp 的紧凑双 PAS 切换，直接放弃短读',
                '  改采 QuantSeq 3′ mRNA-seq / PAS-seq 或 ONT Direct RNA 直测结局！'), MUTED)

    s.foot('Xia et al., Nat Commun 2014 (DaPars); Ha et al., Genome Biol 2018 (QAPA); Wang & Tian, Bioinformatics 2020 (APAlyzer).')
    return s.save(dict(
        dapars_ref='Xia et al., Nat Commun 2014',
        qapa_ref='Ha et al., Genome Biol 2018',
        apalyzer_ref='Wang & Tian, Bioinformatics 2020',
        short_read_blind_distance_bp=150,
    ))


def longread_pas_hexamer():
    s = FullRNASVG('17-04-longread-direct-pas-hexamer.svg',
                   '长读长直测 Poly(A) 位点精准聚类、AAUAAA 六聚体审计与剪接偶联',
                   '长读与 PAS-seq 按 20–30 nt 窗聚拢末端众数消除 ±10–20 nt 切割微抖动，必须在切割上游 -10~-30 nt 检验 AAUAAA/AUUAAA 六聚体（占 ~70%–80%）', 920)
    pair(s, 678,
         ('从猜台阶到直读尾：单碱基峰聚簇（LAPA / TAPAS）', '在 20–30 nt 窗口合并切割抖动，同时揭露外显子剪接—加尾偶联'),
         ('铁面真伪审计线：上游 -10~-30 nt AAUAAA 保守信号', '缺乏规范 PAS 信号而下游高 %A 者统统踢回 Intrapriming 假象堆'))

    smart_card(s, 78, 266, 678, 286, SKY, '物理切割点上游精准空间结构：-10 到 -30 nt 六聚体锚区', (), BLUE)
    s.rect(118, 360, 145, 48, MINT, r=6, stroke=TEAL, stroke_width=2)
    center(s, 190, 388, 'AAUAAA / AUUAAA', 13, TEAL, 700)
    center(s, 190, 344, '-10 ~ -30 nt 上游', 12, BLUE, 700)
    s.line(263, 384, 348, 384, INK, 2, arrow=True)
    s.rect(352, 360, 130, 48, SAND, r=6, stroke=GOLD_INK, stroke_width=2)
    center(s, 417, 388, '切割 CS 众数 (±20nt)', 12, GOLD_INK, 700)
    s.rect(496, 360, 196, 48, ROSE, r=6, stroke=CORAL, stroke_width=1.5)
    center(s, 594, 388, '下游 U/GU-rich (CstF)', 12, CORAL, 700)
    s.text(118, 456, '• AAUAAA 与 AUUAAA 合计占人类真实功能 poly(A) 位点约 70%–80%；', 13, INK)
    s.text(118, 496, '• 切刀天然有 ±10–20 nt 微小位置抖动，聚成 20–30 nt PAS Cluster 再定众数最稳！', 13, INK)

    smart_card(s, 78, 572, 678, 224, MINT, '长读长的终极降维优势：揭示剪接与加尾的协同耦合（Splicing-APA）',
               ('• 只有一条长分子完整读出“前面选了外显子 3a 的分子，是不是 90% 都在',
                '  后面选择了近端 poly(A) 尾”；短读或纯末端 PAS-seq 永远看不到前段剪接连锁！'), TEAL)

    smart_card(s, 842, 266, 678, 286, SAND, '真实 PAS 簇 vs Intrapriming 假聚类的上游六聚体富集峰对比', (), GOLD_INK)
    xp, yp = axes(s, 962, 350, 420, 116, [-40, -20, 0, 20], [0, 40, 80], 25, 92, '相对切割位点 CS (nt)', 'AAUAAA 出现频率 %', xmin=-45)
    pas_p = [(-40, 3), (-30, 12), (-20, 74), (-10, 14), (0, 2), (20, 1)]
    fake_p = [(-40, 2), (-20, 3), (0, 2), (20, 3)]
    s.poly([(xp(x), yp(y)) for x, y in pas_p], TEAL, 3)
    s.poly([(xp(x), yp(y)) for x, y in fake_p], CORAL, 2.5, dash='6 4' if False else None, stroke_dasharray='6 4')
    center(s, xp(-18), yp(82), '-20 nt 典型峰!', 11, TEAL, 700)

    smart_card(s, 842, 572, 678, 224, PALE, '直接测 poly(A) 长度工具链（ONT DRS / HiFi FLNC）',
               ('• Dorado / nanopolish-polya / tailfindr 可直接由电流停留时间算出每条单分子',
                '  mRNA 精确携带了 30 个还是 250 个腺苷酸（调控稳定性和翻译潜能的关键指标）！'), MUTED)

    s.foot('Canonical PAS hexamers AAUAAA/AUUAAA (-10 to -30 nt, ~70-80%); 20-30 nt PAS cluster resolution.')
    return s.save(dict(
        hexamers=['AAUAAA', 'AUUAAA'],
        upstream_window_nt=[-30, -10],
        canonical_pas_pct=[70, 80],
        cluster_window_nt=[20, 30],
    ))


FIGURES = [
    mas_isoseq_kinnex,
    sc_barcode_umi_rescue,
    isoform_switching,
    apa_escape_mechanism,
    dapars_qapa_apalyzer,
    longread_pas_hexamer,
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
