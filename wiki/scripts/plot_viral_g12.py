#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 16 Chapters 01–02."""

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

OUT = ROOT / '16-病毒基因组与流行病学实时追踪/assets'


class ViralSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def host_depletion():
    s = ViralSVG('16-01-host-depletion-and-metavirome.svg',
                 '宏病毒组前处理：宿主 rRNA 剥离、Kraken2 筛查与极端覆盖度不均',
                 '临床鼻咽拭子病毒读段常仅占 0.01%–5%；须联用 fastp、SortMeRNA 与宿主减除提取 -f 12 双未比对池并用 Kraken2 监测污染', 920)
    pair(s, 678,
         ('原始临床宏转录组：95%+ 被宿主与 rRNA 淹没', '病毒有效读段低至 0.01%–5%，深度跨度却高达万倍'),
         ('三层物理+生信去污后进入专用组装图', 'SortMeRNA + Bowtie2 (-f 12) + Kraken2 实时警报'))

    smart_card(s, 78, 266, 678, 286, ROSE, '未清洗宏转录组 reads 真实构成与深度跨越危机', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2, 3], [0, 50, 100], 3.3, 115, '宏转录组文库序列来源', '原始读段占比 (%)', xmin=0)
    for x0, val, fill, lbl in [(0.6, 68, CORAL, '宿主rRNA: 68%'), (1.6, 28, GOLD_INK, '宿主mRNA/菌: 28%'), (2.6, 4, BLUE, '目标病毒: 0.01–5%')]:
        bx = xp(x0) - 28
        by = yp(val)
        s.rect(bx, by, 56, max(yp(0) - by, 4), fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 12, fill, 700)

    smart_card(s, 78, 572, 678, 224, PALE, '为何绝不能拿普通细菌/单倍体拼装参数硬拼宏病毒库？',
               ('• 病毒自身局部覆盖度常呈 10× 至 100,000× 极端剧烈波动；',
                '• 传统均匀覆盖组装器会把超高拷贝病毒当成高重复元件错剪断，并把',
                '  高深区随机测序误差气泡（Bubbles）积累变成虚假假分支。'), MUTED)

    smart_card(s, 842, 266, 678, 166, SKY, 'Step 1–2：fastp 切接头 + SortMeRNA 剥离宿主核糖体',
               ('• 切除接头与末尾 polyA/polyT 人工尾；剔除极高拷贝宿主与细菌 rRNA；',
                '• 显著减薄后续组装图内存占用并大幅消灭假同源连接毛刺。'), BLUE)
    smart_card(s, 842, 448, 678, 166, MINT, 'Step 3：宿主参考比对抽出 -f 12 纯净未映射读段池',
               ('• samtools view -b -f 12 仅提取双端均未贴中宿主基因组的纯净池；',
                '• 谨慎保留非人微生物交叉低相似读段，防止误把内源性逆转录病毒切片丢掉。'), TEAL)
    smart_card(s, 842, 630, 678, 166, SAND, 'Step 4：Kraken2 快速 k-mer 质控扫描监控杂菌与富集',
               ('• 组装前直观核查病毒载量是单一绝对主导株还是高杂菌多株混杂，',
                '  为下游选 rnaviralSPAdes de novo 或 ARTIC 参考组装定调。'), GOLD_INK)

    s.foot('临床宏病毒前处理常规流：fastp → SortMeRNA → Bowtie2 (-f 12) → Kraken2 QC → rnaviralSPAdes。')
    return s.save(dict(
        viral_read_pct_range=[0.01, 5.0],
        host_depletion_flag='-f 12',
        coverage_span_x=[10, 100000],
    ))


def reference_bias():
    s = ViralSVG('16-01-viral-denovo-vs-reference-bias.svg',
                   '参考引导比对的 Reference Bias 盲区：抹杀大型缺失 ORF8 Δ382 与新病毒',
                   '核苷酸一致性低于 75%–80% 时参考比对器拒绝映射，且常把 ORF8 Δ382 等大型连续缺失掩盖或误填参考碱基，须靠 de novo 组装无偏还原', 920)
    pair(s, 678,
         ('单线性参考比对共识（Mapping Consensus）三大盲区', '序列分化 >20% 直接掉包，大片段插入缺失被参考底色抹平'),
         ('de novo 从头组装恢复完整结构真实面貌', '不假设已知骨架，准确还原连续缺失 ORF8 Δ382 与新株插入'))

    smart_card(s, 78, 266, 678, 286, ROSE, '参考偏倚实战事故：ORF8 Δ382 大缺失被抹平与高分歧区掉包', (), CORAL)
    s.text(112, 326, '真实新发/变异毒株（真实丢掉整段 382 nt ORF8 序列）：', 14, TEAL, weight=700)
    s.rect(112, 344, 240, 34, MINT, r=6, stroke=TEAL, stroke_width=1.5)
    center(s, 232, 366, 'ORF7a/b 上游读段', 13, TEAL, 700)
    s.rect(362, 344, 150, 34, ROSE, r=6, stroke=CORAL, stroke_width=1.5)
    center(s, 437, 366, 'Δ382 物理缺失', 13, CORAL, 700)
    s.rect(522, 344, 180, 34, MINT, r=6, stroke=TEAL, stroke_width=1.5)
    center(s, 612, 366, 'N 基因下游', 13, TEAL, 700)

    s.text(112, 412, '粗心参考映射输出（软裁剪读段截断 → 低深缺口被参考覆盖或误报 N）：', 14, CORAL, weight=700)
    s.rect(112, 432, 590, 34, PALE, r=6, stroke=MUTED, stroke_width=1.5)
    center(s, 407, 454, '旧参考填充掩饰缺失 —— 看起来好像还保留着完整 ORF8！', 13, CORAL, 700)
    s.text(112, 502, '高分歧糖蛋白/RBD（一致性 < 75%–80%）：bwa/bowtie 直接拒比全段丢包！', 13, INK)

    smart_card(s, 78, 572, 678, 224, SKY, '何时走“参考引导共识”？何时必须坚持“de novo 组装”？',
               ('• 已知爆发株同源追查（分歧 < 2%–5%）：参考扩增子流水线最快最省样；',
                '• 野生宿主病毒普查、跨种跳跃新株或怀疑结构重排缺失：必选 de novo；',
                '• 最佳组合：先 de novo 拼出完整 Contig 确认骨架结构，再回贴做抛光校验！'), BLUE)

    smart_table(s, (842, 1000, 1260, 1520), 270, 130,
                ('生信陷阱类型', '参考比对法表现', 'de novo 组装优势'),
                [('大连续缺失\n(如 ORF8 Δ382)', '软裁剪丢读段，缺口易被误填 N 或参考', '横跨断点气泡直接在组装图连续跨越合并'),
                 ('高度分歧新株\n(一致性 <80%)', '比对器不收留高错配 reads 直接全区白板', '完全脱离参考序列约束从零重建真实序列'),
                 ('超长新型插入', '仅留 Soft-clip 残端无法重构插入内部', '直接沿正确 k-mer 路径延展恢复全长插入')],
                color=TEAL, highlights=(0, 2), font_size=14)

    s.foot('Reference-guided mapping bias masks divergent viral strains and large deletions (e.g. ORF8 Δ382).')
    return s.save(dict(
        divergence_identity_cutoff_pct=[75, 80],
        example_large_deletion='ORF8 Δ382',
        deletion_length_nt=382,
    ))


def rnaviralspades_hmm():
    s = ViralSVG('16-01-rnaviralspades-hmm-graph.svg',
                   'rnaviralSPAdes 与 coronaSPAdes：De Bruijn 气泡折叠与蛋白 HMM 缝合',
                   'Meleshko 等开发的 rnaviralSPAdes 与 coronaSPAdes 优化 RNA 准种气泡折叠，并借病毒 RdRp/3CLpro 蛋白 HMM 扫描组装图提取完整新株', 920)
    pair(s, 678,
         ('rnaviralSPAdes：精准适应准种微突变气泡折叠', '压平高覆盖随机错读枝条，保留真亚型分支并延伸 Contig'),
         ('coronaSPAdes（Meleshko）：蛋白 HMM 路径提取绝技', '不看核酸相似度，靠保守蛋白结构域拓扑穿越杂图连成全长'))

    smart_card(s, 78, 266, 678, 252, SKY, 'rnaviralSPAdes 专治宏转录组三大拼接顽疾',
               ('1. 多 k-mer 组装图适应高突变 RNA 准种：区分随机测序噪音气泡 vs 真亚株分支；',
                '2. 动态容忍极度不均匀深度（10×–100,000×），不再误把极高拷贝病毒切片砍碎；',
                '3. 专门清剪逆转录与 polyA 尾巴带来的末端分支假毛刺，显著提高长 Contig 率。'), BLUE)

    smart_card(s, 78, 538, 678, 258, PALE, '传统核酸序列同源拼装为何在野生宿主打断？',
               ('• 蝙蝠或啮齿类泄殖腔宏样本里的新发冠状病毒，与现有库中参考株核苷酸序列',
                '  相似度可能只有 60%–70%，常规基于核酸参考填补断裂孔隙的软件全盘失灵；',
                '• 一旦某个局部折叠发卡区仅剩 3× 低覆盖，组装图就会在中间留下断裂两截',
                '  各自游离的短片段，再也无法拼出 30 kb 完整基因组！'), MUTED)

    smart_card(s, 842, 266, 678, 286, MINT, 'coronaSPAdes 核心原理：在组装图拓扑上直接跑蛋白 HMM 路径串联', (), TEAL)
    s.rect(874, 336, 178, 54, SKY, r=8, stroke=BLUE, stroke_width=2)
    center(s, 963, 368, 'Contig 1 (RdRp N端)', 13, BLUE, 700)
    s.line(1052, 363, 1110, 363, GOLD_INK, 2.5, arrow=True)
    s.rect(1112, 336, 168, 54, SAND, r=8, stroke=GOLD_INK, stroke_width=2)
    center(s, 1196, 368, '低深杂图路径桥梁', 13, GOLD_INK, 700)
    s.line(1280, 363, 1338, 363, GOLD_INK, 2.5, arrow=True)
    s.rect(1340, 336, 152, 54, SKY, r=8, stroke=BLUE, stroke_width=2)
    center(s, 1416, 368, 'Contig 2 (3CLpro)', 13, BLUE, 700)

    s.rect(920, 434, 520, 48, MINT, r=8, stroke=TEAL, stroke_width=2)
    center(s, 1180, 464, 'HMM 路径提取：两截分别命中同套冠状病毒复制酶结构域模型 → 精准缝合！', 13, TEAL, 700)
    s.text(876, 524, '• 依赖氨基酸结构域进化保守性（远比核酸碱基保守！），免疫参考偏差', 13, INK)

    smart_card(s, 842, 572, 678, 224, SAND, '适用域扩展：不仅限于冠状病毒！',
               ('• 借助 biosyntheticSPAdes → coronaSPAdes 框架，传入任意病毒科保守蛋白',
                '  Profile HMM（如布尼亚、副黏或黄病毒 RdRp HMM），均可破译高分歧组装断图！'), GOLD_INK)

    s.foot('Meleshko et al., Bioinformatics 2022 (coronaSPAdes); Antipov / Bushmanova (rnaviralSPAdes).')
    return s.save(dict(
        tools=['rnaviralSPAdes', 'coronaSPAdes'],
        author='Meleshko et al.',
        hmm_targets=['RdRp', '3CLpro'],
        hmm_guided_path_extraction=True,
    ))


def artic_dropout():
    s = ViralSVG('16-02-artic-tiled-amplicon-dropout.svg',
                   'ARTIC 平铺多重 PCR 扩增方案：两管奇偶交错覆盖与扩增子脱落（Dropout）',
                   'ARTIC 将 ~30 kb 病毒切分约 98–100 个交错重叠扩增子分入 Pool 1 与 Pool 2；新变种引物结合区突变会诱发局部覆盖骤降至 0×–5× 脱落', 920)
    pair(s, 678,
         ('ARTIC 两管奇偶交错平铺（Tiled Amplicon）机理', '分 Pool 1 (奇) 与 Pool 2 (偶) 避开相邻重合引物抢占短连接'),
         ('变异逃逸导致整段 ~400 bp 扩增子脱落（Dropout）', '仅凭 3′ 端最后 1–5 nt 错配就足以令特定扩增区坍塌成 0×'))

    smart_card(s, 78, 266, 678, 286, SKY, '两管交错布局示意图：为何必须分成奇数池与偶数池？', (), BLUE)
    s.rect(112, 336, 172, 34, SKY, r=6, stroke=BLUE, stroke_width=2)
    center(s, 198, 358, 'Amp 1 (Pool 1)', 13, BLUE, 700)
    s.rect(318, 336, 172, 34, SKY, r=6, stroke=BLUE, stroke_width=2)
    center(s, 404, 358, 'Amp 3 (Pool 1)', 13, BLUE, 700)
    s.rect(524, 336, 172, 34, SKY, r=6, stroke=BLUE, stroke_width=2)
    center(s, 610, 358, 'Amp 5 (Pool 1)', 13, BLUE, 700)

    s.rect(215, 400, 172, 34, MINT, r=6, stroke=TEAL, stroke_width=2)
    center(s, 301, 422, 'Amp 2 (Pool 2)', 13, TEAL, 700)
    s.rect(421, 400, 172, 34, ROSE, r=6, stroke=CORAL, stroke_width=2.5)
    center(s, 507, 422, 'Amp 4 脱落 (0×!)', 13, CORAL, 700)

    s.text(112, 474, '• 若把 Amp 1 和 Amp 2 混同一管反应，重叠小片段引物对会优先疯扩成无用短产物！', 13, INK)
    s.text(112, 510, '• 红色 Amp 4 因引物区突变脱落：两侧 Amp 3/5 无法填满其中心 ~250–350 nt 深沟。', 13, CORAL)

    smart_card(s, 78, 572, 678, 224, SAND, '为什么低载量临床拭子（Ct 25–32）非用 ARTIC 不可？',
               ('• 直接宏转录组对 Ct 30 样常常只有几十条碎片根本拼不起完整病毒；',
                '• ARTIC 用 ~98–100 对 300–400 bp 特异引物靶向定向富集，把微量 RNA 放大百万倍，',
                '  令单管几毛钱成本就能跑出高完整度追踪基因组（常规要求 Ct ≤ 30–32）。'), GOLD_INK)

    smart_card(s, 842, 266, 678, 286, ROSE, '覆盖深度滑坡实景：引物退火端突变造就单扩增子深井（Dropout）', (), CORAL)
    xp, yp = axes(s, 952, 350, 440, 116, [74, 75, 76, 77, 78], [0, 600, 1200], 79, 1380, 'ARTIC 扩增子编号 (示例刺突区)', '测序深度 (×)', xmin=73)
    for aid, depth, fill, lbl in [(74, 920, BLUE, '920×'), (75, 860, BLUE, '860×'), (76, 3, CORAL, 'Dropout 3×'), (77, 890, BLUE, '890×'), (78, 940, BLUE, '940×')]:
        bx = xp(aid) - 22
        by = yp(depth)
        s.rect(bx, by, 44, max(yp(0) - by, 4), fill, r=3, opacity=0.88)
        center(s, xp(aid), by - 8, lbl, 11, fill, 700)

    smart_card(s, 842, 572, 678, 224, MINT, '应对准则：湿实验换方案 + 生信端严格标注 N',
               ('• 持续跟踪官方引物版本迭代（如 ARTIC V3 → V4.1 → V5.3.2 增补简并引物）；',
                '• 生信侧对任何跌破最小深度门槛（-m 10 或 -m 20）的脱落位置零妥协打入 N！'), TEAL)

    s.foot('Quick et al. (ARTIC Network / PrimalSeq); ~400 bp tiled amplicons split across odd Pool 1 & even Pool 2.')
    return s.save(dict(
        amplicon_length_bp=[300, 400],
        primer_pools=2,
        amplicon_count_approx=98,
        dropout_depth_example=3,
    ))


def ivar_trim_consensus():
    s = ViralSVG('16-02-ivar-trim-and-consensus-masking.svg',
                   '扩增子共识铁律：ivar trim 软裁防“洗白”与 ivar consensus -m 10 -n N 掩蔽',
                   '未软裁除人工合成旧引物会把真实逃逸突变洗白回旧参考；低于深度 -m 10（或 20）且主频率不足 75% 须严格以 -n N 掩蔽并配水对照 NTC 防污染', 920)
    pair(s, 678,
         ('为何不切引物（ivar trim）会把新突变直接“洗白”？', '邻段扩增子带着工厂合成旧碱基端盖住突变点，生生压低变异频！'),
         ('共识输出标准线：-m 10 -q 20 -t 0.75 -n N', '深度不足强制填 N；低于 75% 主频写兼并碱基；必查水对照 NTC'))

    smart_card(s, 78, 266, 678, 252, ROSE, '恐怖伪影机制：“引物洗白突变（Reversion to Reference）”',
               ('• 假设新株在位置 X 突变成 T（真频率 100%），恰落入 Amp 75 正引物区内；',
                '• 当 Amp 75 带着工厂合成、写死为旧参考 C 的 25 nt 引物端铺天盖地覆盖位置 X，',
                '• 若不去引物就 Call SNP，旧 C 与 Amp 74 扩出来的真 T 五五混杂，不仅丢失纯合',
                '  定义突变，严重时如果 Amp 75 更占优，直接报回假阴性参考 C！'), CORAL)

    smart_card(s, 78, 538, 678, 258, SKY, 'Grubaugh et al. (2019) ivar trim 标准动作',
               ('• 读取官方引物 .bed 坐标文件，对贴合到引物区间的读段端仅做软裁剪（Soft-clip）；',
                '• 接续滑窗质量过滤（默认 window = 4, Phred q ≥ 20, min_len = 30 bp）；',
                '• 配合 ivar getmasked 扫描 VCF 中是否又有新突变恰好撞在引物区引发偏倚，',
                '  防止人工化学合成序列掺入任何真实生物变异定量！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '共识 fasta 绝不作弊指令流（nf-core/viralrecon 同款规范）',
               ('samtools mpileup -aa -A -d 0 -Q 0 sorted.trimmed.bam | \\',
                '  ivar consensus -p sample -m 10 -q 20 -t 0.75 -n N',
                '• -m 10 (严格可设 20)：深度 < 10× 脱落洞直接填 N，绝不可偷偷填参考序列！',
                '• -t 0.75：优势碱基 ≥ 75% 方写确定碱基，否则按 IUPAC 输出兼并碱基。'), TEAL)

    smart_card(s, 842, 538, 678, 258, SAND, '入库质量门禁与阴性水对照（NTC）污染拦截红线',
               ('• GISAID/GenBank 标准：整条共识基因组有效非 N 覆盖全长占比宜 ≥ 90%–95%；',
                '• 阴性水对照（NTC）：一旦水对照在多个扩增子覆率 > 5%–10% 且共享邻管样本',
                '  稀缺突变，须警惕 PCR 气溶胶交叉污染——对当批次低载量（Ct > 30）样本降级拒信！'), GOLD_INK)

    s.foot('Grubaugh et al., Genome Biol 2019 (iVar); -m 10 -q 20 -t 0.75 -n N consensus & NTC check.')
    return s.save(dict(
        min_depth_m=10,
        consensus_freq_t=0.75,
        mask_char='N',
        min_genome_completeness_pct=[90, 95],
        trim_min_phred=20,
    ))


def primer_mismatch_balance():
    s = ViralSVG('16-02-primer-mismatch-and-amplicon-balance.svg',
                   '引物 3′ 端错配动力学、混池浓度配平与覆盖度均衡调控',
                   '引物 3′ 端最后 1–5 nt 出现突变会使扩增斜率断崖下跌；结合 ivar getmasked 警示与按扩增效率实测回调池内各引物浓度比率恢复均一深度', 920)
    pair(s, 678,
         ('为何 3′ 端 1–5 nt 错配足以拖垮整段 PCR 产物？', 'DNA 聚合酶起始延伸紧贴引物 3′-OH 末端配对稳定性'),
         ('生信反哺湿实验：用均一化覆盖度指导引物再平衡', '调高弱扩增对浓度并增补简并退火版本消灭深沟'))

    smart_card(s, 78, 266, 678, 168, ROSE, '1. 单段陡降深沟（0×–5×）：3′ 端退火突变成 Dropout',
               ('• 深度图指征：前后相邻扩增段高达 ~1,000×，唯独某段刚好整条跌入个位数；',
                '• 排查指令：对照 ivar getmasked 核查 VCF 中新发突变是否命中该段引物区。'), CORAL)

    smart_card(s, 78, 452, 678, 168, SAND, '2. 奇偶整池周期偏斜（1,000× vs 50× 交错锯齿）',
               ('• 深度图指征：奇数扩增子 Pool 1 全高、偶数 Pool 2 统一低矮形成周期深谷；',
                '• 修复方案：重新校正两管湿实验加样稀释比并单独核实 Pool 2 引物效价。'), GOLD_INK)

    smart_card(s, 78, 638, 678, 158, SKY, '3. 短片段引物二聚体暴富（大量 < 60 bp 废读段）',
               ('• 处理策略：收紧磁珠片段分选比例（SPRI）、优化退火温度与重配强引物。',), BLUE)

    smart_card(s, 842, 266, 678, 286, SKY, '高变期引物区错配距离对扩增产量的非线性杀伤', (), BLUE)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 5, 10, 15], [0, 50, 100], 18, 118, '突变距引物 3′ 末梢距离 (nt)', '相对产率 %', xmin=0)
    curve = [(1, 3), (3, 10), (5, 28), (8, 62), (12, 88), (16, 96)]
    s.poly([(xp(x), yp(y)) for x, y in curve], CORAL, 3)
    center(s, xp(4.5), yp(82), '1–5 nt 临界灾难区', 12, CORAL, 700)
    center(s, xp(12.5), yp(32), '5′ 远端相对耐受', 12, TEAL, 700)

    smart_card(s, 842, 572, 678, 224, MINT, '混池平衡（Amplicon Balancing）降本增效原理',
               ('• 如果某个强势扩增子偷吃掉 20% 总测序通量，为保证最弱几段过 10× 线，整例样本',
                '  不得不花 5 倍高深度硬砸钱测序；按实测中位深度反算倍比调增弱引物浓度',
                '  与削减过强引物，能把同样有效覆全率所需测序数据量立省 2–3 倍！'), TEAL)

    s.foot('Primer 3′-end 1–5 nt mismatches drive severe amplicon dropout; monitor via ivar getmasked & depth balance.')
    return s.save(dict(
        critical_3prime_nt=[1, 5],
        pool_imbalance_detected=True,
        balancing_reduces_cost_fold=[2, 3],
    ))


FIGURES = [
    host_depletion,
    reference_bias,
    rnaviralspades_hmm,
    artic_dropout,
    ivar_trim_consensus,
    primer_mismatch_balance,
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
