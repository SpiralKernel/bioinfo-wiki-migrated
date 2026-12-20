#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 16 Chapters 03–04."""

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


def quasispecies_3pct():
    s = ViralSVG('16-03-quasispecies-isnv-threshold-3pct.svg',
                 '病毒准种连续频率谱与 iVar（Grubaugh 2019）3% iSNV 检验安全防线',
                 'RNA 病毒因 RdRp 缺校对在单宿主体内以 0.5%–99% 连续亚群体共舞；Grubaugh 等通过控制实验定标 iVar 最小频率 3% (0.03) 隔绝 <1–2% 测序假象', 920)
    pair(s, 678,
         ('为何二倍体人类软件（0/50/100%）看准种彻底失灵？', '单病人咽拭子内包含高频、亚频乃至 1% 以下微突变云团'),
         ('iVar（Grubaugh 2019）iSNV 3% (0.03) 分水岭', '配合高深度与 Phred ≥ 20，斩断 RT-PCR 与测序系统错读底噪'))

    smart_card(s, 78, 266, 678, 286, SKY, '宿主体内等位频率分布（AF）：背景噪底 vs 真准种与共感染', (), BLUE)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 25, 50, 75, 100], [0, 60, 120], 105, 138, '宿主体内突变等位频率 (%)', '相对位点数', xmin=0)
    for x0, val, fill, lbl in [
        (10, 92, CORAL, 'RT/测序错(<1–2%)'),
        (33, 36, TEAL, '真 iSNV (3%+)'),
        (60, 28, GOLD_INK, '共感染/亚频'),
        (92, 82, BLUE, '共识主型 (>90%)'),
    ]:
        bx = xp(x0) - 15
        by = yp(val)
        s.rect(bx, by, 30, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0) + (14 if x0 == 10 else 0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 78, 572, 678, 224, ROSE, '为什么 < 1%–2% 极其危险？三层实验化学噪音叠加',
               ('• 逆转录酶（RT）把 RNA 变成 cDNA 时天然引入约 10⁻⁴–10⁻⁵ 碱基错配；',
                '• 随后经历 35–40 轮多重 PCR 扩增进一步产生酶错位滑脱；',
                '• 再叠加二代测序约 0.1%–0.5% 碱基错读率，使 <2% 频段充斥海量伪突变！'), CORAL)

    smart_card(s, 842, 266, 678, 252, MINT, 'Grubaugh 等（Genome Biology 2019）iVar 定标基准',
               ('• 利用人工已知比例病毒 RNA 混合对照测试表明：在保证充分模板输入量与',
                '  高测序深度（常见要求 ≥ 100×–400×）及碱基 Phred Q ≥ 20 时；',
                '• 将 iVar variants 默认 min-frequency 设为 0.03（3%）可实现极低',
                '  假阳性率同时稳健捕获早期宿主体内自适应微变异！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '小心低拷贝数样本的“分母陷阱”',
               ('• 若入库拭子本身 Ct > 30（实际上管子里面总共只有 20 根真实病毒 RNA 分子！），',
                '  哪怕只错 1 根在测序仪面前也会变成看似“高达 5%–10%”的荒诞伪频率；',
                '• 严守原则：报告定量 iSNV 频率建议限入 Ct ≤ 25（或 ≥ 1,000 copies/μL）高载样！'), MUTED)

    s.foot('Grubaugh et al., Genome Biol 2019 (iVar min-frequency 0.03 threshold vs <1-2% RT-PCR noise floor).')
    return s.save(dict(
        ivar_ref='Grubaugh et al., Genome Biol 2019',
        ivar_min_frequency=0.03,
        noise_floor_pct=[1, 2],
        recommended_min_depth_x=[100, 400],
    ))


def lofreq_model():
    s = ViralSVG('16-03-lofreq-poisson-binomial-strand-bias.svg',
                 'LoFreq（Wilm 等, NAR 2012）：逐碱基质量泊松–二项分布与链偏倚过滤',
                 'LoFreq 融合每条支持读段各自不同的 Phred 与 MAPQ 错率计算泊松–二项精确 P 值（超越固定频率死卡线），并用 DP4 精确过滤极端正反链偏倚', 920)
    pair(s, 678,
         ('LoFreq（Wilm 2012）：质量感知泊松–二项检验', '摒弃恒定 p 简化假定，允许超深高质量点位探测 <1–3% 真亚株'),
         ('铁面链偏倚门禁（Strand Bias, SB / DP4）', '氧化损伤/文库偏好常独聚于正链或负链，单边支持突变直接封杀'))

    smart_card(s, 78, 266, 678, 168, PALE, '常规固定频率/均等二项模型为何失准？',
               ('• 普通软件假设所有覆盖读段出错率完全相等或直接一刀死卡 3% 频线；',
                '• 结果在 5,000× 超深中心漏掉 1% 真耐药株，反放过末端烂质量 4% 噪声。'), MUTED)

    smart_card(s, 78, 452, 678, 168, SKY, 'LoFreq 泊松–二项分布模型（Wilm et al., NAR 2012）',
               ('• 提取该坐标全部 N 条读段各自真实的 Phred Q 与 MAPQ 精确错误率 pᵢ；',
                '• 构建联合泊松–二项概率分布严格计算偶然错读凑出突变数的准确 P 值。'), BLUE)

    smart_card(s, 78, 638, 678, 158, MINT, '链偏倚精准过滤门禁（DP4 双向计数 & Strand Bias, SB）',
               ('• 对比正负链参考 vs 突变支持数，单侧极端聚堆假伪影经 Fisher 检验封杀！',), TEAL)

    smart_card(s, 842, 266, 678, 286, ROSE, '真实 iSNV vs 链偏倚伪影（DP4 双向分布实例对照）', (), CORAL)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 35, 70], 2.6, 78, '突变读段链方向分布对比', '支持读段数', xmin=0)
    for x0, val, fill, lbl in [
        (0.45, 20, TEAL, '真正链:20'),
        (1.00, 19, BLUE, '真负链:19'),
        (1.70, 44, CORAL, '假正链:44'),
        (2.25, 0, MUTED, '负链:0 截杀'),
    ]:
        bx = xp(x0) - 20
        by = yp(val)
        s.rect(bx, by, 40, max(yp(0) - by, 4), fill, r=3, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 842, 572, 678, 224, MINT, '实操流水线标准：lofreq call → lofreq filter',
               ('1. 如样本采用 ARTIC 扩增子，必须先过 ivar trim 再用 lofreq indelqual 赋 indel 质；',
                '2. 运行 lofreq filter 自动执行多重校正与极端链偏倚过滤；',
                '3. 若存在超低频要求（< 3%），务必叠加无扩增偏倚深度 + 技术双重复核验！'), TEAL)

    s.foot('Wilm et al., Nucleic Acids Res 2012 (LoFreq Poisson-binomial caller & strand bias filtering).')
    return s.save(dict(
        lofreq_ref='Wilm et al., Nucleic Acids Res 2012',
        distribution='Poisson-binomial',
        strand_bias_metrics=['SB', 'DP4'],
    ))


def replicates_coinfection():
    s = ViralSVG('16-03-technical-replicates-vs-coinfection.svg',
                 'iSNV 黄金验证防线：双独立技术重复交叉检验与共感染（Co-infection）辨别',
                 '单次建库易被早期 PCR 错配放大假爆发误导，PrimalSeq 要求双独立技术重复取交集；同读段连锁共现定标突变揭示两株混感而非单株超速演化', 920)
    pair(s, 678,
         ('反制“PCR 早期突发错配（Jackpot）”唯一金律', '同 RNA 拆两管独立逆转录+PCR 建库取交集，淘汰不可复现伪峰'),
         ('单株微演化真 iSNV vs 两株迥异毒株共感染', '全长出现多达数十个同步 35%/65% 连锁定标突变必为混样混感'))

    smart_card(s, 78, 266, 678, 286, MINT, '双技术重复交集过滤：如何当场处决“5%–15% 假爆发变异”？', (), TEAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 20, 40], [0, 20, 40], 45, 45, '技术重复 1 等位频率 Rep 1 (%)', 'Rep 2 (%)', xmin=0)
    s.line(xp(3), yp(0), xp(3), yp(45), MUTED, 1.2, dash='5 4')
    s.line(xp(0), yp(3), xp(45), yp(3), MUTED, 1.2, dash='5 4')
    for r1, r2, col, lbl, dx, dy in [
        (18, 1.2, CORAL, '假爆发(只中Rep1)', 12, -14),
        (1.2, 15, CORAL, '只中Rep2', 24, 4),
        (20, 27, BLUE, '真 iSNV', 12, 4),
        (32, 31, BLUE, '真 iSNV', 12, 4),
    ]:
        s.circle(xp(r1), yp(r2), 6, col, stroke=INK, sw=1.5)
        s.text(xp(r1) + dx, yp(r2) + dy, lbl, 11, col, anchor='start', weight=700)

    smart_card(s, 78, 572, 678, 224, SAND, 'PrimalSeq / iVar 双重复与载量（Ct ≤ 25）硬规矩',
               ('• 将抽提好的同一份病毒 RNA 原液一分为二：Rep 1 与 Rep 2 分别独立执行',
                '  逆转录合成 cDNA + PCR 扩增 + 上机测序；仅取两者均 ≥ 3% 之交集！',
                '• 必须严限 Ct ≤ 25 高病毒载量入组报告 iSNV 定量，防低模板分母虚高！'), GOLD_INK)

    smart_card(s, 842, 266, 678, 252, ROSE, '一眼辨识“共感染（Co-infection）”而非单株超速突变',
               ('• 症状：基因组忽然一口气出现 15–30 个突变，不仅全部刚好精准落进另两个',
                '  已知流行株（如 Delta + Omicron）的特征定标定义点，而且它们的频率',
                '  全都在 30%–40% 与 60%–70% 之间高度协同保持同步比例！',
                '• 决定性铁证：查看原始短/长读段 BAM，可见邻近多个分支特异 SNP 物理锁定连在同一读段上！'), CORAL)

    smart_card(s, 842, 538, 678, 258, SKY, '为什么科研必须严防把共感染误报道成“单日突生新毒王”？',
               ('• 如果直接生成普通一致性序列，共识软件将沿每个扩增区微弱优势随机左右摇摆，',
                '  拼出一条带十几个“从未见过跨枝嵌合组合”的虚假新重组/高突怪胎；',
                '• 这也是 Nextclade 在质控阶段高报私有突变或建议直接踢除混管样本的核心原因！'), BLUE)

    s.foot('Grubaugh et al., Genome Biol 2019 (Duplicate technical replicates intersection eliminates PCR jackpot false positives).')
    return s.save(dict(
        replicates_required=2,
        coinfection_linked_mutations=[15, 30],
        cutoff_ct=25,
    ))


def pangolin_usher():
    s = ViralSVG('16-04-pangolin-usher-lineage-placement.svg',
                 '病毒动态分型：Pangolin（O′Toole 等 2021）从 pangoLEARN 演进至 UShER 置树',
                 'pangolin 实现新发流行株动态亚系命名；现代核心置树引擎 UShER 将新序列借最大简约置入千万级全球突变注释树 MAT 中毫秒级精确定位', 920)
    pair(s, 678,
         ('早年决策树 pangoLEARN 为何会在缺洞样本翻车？', '单靠局部特征 SNP 机器学习打表一旦扩增子脱落丢核心点就瞎猜'),
         ('UShER（MAT 突变注释树）：最大简约全树置位', '算最小总额外突变路径代价精准锚入全球千万株系统发育真实位置'))

    smart_card(s, 78, 266, 678, 248, ROSE, '早年 pangoLEARN（决策树机器学习）为何在缺洞样易翻车？',
               ('• 早年默认引擎根据已标注老树训练随机森林决策树规律匹配；',
                '• 当标本遭遇 ARTIC 扩增脱落填满大量 N 丢失诊断关键位点，或者遇到刚萌芽',
                '  尚未来得及被重训写入树表的新生亚支时，决策树极易生硬错归至不相干远房！'), CORAL)

    smart_card(s, 78, 534, 678, 262, SKY, '现代金标准 UShER：在千万级全局突变树 MAT 毫秒级最大简约落位',
               ('• 直接加载极度压缩的全球上千万株系统发育突变注释树（MAT）；',
                '• 按最大简约（Maximum Parsimony）原则寻找仅需最小额外突变的落枝节点，',
                '• 即使丢掉少数扩增片段仍能靠骨架共享分支稳健继承谱系并敏锐报告冲突警示！'), BLUE)

    smart_card(s, 842, 266, 678, 286, MINT, 'UShER 最大简约置树直觉：耗费最少演化步数落位全局树', (), TEAL)
    s.line(910, 390, 1040, 390, MUTED, 2.5)
    s.line(1040, 390, 1170, 336, BLUE, 2.5)
    s.line(1040, 390, 1170, 444, TEAL, 2.5)
    s.line(1170, 336, 1295, 314, BLUE, 2.5)
    s.line(1170, 336, 1295, 358, CORAL, 2.5, dash='6 4')
    s.text(1308, 318, '已知 BA.5 参考群', 12, BLUE, weight=700)
    s.text(1308, 362, '新样本 (仅+1步简约最优)', 12, CORAL, weight=700)
    s.text(1182, 448, '已知 XBB 远枝 (若强塞耗+18步淘汰)', 12, TEAL, weight=700)

    smart_card(s, 842, 572, 678, 224, SAND, '实时分型必备操作习惯：必须定期更新数据权重包！',
               ('• 新命名如 JN.1 / KP.2 几乎每周获批更新；老旧不更新的 pangolin 会把所有最新株',
                '  全按上代父标签错冠旧名！每次跑分型前执行 pangolin --update / nextclade update！'), GOLD_INK)

    s.foot("O'Toole et al., Virus Evolution 2021 (pangolin); Turakhia et al., Nat Genet 2021 (UShER MAT).")
    return s.save(dict(
        pangolin_ref="O'Toole et al., Virus Evol 2021",
        default_engine='UShER',
        placement_criterion='Maximum Parsimony',
    ))


def nextclade_qc():
    s = ViralSVG('16-04-nextclade-qc-private-frameshift.svg',
                 'Nextclade（Aksamentov 等 2021）入库质控四维门禁与造假/错拼安检',
                 'Nextclade 通过 Nextalign 对齐密码子并对缺失 N（SARS-CoV-2 基准 300）、私有突变、非三倍移码与提前止码四维记罚分判定 good/mediocre/bad', 920)
    pair(s, 678,
         ('入库前必须过 Nextclade 四大安检红线罚分', '精准拦下扩增漏洞、同聚物移码与实验室拼出嵌合怪胎'),
         ('综合评估等级：good / mediocre / bad 行动指南', 'bad 级样本绝不可擅自混入分子钟建树与发表级多样性统计！'))

    smart_card(s, 78, 266, 678, 124, SKY, '1. Missing Data (N)：缺失越界线性记罚（SARS-CoV-2 容忍 300 N）',
               ('超出安全容忍基线即累加惩罚——提示高 Ct 脱落大片缺失，丢掉刺突功能区会直接错判分型。',), BLUE)
    smart_card(s, 78, 404, 678, 124, ROSE, '2. Private Mutations：偏离最近发育节点的孤立私有突变异常',
               ('暴增新发孤立突变或大量返祖回复突变（Reversions）往往提示引物漏剪或交叉混管造怪株！',), CORAL)
    smart_card(s, 78, 542, 678, 124, SAND, '3. Frame Shifts：编码区非 3 整数倍移码插入缺失（重权重警告）',
               ('极少真实传播株能容忍关键基因乱码移码；十有八九源自 ONT 长读长同聚物 A/T 算多算少！',), GOLD_INK)
    smart_card(s, 78, 680, 678, 116, PALE, '4. Stop Codons：关键结构或复制蛋白内突现异常提前终止密码子',
               ('多属低质碱基错误硬取代（除极少数如允许无害功能丧失型截短的 ORF8 外）。',), MUTED)

    smart_card(s, 842, 266, 678, 286, SKY, 'QC 罚分裁定门槛与处理流决策树（Aksamentov 2021）', (), BLUE)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 50, 100, 120], 2.5, 130, 'Nextclade 综合总罚分 (QC Score)', '代表样本评分', xmin=0)
    for x0, val, fill, lbl in [(0.55, 12, TEAL, 'good (0–29)'), (1.30, 62, GOLD_INK, 'mediocre (30–99)'), (2.05, 115, CORAL, 'bad (≥100 淘汰)')]:
        bx = xp(x0) - 30
        by = yp(val)
        s.rect(bx, by, 60, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 842, 572, 678, 224, MINT, '私有突变分型（Reversion vs Labeled vs Unlabeled）深度利用',
               ('• 如果一个样本私有突变里同时大量呈现“突然反祖变回最初武汉参考碱基',
                '  （Reversions）”，极强信号提示要么部分引物漏剪把旧参考碱基盖上去，',
                '  要么临床实验室里不小心混进了早年参考对照阳性管造成交叉污染！'), TEAL)

    s.foot('Aksamentov et al., J Open Source Softw 2021 (Nextclade); overallScore <30 good, 30-99 mediocre, >=100 bad.')
    return s.save(dict(
        nextclade_ref='Aksamentov et al., JOSS 2021',
        missing_n_grace=300,
        qc_tiers={'good': [0, 29], 'mediocre': [30, 99], 'bad': 100},
        qc_metrics=['Missing Data', 'Private Mutations', 'Frame Shifts', 'Stop Codons'],
    ))


def recombination_breakpoints():
    s = ViralSVG('16-04-viral-recombination-breakpoints.svg',
                 '病毒基因组重组嵌合体断点检测（X* 如 XBB）vs 混管污染假马赛克',
                 '复制酶模板切换生出前段归亲本 1、后段归亲本 2 且前后均呈高纯合 ~95%–100% 突变的真重组株；沿 400 bp 扩增子来回锯齿跳跃伴 50% 杂合者系污染伪影', 920)
    pair(s, 678,
         ('真病毒重组（XBB 等 X* 系）：清晰物理断点 + 双端纯合', '多病例链持续独立传代复现，断点内部找不到 50/50 杂峰'),
         ('实验室交叉混样假“超级嵌合体”：按扩增子锯齿横跳', '沿着约 400 bp 扩增区效率差异来回抢碱基，BAM 满屏双峰杂合'))

    smart_card(s, 78, 266, 678, 286, MINT, '基因组坐标对比图：真重组体（单断点）vs 混管污染假马赛克', (), TEAL)
    s.text(112, 326, '真重组体（例 XBB：单一清晰物理断点，两端纯合 AF ~95%–100%）：', 13, BLUE, weight=700)
    s.rect(112, 344, 295, 34, SKY, r=5, stroke=BLUE, stroke_width=2)
    center(s, 259, 366, '亲本株 A 全部纯合特征突变', 12, BLUE, 700)
    s.rect(409, 344, 295, 34, SAND, r=5, stroke=GOLD_INK, stroke_width=2)
    center(s, 556, 366, '亲本株 B 全部纯合特征突变', 12, GOLD_INK, 700)
    s.line(408, 336, 408, 386, INK, 2.5, dash='4 3')

    s.text(112, 418, '混样污染假共识（沿 ~400 bp ARTIC 扩增段交替抢优，伴大量 30/70 杂合）：', 13, CORAL, weight=700)
    for k in range(6):
        is_a = (k % 2 == 0)
        s.rect(112 + k * 98, 438, 94, 34, SKY if is_a else ROSE, r=4, stroke=BLUE if is_a else CORAL, stroke_width=1.5)
        center(s, 159 + k * 98, 460, 'A优势' if is_a else 'B优势', 12, BLUE if is_a else CORAL, 700)
    s.text(112, 508, '• 用 sc2rf / RIPPLES 扫描断点并回查 BAM：真重组体整段纯合干净！', 13, INK)

    smart_card(s, 78, 572, 678, 224, SKY, 'Pango X* 系列重组命名法则（O′Toole / Rambaut）',
               ('• 只有经过多位点纯粹嵌合验证并发现下游连续社区传播链证据，方授予 X* 称号；',
                '• 最著名实例：XBB 系两条不同 BA.2.10.1 与 BA.2.75 亚株在刺突区重组而生，',
                '  随后接管全球大流行成为后续主导祖先骨干。'), BLUE)

    smart_table(s, (842, 1005, 1265, 1520), 270, 130,
                ('鉴别特征', '真实生物学重组株 (X*)', '实验室混管污染假嵌合'),
                [('切换位置特征', '罕见单个或 1–2 个物理自然跳跃断点', '紧贴每 ~400 bp 扩增子边界锯齿乱跳'),
                 ('原始 BAM 杂合率', '断点两侧均呈纯净 95%–100% 单一纯合频', '大量定义点呈现 30%/70% 或 50% 双峰混杂'),
                 ('流行病学复现度', '可在不同时间地点的多位病人中稳定重复检出', '仅偶发于某一批高污染实验盘的孤立单管')],
                color=TEAL, highlights=(0, 1), font_size=14)

    s.foot('Turakhia et al. (RIPPLES); Rambaut et al. (X-lineage recombinant nomenclature vs amplicon-boundary cross-contamination).')
    return s.save(dict(
        example_recombinant='XBB',
        true_recomb_af_pct=[95, 100],
        artifact_boundary_bp=400,
    ))


FIGURES = [
    quasispecies_3pct,
    lofreq_model,
    replicates_coinfection,
    pangolin_usher,
    nextclade_qc,
    recombination_breakpoints,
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
