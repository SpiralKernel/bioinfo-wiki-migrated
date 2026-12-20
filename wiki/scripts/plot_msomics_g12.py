#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 15 Chapters 01–02."""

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

OUT = ROOT / '15-质谱蛋白组与非靶向代谢组全流程/assets'


class MSOmicsSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def dda_vs_dia():
    s = MSOmicsSVG('15-01-dda-topn-vs-dia-windows.svg',
                   '高分辨质谱采集模式：DDA Top-N 随机缺失 vs DIA 循环宽窗全覆盖解卷积',
                   'DDA 每个循环仅选强度 Top-10~20 窄窗碎裂产生大量随机缺失；DIA 划分连续宽循环窗口全碎裂并靠共洗脱 XIC 曲线精确解卷积', 920)
    pair(s, 678,
         ('DDA 数据依赖采集：强度抽签与随机缺失', '只打 MS1 Top-10~20 母离子，中低丰度随机丢 NA'),
         ('DIA 数据非依赖采集：全质荷比宽窗覆盖', '连续循环隔离窗全面打碎，靠共洗脱轮廓拆解嵌合谱'))

    smart_card(s, 78, 266, 678, 286, ROSE, 'DDA Top-10/20：窄隔离窗选峰与严重跨样本缺失', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 30, 60, 90], [0, 60, 120], 95, 130, '色谱保留时间 RT (min)', '相对峰度', xmin=0)
    for rt, h, hit, lbl in [
        (16, 86, True, 'Top1'),
        (34, 82, True, 'Top8'),
        (52, 28, False, 'R23漏'),
        (70, 74, True, 'Top12'),
        (85, 22, False, 'R28漏'),
    ]:
        fill = BLUE if hit else CORAL
        x0 = xp(rt) - 12
        y0 = yp(h)
        s.rect(x0, y0, 24, yp(0) - y0, fill, r=3, opacity=0.88)
        center(s, xp(rt), y0 - 8, lbl, 12, fill, 700)

    smart_card(s, 78, 572, 678, 224, PALE, 'DDA 宿命：跨队列半数蛋白“明明在却没抽中”',
               ('• 每循环先跑 1 次 MS1，再挨个挑 Top-10~20（1.2–2.0 m/z 窄窗）打 MS2；',
                '• 拥挤共洗脱峰群里排第 21 名的肽段在样本 A 抽中、样本 B 排 23 被跳过；',
                '• 下游矩阵产生巨量随机性 NA，迫使依赖高风险的 MBR 或缺失值填补。'), MUTED)

    smart_card(s, 842, 266, 678, 286, SKY, 'DIA (SWATH) 连续窗口碎裂与共洗脱 XIC 轮廓解卷积', (), BLUE)
    xp2, yp2 = axes(s, 942, 350, 300, 116, [0, 30, 60], [0, 50, 100], 65, 105, '共洗脱保留时间 RT (min)', '碎片强度', xmin=0)
    b1 = [(14, 4), (24, 28), (32, 86), (40, 26), (50, 4)]
    y1 = [(14, 3), (24, 21), (32, 68), (40, 20), (50, 3)]
    other = [(22, 6), (35, 18), (46, 78), (54, 15), (60, 4)]
    s.poly([(xp2(x), yp2(y)) for x, y in b1], BLUE, 3)
    s.poly([(xp2(x), yp2(y)) for x, y in y1], TEAL, 2.5, stroke_dasharray='6 4')
    s.poly([(xp2(x), yp2(y)) for x, y in other], CORAL, 2.5)
    key(s, 1272, 378, 'b 碎片（母肽 A）', BLUE)
    key(s, 1272, 410, 'y 碎片（母肽 A）', TEAL)
    key(s, 1272, 442, '共洗脱杂肽 B', CORAL)

    smart_card(s, 842, 572, 678, 224, MINT, 'DIA 解卷积关键：时间维共洗脱相关性胜过单谱混杂',
               ('• 预先切分 400–1200 m/z 为 10–25 m/z 连续宽窗，不看丰度全周期统统打碎；',
                '• 虽生成含 5–20 条肽碎片的“嵌合谱（Chimeric）”，但同一母肽所有 b/y',
                '  子离子在 RT 时间轴必然严丝合缝同步起落，可干净解卷积至超高定量完整度。'), TEAL)

    s.foot('DDA Top-N vs DIA 宽循环隔离窗与共洗脱 XIC 轮廓解卷积示意图。')
    return s.save(dict(
        dda_top_n=[10, 20],
        dda_window_mz=[1.2, 2.0],
        dia_scan_range_mz=[400, 1200],
        dia_window_mz=[10, 25],
    ))


def msfragger_and_diann():
    s = MSOmicsSVG('15-01-msfragger-and-diann-pipeline.svg',
                   '现代蛋白组引擎双璧：MSFragger/FragPipe 开放检索与 DIA-NN 深度学习',
                   'MSFragger 基于倒排碎片索引支持 ±500 Da 极速开放检索；DIA-NN（Demichev 等, Nat Methods 2020）利用神经网络评分与碎片去干扰精准定量', 920)
    pair(s, 678,
         ('FragPipe：MSFragger + Percolator + Philosopher', '碎片倒排索引加速与宽容差发现未知修饰'),
         ('DIA-NN (Demichev 2020)：深度学习嵌合定标', '动态多特征神经网络重打分与碎片干扰自动剥离'))

    smart_card(s, 78, 266, 678, 168, SKY, 'FragPipe 基石：MSFragger（Kong 等 2017）倒排碎片索引',
               ('• 彻底颠覆逐肽遍历库：预建全蛋白组理论二级碎片 m/z 全局稀疏哈希索引；',
                '• 单谱实现 O(1) 常数查表累加，支持 ±10 ppm 常规搜索与 [-150, +500] Da 开放检索',
                '  一次性无偏发现未预设翻译后修饰、氨基酸替换与未知交联质量偏移。'), BLUE)

    smart_card(s, 78, 452, 678, 168, MINT, 'Percolator / MSBooster 半监督重打分校准',
               ('• 融合物理得分、深度学习预测保留时间（RT）与预测二级谱强度相关性；',
                '• 靠半监督支持向量机（SVM）在严格 1% FDR 门槛下大幅捞回低信号真实肽段，',
                '  大幅拉升定量前体覆盖度与实测谱图库纯度。'), TEAL)

    smart_card(s, 78, 638, 678, 158, SAND, 'Philosopher & EasyPQP 收口并无缝喂给 DIA-NN',
               ('• 执行 PSM / Peptide / Protein Group 三级严格 FDR 控制并产出蛋白定性表；',
                '• 导出经校准的高质量实测参考谱图库（Spectral Library），直接供 DIA-NN 定量！'), GOLD_INK)

    smart_card(s, 842, 266, 678, 252, SKY, 'DIA-NN（Demichev et al., Nat Methods 2020）四步闭环',
               ('1. 保留时间非线性校准（iRT）与目标/诱饵多维 XIC 峰组提取；',
                '2. 计算峰共洗脱相关性、ppm 质量精度与对称性共十余维特征；',
                '3. 动态前馈深度神经网络（DNN）逐轮清洗分离真实信号与噪音；',
                '4. 跨运行碎片干扰剔除 + QuantUMS / MaxLFQ 导出低缺失定量表。'), BLUE)

    smart_card(s, 842, 538, 678, 258, MINT, '为什么碎片干扰自动剥离（Interference Removal）关键？',
               ('• 在极宽 DIA 隔离窗内，肽段 P 共有 y4–y8 等 6 个可跟踪碎片离子；',
                '• 若恰巧有一条共洗脱杂肽也在同一时刻撞出了重合质量的 y5 峰；',
                '• DIA-NN 监测各碎片跨样本相关性趋势，发现 y5 异常偏离即自动排除其',
                '  定量权重，仅保留最纯净同步碎片用于定量计算，避免虚假高表达！'), TEAL)

    s.foot('Kong et al., Nat Methods 2017 (MSFragger); Demichev et al., Nat Methods 2020 (DIA-NN).')
    return s.save(dict(
        msfragger_ref='Kong et al., Nat Methods 2017',
        diann_ref='Demichev et al., Nat Methods 2020',
        open_search_da=[-150, 500],
        quant_method='QuantUMS / MaxLFQ',
    ))


def dia_lib_vs_free():
    s = MSOmicsSVG('15-01-dia-library-free-vs-dda-lib.svg',
                   'DIA 检索路径权衡：实测分级 DDA/GPF 库 vs DIA-NN 深度学习无库预测',
                   '实测谱图库空间精准但前期机时成本高；in silico 无库预测方便快捷但严禁盲目勾选大量可变修饰引发搜索空间爆炸反压灵敏度', 920)
    pair(s, 678,
         ('基于实测分段 DDA 或 GPF-DIA 谱图库', '先分馏或窄窗扫混样建实测真谱库，再极速精确定量'),
         ('Library-free 深度学习从头无库预测', '直接输入干净 FASTA 两步迭代，谨防多修饰膨胀危机'))

    smart_table(s, (78, 225, 490, 756), 270, 130,
                ('权衡指标', '实测 DDA / GPF 谱图库', 'DIA-NN 两步无库预测'),
                [('前置实验成本', '加跑 6–24 馏分高 pH 分级或 6 针窄窗 GPF-DIA 混样', '零额外机时！直接输入标准 FASTA 开跑'),
                 ('候选搜索空间', '极紧凑：仅查实测库真见过的肽与碎片强弱指纹', 'Pass 1 须预测全景，Pass 2 生成样本伪实测库'),
                 ('修饰与非模式酶', '稳妥解决罕见 PTM、交联肽与非胰酶酶切体系', '常规胰酶极强；非常规酶或冷门修饰预测打折')],
                color=TEAL, highlights=(0, 1), font_size=14)

    smart_card(s, 842, 266, 678, 286, ROSE, '无库预测切记红线：可变修饰与宏蛋白库膨胀陷阱', (), CORAL)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2, 3], [0, 5000, 10000], 3.3, 10800, '允许可变修饰种类数目', '1% FDR 蛋白数', xmin=0)
    for x0, val, fill, lbl in [(0.55, 7600, BLUE, '0–1 修饰'), (1.55, 7450, TEAL, '2 修饰'), (2.55, 2600, CORAL, '≥4 修饰崩盘')]:
        bx = xp(x0) - 28
        by = yp(val)
        s.rect(bx, by, 56, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 12, fill, 700)

    smart_card(s, 842, 572, 678, 224, SKY, '防爆实操指南：何时选无库、何时走混合建库？',
               ('• 常规人体/小鼠/常见作物纯样（Trypsin）：首选无库两步法 + VarMod ≤ 1–2；',
                '• 宏蛋白组/多物种混淆或大规模磷酸化富集样：先用当前样品代表池跑窄窗',
                '  GPF-DIA 或 DDA 分级配 FragPipe 产出实测库后再进 DIA-NN，稳抓低丰度！'), BLUE)

    s.foot('Library-free 两步法在精简 FASTA 下优异，多可变修饰指数级扩张背景假阳性会迫使 FDR 门槛吞噬真阳性。')
    return s.save(dict(
        dda_fractions=[6, 24],
        safe_var_mods_max=2,
        protein_fdr_threshold=0.01,
    ))


def fdr_inflation():
    s = MSOmicsSVG('15-02-target-decoy-fdr-inflation.svg',
                   '目标–诱饵库假发现率：为何 PSM 1% FDR 会令蛋白级真实 FDR 剧烈膨胀',
                   '9900 条真 PSM 聚集回 ~1000 个真实蛋白，而 100 条随机假 PSM 各自孤立占领 ~100 个假蛋白，令蛋白级 FDR 飙升至 ~9%–10%+', 920)
    pair(s, 678,
         ('Target-Decoy 反转序列库估算 q-value', '假设纯粹随机错误撞库等概落入 Target 与 Decoy 序列'),
         ('非对称聚集导致“PSM 1% ≠ Protein 1%”', '假 PSM 分散各自单飞立门户，蛋白假阳性率瞬间放大十倍'))

    smart_card(s, 78, 266, 678, 252, SKY, 'Target–Decoy（Elias & Gygi 2007）对称对抗原理',
               ('• 搜库前将所有 Target 真实蛋白序列逐条倒序拼接为 Decoy 伪库；',
                '• Decoy 保持相同氨基酸组成与长度分布，但在自然界真实不存在；',
                '• 一张真实验谱图错配时落中 Target 与 Decoy 机会均等，从而通过',
                '  FDR ≈ N_decoy / N_target 收紧分数阈值并转化为递增 q-value ≤ 0.01。'), BLUE)

    smart_card(s, 78, 538, 678, 258, ROSE, '不可妥协三层独立控制线',
               ('1. PSM 级（二级谱图匹配）1% FDR：淘汰单谱噪音错配；',
                '2. Peptide 级（独立肽段去重）1% FDR：屏蔽高丰度重复谱刷榜；',
                '3. Protein Group 级（蛋白推理汇总后）1% FDR：Philosopher /',
                '   DIA-NN 全局蛋白 q-value ≤ 0.01，彻底摁死单肽幽灵假蛋白！'), CORAL)

    smart_card(s, 842, 266, 678, 286, SAND, '算数推演：10,000 条 1% FDR PSM 如何在蛋白层放大 10 倍？', (), GOLD_INK)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 6, 12], 2.5, 12, '控制层级对比', '真实 FDR (%)', xmin=0)
    for x0, pct, fill, lbl in [(0.65, 1.0, TEAL, 'PSM层: 1.0%'), (1.75, 9.1, CORAL, '未控蛋白: 9.1%')]:
        bx = xp(x0) - 36
        by = yp(pct)
        s.rect(bx, by, 72, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 13, fill, 700)

    smart_card(s, 842, 572, 678, 224, PALE, '膨胀根源算例拆解：聚类不对称',
               ('• 9,900 条真 PSM 高度集中归入 ≈ 1,000 个高可信真蛋白（每蛋白 ~10 条）；',
                '• 100 条随机乱撞假 PSM 互不相连，几乎每条各自独立捏造出 1 个假蛋白；',
                '• 真实蛋白错判率 = 100 / (1,000 + 100) ≈ 9.1%（大队列更易飙破 20%–30%）！'), MUTED)

    s.foot('Elias & Gygi, Nat Methods 2007; 必须执行 PSM / Peptide / Protein Group 三级独立 1% FDR。')
    return s.save(dict(
        psm_total=10000,
        psm_fdr=0.01,
        true_psms=9900,
        false_psms=100,
        true_proteins=1000,
        false_proteins=100,
        inflated_protein_fdr_pct=9.1,
    ))


def protein_inference_razor():
    s = MSOmicsSVG('15-02-protein-inference-razor-peptides.svg',
                   '蛋白推断简约原则与 Razor 共享肽分配：拒绝同源异构体重复计分',
                   '蛋白推断依据奥卡姆简约覆盖原则区分 Unique 唯一肽与 Shared 共享肽，并通过 Razor 规则将共享肽仅配给证据最充分主蛋白组防定量虚高', 920)
    pair(s, 678,
         ('蛋白“切碎失忆”难题与奥卡姆简约原则', '最小蛋白组集合覆盖所有已验证可信肽段，无专属肽即并组'),
         ('Unique 唯一肽 vs Shared 共享肽 vs Razor 规则', '共享信号绝不一人一份拆或双倍计入，单向锁给证据最多主蛋白'))

    smart_card(s, 78, 266, 678, 286, SKY, '证据拓扑：蛋白组（Protein Group）折叠与 Razor 归属示意', (), BLUE)
    s.text(115, 326, '蛋白组 A（强证据：3 Unique + 1 Shared）', 15, BLUE, weight=700)
    s.text(115, 358, 'Unique 肽: U1, U2, U3（只属于 A，确立独立实体）', 14, TEAL)
    s.rect(115, 382, 595, 44, SAND, r=8, stroke=GOLD_INK, stroke_width=2)
    center(s, 412, 410, '共享肽段 S1（同存于 A 与 B） ──▶ Razor 仅计入 A 定量！', 14, GOLD_INK, 700)
    s.text(115, 466, '蛋白组 B（弱证据：仅含 0–1 Unique + 共享 S1）', 15, MUTED, weight=700)
    s.text(115, 502, '若 B 无专属 Unique（为 A 子集），简约原则直接折叠进 Group A！', 14, CORAL)

    smart_card(s, 78, 572, 678, 224, MINT, '为何绝不能把共享肽“同时喂给 A 和 B 两边定量”？',
               ('• 如果把共享肽 S1 同时计入同源家族 A 与 B，在表达矩阵中就会人为制造',
                '  完全虚假的相关变化（把主蛋白 A 的上调误嫁接成沉默同源蛋白 B 波动）；',
                '• Razor（剃刀）确保每条可信肽段在全库定量总和只出现 1 次。'), TEAL)

    smart_table(s, (842, 995, 1255, 1520), 270, 130,
                ('肽段类别', '定义与归属规则', '科研解读红线'),
                [('Unique 唯一肽', '全库仅属于单一蛋白或不可拆蛋白组', '证明该蛋白实体独立在场的最硬排他证据'),
                 ('Razor 剃刀肽', '多蛋白共享、但排他划给独立肽最多主组', 'MaxQuant/FragPipe 默认主力定量贡献来源'),
                 ('Shared 纯共享', '落于多同源体间且不在非主组重复定量', '报“特定剪接异构体变化”必回核 Unique 肽')],
                color=GOLD_INK, highlights=(0, 1), font_size=14)

    s.foot('Nesvizhskii & Aebersold, MCP 2005 (Protein Inference); Cox et al. (MaxQuant Razor Peptides).')
    return s.save(dict(
        peptide_classes=['Unique', 'Razor', 'Shared'],
        parsimony_principle=True,
        double_counting_prevented=True,
    ))


def crap_contaminants():
    s = MSOmicsSVG('15-02-crap-contaminants-and-filtering.svg',
                   '质谱常见污染库 cRAP（角蛋白/BSA/胰酶）过滤与单肽段蛋白复核红线',
                   '建库阶段必须强行并入 cRAP 污染库防止外源角蛋白与牛血清蛋白错配至样本物种蛋白；下游清表须除污染、诱饵并严审 One-hit wonders', 920)
    pair(s, 678,
         ('为何不并入 cRAP 污染库比“不筛选”更危险？', '缺少人角蛋白与牛血清靶序列时，外源信号会错配成模式物种蛋白！'),
         ('下游读表必杀四道闸门：从除污染到严审单肽段', '清理 REV_、CONTAM、Only-site，标志物蛋白需 ≥ 2 条独立肽支持'))

    smart_table(s, (78, 240, 495, 756), 270, 130,
                ('典型污染/伪影', '物理真实来源', '未并入 cRAP 或未过滤后果'),
                [('人源角蛋白 KRT1/2/9', '实验员皮肤皮屑、头发、落尘及静电荷吸附', '小鼠或植物样本误报跨种上皮角蛋白虚增假阳'),
                 ('牛血清蛋白 BSA', '细胞培养残余胎牛血清或纯化封闭缓冲液', '占用主峰拉偏归一尺度并误配至宿主白蛋白'),
                 ('猪胰蛋白酶 Trypsin', '酶解实验外加测序级胰酶或磁珠链霉亲和素', '强峰霸占 Top-N 窗口并混入差异榜单误导结论')],
                color=CORAL, highlights=(0, 1), font_size=14)

    smart_card(s, 842, 266, 678, 252, MINT, '读取结果矩阵（proteinGroups / pg_matrix）前 4 行硬过滤规则',
               ('1. 剔除诱饵反向序列：过滤 Reverse == "+" 或 ID 含 REV__；',
                '2. 剔除污染序列：过滤 Potential contaminant == "+" 或前缀 contam_；',
                '3. 剔除纯修饰位点凑数条目：过滤 Only identified by site == "+"；',
                '4. 独立支撑门槛：科研关键标志物应尽量要求 ≥ 2 unique/razor peptides。'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '为什么单肽段鉴定（One-hit wonders）常被审稿人拒之门外？',
               ('• 虽然全局 Protein 1% FDR 容许少数真实极短低丰度蛋白只凭 1 条高分肽过线；',
                '• 但单肽段失去了第二条独立序列相互佐证的几何保护，一旦随机噪音或修饰',
                '  误配踩中孤立门限就毫无回旋余地；若想宣称单一蛋白作为关键生物学发现，',
                '  必须手检该单条肽段的二级 b/y 连续碎裂匹配完整度或补跑靶向 PRM 验证。'), MUTED)

    s.foot('Mellacheruvu et al. / The GPM cRAP database; 下游分析前必须执行污染与单肽段双重清洗审核。')
    return s.save(dict(
        crap_sources=['Keratin', 'BSA', 'Trypsin'],
        filter_columns=['Reverse', 'Potential contaminant', 'Only identified by site'],
        min_peptides_recommended=2,
    ))


FIGURES = [
    dda_vs_dia,
    msfragger_and_diann,
    dia_lib_vs_free,
    fdr_inflation,
    protein_inference_razor,
    crap_contaminants,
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
