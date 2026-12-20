#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 15 Chapters 03–04."""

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


def maxlfq_delayed():
    s = MSOmicsSVG('15-03-maxlfq-delayed-normalization.svg',
                   'MaxLFQ（Cox 等, MCP 2014）：配对共有肽段比值重构与延迟归一化',
                   'MaxLFQ 对两两样本只使用共同检出高精肽段中位数比值通过最小二乘恢复相对丰度轮廓，并于末尾执行延迟归一化抵御极端缺失畸变', 920)
    pair(s, 678,
         ('为何不能直接加总所有肽段强度做总和归一？', '低丰度肽段在大跨度实验随机缺失直接扯垮简单总和'),
         ('MaxLFQ (Cox 2014)：先配对求比、再延迟定标', '仅取交集肽中位数比，最后统一求解各运行全局缩放因子'))

    smart_card(s, 78, 266, 678, 286, SKY, 'Step 1–2：样本 i vs j 只靠共同检出肽中位数比重构轮廓', (), BLUE)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2, 3], [0, 2, 4], 3.3, 4.4, '高可信共享肽段对比', 'log2 强度比', xmin=0)
    for x0, val, lbl, fill in [
        (0.55, 2.05, 'P1:+2.05', TEAL),
        (1.30, 1.98, 'P2:+1.98', BLUE),
        (2.05, 2.02, 'P3:+2.02', TEAL),
        (2.80, 0.35, 'P4干扰弃', CORAL),
    ]:
        bx = xp(x0) - 24
        by = yp(val)
        s.rect(bx, by, 48, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 78, 572, 678, 224, MINT, '全局最小二乘联立重构：min Σ (log I_i − log I_j − log r_ij)²',
               ('• 样本 A 哪怕漏掉低信号 Pep5，只要与 B 靠 Pep1–3 建立中位数比 r_AB = 4×，',
                '  且与 C 通过另一组共享肽建立比值，整张图谱即通过最优化求解出完整比例；',
                '• 彻底绕开缺失值造成的分母残缺，单条离群错配肽亦被中位数天然屏蔽。'), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, 'Step 3 精髓：为什么“延迟归一化（Delayed Normalization）”高明？',
               ('• 若在配对之前粗暴按总蛋白强度均值归一各样品，某些处理组因大规模',
                '  分泌抑制导致低表达蛋白大片缺失时，分母总和早已偏低拉高假信号；',
                '• MaxLFQ 延迟至全库两两比对完成之后，假设“大多数背景蛋白跨样本相对稳定”，',
                '  反推使得全蛋白组样本间配对比整体波动最小的全局缩放系数 N_s！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, 'DIA-NN / MaxQuant 实战默认标配边界',
               ('• 在 DIA-NN（QuantUMS / MaxLFQ）与 MaxQuant 中均为无标记默认主力；',
                '• 唯一例外注意：当细胞整体发生极剧烈全局合成压低或极纯化下拉复合物（IP-MS）',
                '  且其中超过 50% 以上蛋白皆单向暴涨时，“大多数背景恒定”前提失效，此时应改',
                '  以已知外加 Spike-in 蛋白或内参做受控校准，切勿盲目依赖全局延迟归一。'), MUTED)

    s.foot('Cox et al., Mol Cell Proteomics 2014 (MaxLFQ); DIA-NN QuantUMS 默认兼容该核心哲学。')
    return s.save(dict(
        maxlfq_ref='Cox et al., MCP 2014',
        median_pairwise_ratio=True,
        delayed_normalization=True,
    ))


def tmt_compression():
    s = MSOmicsSVG('15-03-tmt-ratio-compression-sps-ms3.svg',
                   'TMT / iTRAQ 共分离干扰引起的比率压缩危机与 SPS-MS3 破局',
                   'TMT MS2 因前体隔离窗共分离 1:1 背景肽使真实 10:1 差异压缩成 ~2.5:1；SPS-MS3 挑多条干净 MS2 碎片再打 MS3 还原真实倍数', 920)
    pair(s, 678,
         ('TMT MS2 致命伤：共分离干扰导致比率压缩', '背景无关肽段的 1:1 报告离子直接混稀释靶蛋白差异'),
         ('硬件破局：SPS-MS3（McAlister 等 2014）', '同步挑选多条干净 MS2 骨架子离子送进 MS3 干净定量'))

    smart_card(s, 78, 266, 678, 286, ROSE, '定量幻觉：10 : 1 真实差异如何被 MS2 共分离压扁成 2.5 : 1？', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2, 3], [0, 6, 12], 3.3, 13.0, 'TMT 采集模式比较', '差异倍数 FC', xmin=0)
    for x0, val, fill, lbl in [
        (0.65, 9.8, BLUE, '真实: 10.0×'),
        (1.65, 2.5, CORAL, 'MS2: 2.5×(压缩)'),
        (2.65, 8.8, TEAL, 'SPS-MS3: 8.8×'),
    ]:
        bx = xp(x0) - 26
        by = yp(val)
        s.rect(bx, by, 52, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 12, fill, 700)

    smart_card(s, 78, 572, 678, 224, PALE, '压缩算数推演：共分离背景峰 50:50 的稀释毒害',
               ('• 真实靶肽处理组 100 vs 对照组 10（真实倍比 10 : 1）；',
                '• 因 MS1 窄窗（0.7–1.2 m/z）仍会放进 1:1 共洗脱背景干扰肽（各 50）；',
                '• MS2 低质荷比报告离子（126–135N）加和混读变成 (100+50) : (10+50) = 2.5 : 1！'), MUTED)

    smart_card(s, 842, 266, 678, 252, MINT, 'SPS-MS3（Synchronous Precursor Selection MS3）原理',
               ('1. MS1 分选后进离子阱温和 CID 打碎产生 MS2 定性图谱并完成序列鉴定；',
                '2. 不拿 MS2 的低端报告离子定量，而是算法在 MS2 上同时并发锁定',
                '   多条（Top-10）确认只来自目标靶肽骨架的纯净无杂峰 b/y 特征碎片；',
                '3. 将这批纯洁子离子共同送进 MS3 高能 HCD 碰撞池炸出报告离子精确定量！'), TEAL)

    smart_card(s, 842, 538, 678, 258, SKY, 'SPS-MS3 与 FAIMS 工程选型权衡',
               ('• 真实性增益：几乎完全甩掉 MS1 邻近干扰峰，倍数还原到 8×–10× 水平；',
                '• 吞吐代价：增加三级扫描时间使每次 MS 循环慢约 15%–25%，整体蛋白鉴定',
                '  深度略低，高通量仪器常联用 FAIMS 离子淌度电压过滤把 MS2 共分离降半，',
                '  若跑差异倍数精密验证、信号转导磷酸化或精准阈值筛选强烈推荐 SPS-MS3！'), BLUE)

    s.foot('Ting et al., Nat Methods 2011 (Ratio compression); McAlister et al., Anal Chem 2014 (SPS-MS3).')
    return s.save(dict(
        true_fold_change=10.0,
        ms2_compressed_fold_change=2.5,
        sps_ms3_restored_range=[8.0, 10.0],
        sps_ref='McAlister et al., Anal Chem 2014',
    ))


def mbr_and_tmt_bridge():
    s = MSOmicsSVG('15-03-mbr-fdr-and-tmt-bridge.svg',
                   '跨运行匹配 MBR 转移 FDR 防线与多套 TMT 桥接通道（Bridge）实验设计',
                   '盲目开 MBR 无控制转移假发现率会将噪声背景强行填进缺失组；超过 16/18 标的多套 TMT 实验每套必须嵌入共同混池桥接通道消除批间割裂', 920)
    pair(s, 678,
         ('无标记 MBR 跨运行“硬挖峰”必须控制转移 FDR', '跨异质性大样品（如血清 vs 裂解液）极易把基线噪点当定量'),
         ('超单套数量的多批 TMT：共有混池 Bridge 通道是命脉', '各套独归一化再强拼必造毁灭性批次效应，须用共同桥接锚定'))

    smart_card(s, 78, 266, 678, 252, ROSE, 'MBR（Match Between Runs）便利背后的假阳性黑洞',
               ('• 运作逻辑：样本 A 打出 MS2 确认肽段 P 在 (m/z, RT)，样本 B 没抽到',
                '  MS2，软件直接跑回样本 B 的 MS1 对应小窗积分强行填回定量值；',
                '• 失控隐患：如果组间差距巨大（如空白对照 vs 强刺激）或 RT 微飘，',
                '  不控 Transfer FDR（如 IonQuant FDR-controlled MBR）会生填假信号！'), CORAL)

    smart_card(s, 78, 538, 678, 258, SKY, '何时审慎开 MBR、何时直接切 DIA？',
               ('1. 同质组织生物重复内填缺失且打开 FDR 质控（ppm + 同位素分布检验）：收益大；',
                '2. IP-MS 免疫共沉淀与空白阴性对照之间、或异质器官队列间：严禁无控 MBR！',
                '3. 若本质上就是做大队列且极痛恨 MBR 幽灵转移风险：最彻底解法是在实验前',
                '   改选 DIA-NN 采集——天然靠实测全覆盖 MS2 碎片定量而非靠 MS1 盲猜！'), BLUE)

    smart_card(s, 842, 266, 678, 286, MINT, '多套 TMT 实验（例：120 例拆 8 套 16-plex）共有 Bridge 锚点', (), TEAL)
    for y0, left_lbl, right_lbl in [
        (320, 'Set 1: 126=Bridge混池', '127N..134N = 病人 1–15'),
        (384, 'Set 2: 126=Bridge混池', '127N..134N = 病人 16–30'),
        (448, 'Set 8: 126=Bridge混池', '127N..134N = 病人 106–120'),
    ]:
        s.rect(872, y0, 195, 44, SAND, r=6, stroke=GOLD_INK, stroke_width=2)
        s.rect(1078, y0, 412, 44, SKY, r=6, stroke=BLUE, stroke_width=1.5)
        center(s, 969, y0 + 27, left_lbl, 13, GOLD_INK, 700)
        center(s, 1284, y0 + 27, right_lbl, 13, BLUE, 700)
    s.text(874, 524, '↑ 完全同一管均匀混标：套内各通道全除自身套 126 Bridge 实现跨套锚定 ↑', 13, TEAL, weight=700)

    smart_card(s, 842, 572, 678, 224, SAND, '下游多套 TMT 正确标准化四步走（拒绝生拼！）',
               ('① 样本随机分散打入不同 TMT 套，避免同组全扎在同一 Set；② 各通道先做套内',
                '中位数上样校正；③ 每个蛋白在各样本强度分别除以同套 Bridge 通道得跨套比值；',
                '④ 用 limma::removeBatchEffect 或 ComBat 核对批次残留后再送统计检验。'), GOLD_INK)

    s.foot('Yu et al. (IonQuant Transfer FDR); Brenes et al. (Multi-batch TMT Bridge reference channel).')
    return s.save(dict(
        tmt_plex_max=18,
        bridge_channel_required=True,
        mbr_requires_transfer_fdr=True,
    ))


def ptm_075_vs_flr():
    s = MSOmicsSVG('15-04-ptm-localization-075-vs-flr.svg',
                   '修饰位点定位：肽段 1% FDR ≠ 定域正确，Class I (p ≥ 0.75) vs 全局 FLR',
                   '通过 1% FDR 的磷酸化肽段若缺位点区分 b/y 碎片仍会错摆位置；Ascore/ptmRS p ≥ 0.75 是经验阈值，现代队列需靠诱饵氨基酸校准全局 1% FLR', 920)
    pair(s, 678,
         ('双关口逻辑：整肽 FDR 过关不代表修饰落点准确', '一串紧挨的 S-T-S 序列极易只靠微弱噪音把磷酸塞错邻居'),
         ('局部经验线 p ≥ 0.75 vs 全局假定位率 FLR', '借物理禁区丙氨酸 A / 亮氨酸 L 充当诱饵算出全局 1% FLR 标尺'))

    smart_card(s, 78, 266, 678, 286, SKY, '同一条极高置信磷酸化肽：为何位点定域依然可能出错？', (), BLUE)
    s.text(112, 326, '高置信肽骨架（PSM q = 0.0005, 总质量 +79.9663 Da）：', 14, BLUE, weight=700)
    s.rect(112, 354, 608, 56, PALE, r=8, stroke=MUTED, stroke_width=1.5)
    center(s, 416, 388, 'E - L - V - [ S1  ?  T2  ?  S3 ] - P - K （需 S1/T2 间特征碎片）', 15, INK, 700)
    s.text(112, 452, '• 若恰巧打出决定性 y4/b4 峰区分 S1 与 T2：p ≥ 0.75（Class I 确认）；', 13, TEAL)
    s.text(112, 492, '• 若无区分碎片峰：整肽仍 1% FDR 过审，但落点 P ≈ 0.50 属模糊共定位！', 13, CORAL)

    smart_card(s, 78, 572, 678, 224, MINT, 'Ascore / PTMScore / ptmRS 分层标准',
               ('• Class I（P ≥ 0.75）：主流可用标准，可用于位点统计汇总、Motif 富集与画热图；',
                '• Class II / III（P < 0.75）：归于不确定模糊位点，做精准单点功能突变体实验',
                '  之前务必回查原始二级质谱碎片峰图并慎选无争议的绝对 Class I 核心位点！'), TEAL)

    smart_card(s, 842, 266, 678, 286, ROSE, '超大队列单纯死守 P ≥ 0.75 依然偏松（藏 5%–15% 错位）', (), CORAL)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 8, 16], 2.5, 16.5, '位点过滤规则', '错位率 FLR (%)', xmin=0)
    for x0, val, fill, lbl in [(0.7, 11.5, CORAL, '裸卡 p≥0.75 (5–15%)'), (1.7, 1.0, TEAL, '诱饵定标 1% FLR')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 12, fill, 700)

    smart_card(s, 842, 572, 678, 224, SAND, 'Decoy Amino Acid 诱饵校准全局 FLR（DeepFLR / PTMProphet）',
               ('• 原理：刻意把“正常真核生物几乎不被激酶稳定磷酸化的丙氨酸 A / 亮氨酸 L”',
                '  当作虚设候选受体一起搜库定域；统计过阈落中 A/L 的假位点比例，从而反算',
                '  需要把局部概率门槛抬高至多少（如 p ≥ 0.90–0.98）才真正锁死全局 1% FLR！'), GOLD_INK)

    s.foot('Beausoleil et al., Nat Biotechnol 2006 (Ascore); Ramsbottom / DeepFLR / PTMProphet decoy-based FLR.')
    return s.save(dict(
        phospho_mass_shift_da=79.9663,
        class_i_prob_threshold=0.75,
        naive_flr_range_pct=[5, 15],
        target_flr_pct=1,
    ))


def ptm_vs_total_protein():
    s = MSOmicsSVG('15-04-ptm-vs-total-protein-norm.svg',
                   '修饰组常见逻辑谬误：必须拿修饰信号除以母蛋白总表达变化',
                   '处理组某靶蛋白总丰度自身涨 4 倍而磷酸化占有率保持 10% 不变时，原始磷酸化强度仍显涨 4 倍；除以全蛋白背景才能鉴别真激酶催化活化', 920)
    pair(s, 678,
         ('伪激活幻觉：母蛋白自己涨 4 倍拖着修饰信号虚涨', '单分子磷酸化占比（10% → 10%）其实原地踏步'),
         ('真实催化活化：修饰倍数明显脱离母蛋白总丰度轨迹', '经 Δlog2(PTM) − Δlog2(Total Protein) 剥离后仍显著偏离'))

    smart_table(s, (78, 210, 395, 575, 756), 270, 130,
                ('对比情境', '未富集总蛋白', '原始 PTM 信号', '校正后真占有率'),
                [('A 纯转录上调', '100 → 400 (4.0×)', '10 → 40 (4.0×)', '10%→10% (1.0× 假阳)'),
                 ('B 真激酶激活', '100 → 100 (1.0×)', '10 → 45 (4.5×)', '10%→45% (4.5× 真激活)'),
                 ('C 隐蔽强活化', '100 → 50 (0.5×)', '10 → 15 (1.5×)', '10%→30% (3.0× 险漏检)')],
                color=CORAL, highlights=(0, 3), font_size=13)

    smart_card(s, 842, 266, 678, 286, SAND, '实验分样与标准数学校正工作流（MSstatsPTM 模型）', (), GOLD_INK)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 2, 4], 2.5, 4.8, '情景 A（仅母蛋白涨4倍）度量比较', '处理 / 对照 FC', xmin=0)
    for x0, val, fill, lbl in [(0.55, 4.0, CORAL, '裸PTM: 4.0×'), (1.30, 4.0, BLUE, '母蛋白: 4.0×'), (2.05, 1.0, TEAL, '校正后: 1.0×')]:
        bx = xp(x0) - 26
        by = yp(val)
        s.rect(bx, by, 52, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 842, 572, 678, 224, SKY, '何时必须同步测 Total Proteome？何时空窗可豁免？',
               ('• 长期药物、敲除、发育与肿瘤队列（≥ 数小时/天）：必须取 5%–10% 同源裂解液',
                '  平行跑全蛋白组，执行 Δlog2(PTM_norm) = Δlog2(PTM_raw) − Δlog2(Total)；',
                '• 极急性响应（1–15 分钟内生长因子刺激）：蛋白来不及大量翻倍或降解，可直接分析。'), BLUE)

    s.foot('Kohler et al. (MSstatsPTM); Wu et al., Mol Cell Proteomics 2011 (Total protein normalization).')
    return s.save(dict(
        false_scenario_total_fc=4.0,
        false_scenario_ptm_raw_fc=4.0,
        false_scenario_norm_fc=1.0,
        acute_exception_min=[1, 15],
    ))


def phospho_motif_ksea():
    s = MSOmicsSVG('15-04-phospho-kinase-motif-enrichment.svg',
                   '磷酸化下游机理：Class I 序列窗口提取、Motif 基序富集与 KSEA 激酶活性',
                   '筛选校正后 Class I (p ≥ 0.75) 位点提取 ±7 aa 窗口做 Motif 富集，结合 PhosphoSitePlus 与 KSEA 集体检验推断上游主导激酶激活', 920)
    pair(s, 678,
         ('从位点列表向激酶信号网络跃迁（Motif + KSEA）', '单靠一两个位点猜激酶脆弱，集体底物趋势检验才够稳健'),
         ('经典识别基序特征与上游主导激酶推断流程', '±7 aa 窗口定识别模块，KSEA 计算底物群组 Z-score 与 FDR'))

    smart_table(s, (78, 225, 490, 756), 270, 130,
                ('步骤阶段', '关键数据输入与参数', '经典信号学产出例证'),
                [('1. 位点窗口提取', '取校正后 Class I 位点截中心 ±7 aa (15-mer)', '消除异构体重复偏移并齐背景长度'),
                 ('2. Motif-X / pLogo', '差异位点 vs 基因组同 S/T/Y 随机背景富集', '[pS/pT]-P→CDK/MAPK; R-X-X-pS→AKT'),
                 ('3. KSEA / RoKAI', '调用 PhosphoSitePlus 底物集看整体 Δlog2FC', '收敛零散下游位点为主导激酶 Z-score')],
                color=TEAL, highlights=(0, 1), font_size=14)

    smart_card(s, 842, 266, 678, 286, MINT, 'KSEA（激酶–底物富集分析）统计学核心判别直觉', (), TEAL)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [-3, 0, 3, 6], 2.5, 6.2, '下游底物群体均值方向', 'KSEA Z-score', xmin=0, ymin=-3)
    s.line(xp(0), yp(0), xp(2.5), yp(0), MUTED, 1.2)
    for x0, val, fill, lbl in [(0.55, 3.8, CORAL, 'mTOR (+3.4)'), (1.30, 0.3, MUTED, '背景 (~0)'), (2.05, -2.0, BLUE, 'GSK3β (-1.5)')]:
        y_base = yp(0)
        y_val = yp(val)
        y_top = min(y_base, y_val)
        h_val = max(abs(y_val - y_base), 2)
        s.rect(xp(x0) - 26, y_top, 52, h_val, fill, r=4, opacity=0.88)
        center(s, xp(x0), y_top - 8, lbl, 11, fill, 700)

    smart_card(s, 842, 572, 678, 224, PALE, '谨防“文献偏见”与单底物误推',
               ('• PhosphoSitePlus 已知注释激酶仍存在热门通路偏向（冷门激酶底物极少）；',
                '• RoKAI 通过整合蛋白相互作用及协同磷酸化网弥补小底物数激酶效力；',
                '• 始终先拿母蛋白校正后的 Δlog2FC 输入 KSEA，切忌用未校正原表算出假激活！'), MUTED)

    s.foot('Casado et al., Sci Signal 2013 (KSEA); Yilmaz et al., Nat Commun 2021 (RoKAI).')
    return s.save(dict(
        flanking_aa=7,
        window_mer=15,
        class_i_threshold=0.75,
        motifs=['[pS/pT]-P', 'R-X-X-[pS/pT]'],
        tools=['Motif-X', 'pLogo', 'KSEA', 'RoKAI'],
    ))


FIGURES = [
    maxlfq_delayed,
    tmt_compression,
    mbr_and_tmt_bridge,
    ptm_075_vs_flr,
    ptm_vs_total_protein,
    phospho_motif_ksea,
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
