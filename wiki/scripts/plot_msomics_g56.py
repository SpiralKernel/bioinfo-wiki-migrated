#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 15 Chapters 05–06."""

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


def xcms_and_mzmine():
    s = MSOmicsSVG('15-05-xcms-centwave-and-mzmine.svg',
                   '非靶向代谢组前处理：mzML 质心化、XCMS (centWave) / MZmine 与 Obiwarp 对齐',
                   '从 msconvert 质心化转入 mzML 起步，XCMS centWave 用连续小波精准抓峰（对比 MZmine），经 Obiwarp 对齐保留时间漂移再缺峰回填', 920)
    pair(s, 678,
         ('XCMS (centWave) vs MZmine：精确捕捉三维特征峰', '先高精锁定 m/z 连续 ROI 轨迹，再借墨西哥帽小波拟合不同峰宽'),
         ('保留时间非线性校正（Obiwarp）与缺峰回填', '修正色谱老化的 RT 偏移并用 fillChromPeaks 抢回真实低峰积分'))

    smart_table(s, (78, 225, 490, 756), 270, 130,
                ('流水线环节', '核心参数与算法本质', '典型数值与避坑'),
                [('1. msconvert转mzML', 'vendor peakPicking=1- 将连续波质心化', '剔除正负切换串扰并压缩体积 10×'),
                 ('2. centWave / ADAP', '先划 ppm 误差 ROI 再多尺度小波抓宽窄峰', 'Orbitrap 设 5–15 ppm; peakwidth=c(5,30)s'),
                 ('3. Obiwarp + 回填', '动态时间规整纠 RT + fillChromPeaks 重积分', '纠回 0.1–0.5 min 漂移并消灭硬零值')],
                color=BLUE, highlights=(0, 1), font_size=14)

    smart_card(s, 842, 266, 678, 286, SKY, 'centWave 核心两阶段：ROI 质荷比轨迹 → CWT 小波识别', (), BLUE)
    xp, yp = axes(s, 945, 350, 280, 116, [0, 10, 20, 30], [0, 50, 100], 32, 110, '局部洗脱时间窗 (sec)', 'EIC 强度', xmin=0)
    real_pk = [(3, 4), (8, 8), (12, 35), (15, 92), (18, 42), (22, 10), (28, 5)]
    noise_pk = [(3, 25), (10, 27), (18, 24), (25, 26), (30, 25)]
    s.poly([(xp(x), yp(y)) for x, y in real_pk], BLUE, 3)
    s.poly([(xp(x), yp(y)) for x, y in noise_pk], CORAL, 2.2, stroke_dasharray='6 4')
    key(s, 1255, 382, '真高斯/拖尾峰 (CWT)', BLUE)
    key(s, 1255, 414, '基线化学毛刺 (剔除)', CORAL)

    smart_card(s, 842, 572, 678, 224, PALE, 'XCMS vs MZmine 3/4 实战选型对照',
               ('• XCMS (R/Bioconductor)：全命令行脚本极适合纳入自动化容器流水线（nf-core）；',
                '• MZmine 3/4 (Java/ADAP)：提供极佳交互可视化谱峰切片、共洗脱反卷积切双峰',
                '  与直连 GNPS FBMN / SIRIUS 的一键标准格式导出（.mgf + quant table）。'), MUTED)

    s.foot('Tautenhahn et al., BMC Bioinformatics 2008 (centWave); Schmid et al., Nat Biotechnol 2023 (MZmine 3).')
    return s.save(dict(
        engines=['XCMS (centWave)', 'MZmine (ADAP)'],
        ppm_range=[5, 15],
        peakwidth_sec=[5, 30],
        rt_alignment='Obiwarp',
    ))


def esi_camera_adducts():
    s = MSOmicsSVG('15-05-esi-adducts-camera-grouping.svg',
                   '电喷雾 ESI 加合物、同位素与 CAMERA 去冗余（防止“十倍虚假特征”）',
                   '同一个谷氨酸分子在 ESI 正模式产生 [M+H]+、[M+Na]+、[M+K]+、13C 同位素与脱水碎片共 10+ 特征；CAMERA 依据同洗脱 RT 与强相关性聚拢去冗余', 920)
    pair(s, 678,
         ('为何 30,000 个特征表里仅对应 ~2,000–3,000 个真分子？', '电喷雾产生加合物、重同位素簇与源内脱水裂解多胞胎'),
         ('CAMERA / RAMClustR 按同 RT 与线性相关聚拢', '一个分子只保留单一主代表峰统计检验，禁止重复计数 BH-FDR'))

    smart_card(s, 78, 266, 678, 286, ROSE, '同一中性分子 M（146.07 Da）的衍生伪独立特征家族', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [120, 140, 160, 180, 200], [0, 60, 120], 200, 130, '完全同一 RT 下不同 m/z 派生峰', '相对强度', xmin=120)
    for mz, h, lbl, fill in [
        (130.05, 32, '-H2O', MUTED),
        (147.08, 86, '[M+H]+', BLUE),
        (154.08, 22, '13C', TEAL),
        (164.10, 34, '+NH4', GOLD_INK),
        (173.06, 78, '[M+Na]+', CORAL),
        (189.03, 28, '[M+K]+', ROSE),
    ]:
        bx = xp(mz) - 4
        by = yp(h)
        s.rect(bx, by, 8, yp(0) - by, fill)
        center(s, xp(mz), by - 8, lbl, 11, fill, 700)

    smart_card(s, 78, 572, 678, 224, PALE, '直接拿全量 30,000 特征跑差分统计会怎样？',
               ('• 同一个分子因在加钠/加钾/同位素上同时波动，在差异榜单里连占 10 行位置；',
                '• 一方面多重检验分母暴涨十倍压低真实 FDR，另一方面下游做 KEGG 通路富集时',
                '  误把一个“真正变化的小分子”当成十个命中代谢物疯狂拉高通路显著性！'), MUTED)

    smart_card(s, 842, 266, 678, 252, MINT, 'CAMERA（Kuhl 等, Anal Chem 2012）三步去冗余原理',
               ('1. 保留时间分组（groupFWHM）：利用衍生峰物理同源、必定同一毫秒流出柱子，',
                '   先把共洗脱峰划进同一个候选伪谱群组（Pseudospectrum, PCgroup）；',
                '2. 跨样本高度共线验证（calcCaS）：同源峰跨样本强度必然维持 Pearson r > 0.85；',
                '3. 精准质差查表定名：锁定 1.00335 Da (13C)、21.9819 Da (Na-H) 归于同一真分子！'), TEAL)

    smart_card(s, 842, 538, 678, 258, SKY, '正负离子模式（ESI+ / ESI-）典型质差参考卡',
               ('• ESI 正离子常用：[M+H]+ (+1.0073)、[M+NH4]+ (+18.0344)、[M+Na]+ (+22.9892)、',
                '  [M+K]+ (+38.9632) 及源内中性丢失 -H2O (-18.0106)、-CO2 (-43.9898)；',
                '• ESI 负离子常用：[M-H]- (-1.0073)、[M+HCOO]- (+44.9982)、[M+Cl]- (+34.9694)；',
                '• 最终每个 PCgroup 只提最纯净高信噪单代表离子（常见主离子 [M+H]+/[M-H]-）。'), BLUE)

    s.foot('Kuhl et al., Anal Chem 2012 (CAMERA); 同源去冗余可消减 70%–90% 伪独立冗余特征。')
    return s.save(dict(
        camera_ref='Kuhl et al., Anal Chem 2012',
        adducts_pos=['[M+H]+', '[M+Na]+', '[M+K]+', '[M+NH4]+'],
        isotope_delta_da=1.00335,
        na_minus_h_da=21.9819,
        correlation_cutoff=0.85,
    ))


def pooled_qc_drift():
    s = MSOmicsSVG('15-05-pooled-qc-drift-and-rsd.svg',
                   'Pooled QC 序列信号漂移校正（LOESS / SERRF）与 RSD > 30% 硬滤波',
                   '随机化样本顺序并每 6–10 针穿插相同混标 Pooled QC 拟合非线性响应漂移曲线；校正后强制清除 Blank 不达标与 QC RSD > 20%–30% 伪特征', 920)
    pair(s, 678,
         ('质谱连续进样漂移危机：第 1 天 vs 第 3 天信号掉幅', '组别如不随机打乱顺序，生物差异与仪器污染漂移彻底死锁！'),
         ('Pooled QC 贯序混标：校正曲线 + 硬 RSD 门禁双重保真', '用 QC 样本 100% 纯仪器波动拟合 LOESS/SERRF 回调样本真值'))

    smart_card(s, 78, 266, 678, 286, SKY, '校正前后对比：贯序 Pooled QC 捕捉信号衰减与曲线拉平', (), BLUE)
    xp, yp = axes(s, 180, 350, 290, 116, [0, 25, 50, 75, 100], [0, 50, 100], 105, 105, '连续进样序列编号 (Run Order)', 'QC 强度%', xmin=0)
    raw_qc = [(4, 96), (14, 92), (24, 83), (36, 77), (48, 69), (60, 61), (72, 56), (84, 48), (96, 43)]
    corr_qc = [(4, 91), (14, 93), (24, 90), (36, 92), (48, 89), (60, 91), (72, 92), (84, 88), (96, 91)]
    s.poly([(xp(x), yp(y)) for x, y in raw_qc], CORAL, 3)
    s.poly([(xp(x), yp(y)) for x, y in corr_qc], TEAL, 3)
    key(s, 500, 382, '校正前漂移下降', CORAL)
    key(s, 500, 414, 'LOESS/SERRF 回调', TEAL)

    smart_card(s, 78, 572, 678, 224, SAND, '绝对不能破的实验进样编排死命令',
               ('1. 采集最开始先空跑 5–10 针混标 QC 彻底润洗平衡色谱柱表面；',
                '2. 全部实验组与对照组随机混排进样！绝不可先打完所有正常组再打疾病组；',
                '3. 每隔 6–10 针真实实验样本必插 1 针同一管 Pooled QC + 定期空白 Blank。'), GOLD_INK)

    smart_table(s, (842, 1005, 1260, 1520), 270, 130,
                ('质控过滤闸门', '数理检查规则与软件实现', '行业通用安全阈值线'),
                [('1. Blank 过滤', '样本平均强度须碾压溶剂空白本底', 'Sample/Blank ≥ 3–5× 除背景杂峰'),
                 ('2. LOESS/SERRF', '按 QC 时间序列波动做非线性回归校正', '精确除数还原夹杂其间的样本真值'),
                 ('3. QC RSD 滤波', '校准后核算全部 QC 重复针相对标准差', '强制剔除 RSD > 20%–30% 不稳特征')],
                color=TEAL, highlights=(0, 2), font_size=14)

    s.foot('Dunn et al., Nat Protoc 2011 (Pooled QC & RSD); Fan et al., Anal Chem 2019 (SERRF).')
    return s.save(dict(
        qc_interval_samples=[6, 10],
        blank_ratio_min=3,
        qc_rsd_cutoff_pct=[20, 30],
        drift_methods=['LOESS (QC-RLSC)', 'SERRF'],
    ))


def msi_levels():
    s = MSOmicsSVG('15-06-metabolite-msi-levels-1to4.svg',
                   '代谢物鉴定 MSI 四级置信阶梯（Levels 1–4）：严禁拿 MS1 单匹配冒充 Level 1',
                   'MSI 标准规定 Level 1 须同机同柱纯标准品验证 RT+MS/MS；Level 2 为可靠二级谱库高分匹配；严禁拿仅仅一级 MS1 碰撞 HMDB 异构体当确认发现', 920)
    pair(s, 678,
         ('MSI（Sumner 2007/2014）全球通用四级置信阶梯', '明确写清每个代谢物处于第几级可信层，学术界才认账'),
         ('头号科研禁区：仅靠一级 MS1 精确质量报定性发现', 'C6H12O6 对应几十种己糖，1 ppm 也绝对分不清同分异构体'))

    smart_table(s, (78, 220, 490, 756), 270, 98,
                ('MSI 置信级别', '强制物理证据门槛要求', '科研报告规范与禁忌'),
                [('Level 1 已确认', '同机同柱实测纯标准品 RT + MS/MS 双吻合', '唯一金标确证！未自测标品严禁称 Level 1'),
                 ('Level 2 推测注释', '可靠二级谱库高相似度匹配 (GNPS/NIST)', '非靶向主力上限，须注明 Cosine 与匹配峰数'),
                 ('Level 3 推测类别', '中性丢失或 CANOPUS 锁定明确化学大类', '如“酰基肉碱类”，禁编单体塞进 KEGG 酶节点'),
                 ('Level 4 未知特征', '仅高分辨 m/z、推导分子式与 RT 或仅 MS1', '禁拿仅 MS1 撞库冒充标志物！留待 MS2 验证')],
                color=BLUE, highlights=(0, 3), font_size=14)

    smart_card(s, 842, 266, 678, 252, ROSE, '为什么高分辨 MS1 哪怕精度达到 1 ppm 依然不能定性？',
               ('• 一级全扫 MS1 只能称量分子的“总体重”——精确到小数点后四位也仅仅',
                '  限制了碳氢氧氮原子个数，对原子在三维空间“怎么拼成骨架”一无所知！',
                '• 例：亮氨酸（Leucine）、异亮氨酸（Isoleucine）与正亮氨酸分子式完全一样',
                '  均为 C6H13NO2（精确质荷比分毫不差），只有靠色谱 RT 与 MS2 碎片区别！'), CORAL)

    smart_card(s, 842, 538, 678, 258, SKY, '审稿人与期刊检查清单：投稿表格必须标明什么？',
               ('1. 每一条报出的重要差异代谢物必须附带清晰单独一列标注 MSI Level (1–4)；',
                '2. Level 2 须附实测实验 MS2 vs 库中参考谱镜像对比图（Mirror Plot）；',
                '3. 关键转化医学候选分子最终仍应购买纯化学标准品在同柱跑通验证至 Level 1！'), BLUE)

    s.foot('Sumner et al., Metabolomics 2007 (MSI Levels 1–4); MS1-only database hits do not establish compound identity.')
    return s.save(dict(
        msi_levels=[1, 2, 3, 4],
        level_1_requires=['Authentic Standard', 'Matched RT', 'Matched MS/MS'],
        level_2_requires='MS/MS spectral library match',
        ms1_only_prohibited_as_level1=True,
    ))


def gnps_fbmn():
    s = MSOmicsSVG('15-06-gnps-fbmn-molecular-network.svg',
                   'GNPS 特征分子网络（FBMN, Nothias 等 2020）：保留异构体与点亮暗物质簇',
                   'FBMN 把定量峰面积与精确保留时间融入网络保留同质量异构体独立节点，并用改进余弦相似度将已知锚点延伸注释未知代谢暗物质', 920)
    pair(s, 678,
         ('Classical MN 盲区 vs FBMN（Nothias 2020）飞跃', '注入精确 RT 与样本定量面积，终于把同分异构体拆成独立节点'),
         ('改进余弦（Modified Cosine）：已知节点点亮未知邻簇', '允许差一个 +14.02 Da 甲基或 +15.99 Da 羟基的碎片并线相连'))

    smart_card(s, 78, 266, 678, 286, SKY, 'FBMN 同源分子网络簇：锚定节点（Level 2）照亮未知化学邻居', (), BLUE)
    s.line(185, 422, 428, 360, BLUE, 2.5)
    s.line(185, 422, 428, 484, TEAL, 2.5)
    s.circle(185, 422, 16, TEAL, stroke=INK, sw=2)
    center(s, 185, 372, 'Level 2 锚点', 13, TEAL, 700)
    center(s, 185, 392, '已知母核 M', 12, INK)

    center(s, 295, 370, '+15.99 Da (+O)', 12, BLUE, 700)
    s.circle(428, 360, 15, GOLD_INK, stroke=INK, sw=2)
    center(s, 428, 326, '暗物质 1 (羟基衍生物)', 12, GOLD_INK, 700)

    center(s, 295, 486, '+14.02 Da (+CH2)', 12, TEAL, 700)
    s.circle(428, 484, 15, BLUE, stroke=INK, sw=2)
    center(s, 428, 522, '暗物质 2 (甲基同系物)', 12, BLUE, 700)

    s.circle(635, 422, 15, CORAL, stroke=INK, sw=2)
    center(s, 635, 382, '异构体 B', 12, CORAL, 700)
    center(s, 635, 456, '同质量不同 RT', 12, INK)

    smart_card(s, 78, 572, 678, 224, MINT, '为什么生物样里高达 80%–90% MS2 谱是“代谢暗物质”？',
               ('• 人类参考数据库主要收录市售药与常见基础代谢通路标准品；',
                '• 而肠道菌群共代谢物、植物次生修饰产物及外源环境暴露体（Exposome）',
                '  经过宿主羟基/硫酸酯/糖苷化二次修饰后几乎全不在库中，FBMN 顺藤摸瓜连簇！'), TEAL)

    smart_table(s, (842, 990, 1255, 1520), 270, 130,
                ('网络演进维度', '早期经典网络', '特征分子网络 FBMN (2020)'),
                [('输入特征来源', '仅读原始 MS2 文件粗暴聚并共识谱', 'MZmine/XCMS 解卷积定量表 + 代表 MS2'),
                 ('同分异构体 fate', '同质不同 RT 异构体被生生压成假单节点', '保留精确 RT 标签成为两独立可定量节点'),
                 ('节点定量呈现', '仅粗数触发 MS2 次数（近似半定量）', '直接用 MS1 精密峰面积画各组占比饼图')],
                color=TEAL, highlights=(0, 2), font_size=14)

    s.foot('Nothias et al., Nat Methods 2020 (GNPS Feature-Based Molecular Networking, FBMN).')
    return s.save(dict(
        fbmn_ref='Nothias et al., Nat Methods 2020',
        dark_matter_pct=[80, 90],
        modified_cosine_default=0.7,
        preserves_isomers_by_rt=True,
    ))


def sirius_canopus():
    s = MSOmicsSVG('15-06-sirius-csifingerid-canopus.svg',
                   'SIRIUS + CSI:FingerID + CANOPUS（Dührkop 团队）：无库条件下从头破解暗物质',
                   '孤立无已知邻居的全新未知特征先经 SIRIUS 构建裂解树锁分子式，由 CSI:FingerID 反查结构指纹库，最后靠 CANOPUS 无库预测精准化学类别', 920)
    pair(s, 678,
         ('全无参考库锚点也能分析？SIRIUS 计算三步铁三角', 'MS2 物理质量约束与深度学习跨界从化学全空间破译暗物质'),
         ('精准分子式 → 分子结构指纹 → CANOPUS 类别（Level 3）', '哪怕化合物在地球上从未登录 PubChem 仍能定出 ClassyFire 大类'))

    smart_table(s, (78, 235, 495, 756), 270, 130,
                ('SIRIUS 生态组件', '输入与核心算法逻辑', '解决痛点与 MSI 跃迁价值'),
                [('1. SIRIUS (2019)', 'MS1 精确质量 + 同位素 + MS2 裂解树联合极大似然', '<800 Da 范围高精度锁唯一分子式'),
                 ('2. CSI:FingerID (2015)', '核方法将裂解树转译千维结构指纹扫全库', '突破二级谱库太小，直搜亿级 PubChem'),
                 ('3. CANOPUS (2021)', '深度网络直连裂解树与 ClassyFire 化学分类', '无任何已知参考物下直出可靠 Level 3 类')],
                color=BLUE, highlights=(0, 1), font_size=14)

    smart_card(s, 842, 266, 678, 252, SKY, '为什么先拼“裂解树（Fragmentation Tree）”至关重要？',
               ('• 传统单点 MS1 查库面对 m/z 450 常吐出十几种原子差 0.5 mDa 的可能分子式；',
                '• SIRIUS 要求每一个实验测得的二级子离子都必须是母分子式的严格子集，',
                '  且相邻碎裂边（如 -H2O, -CH3, -C6H10O5）需符合已知化学键断键能量逻辑；',
                '• 把单点质量猜谜变成全局因果拓扑自洽约束，准确率跨级跃升！'), BLUE)

    smart_card(s, 842, 538, 678, 258, ROSE, '使用边界：高置信警示（COSMIC）与严谨定级汇报',
               ('• 当样本未知化合物极罕见时，CSI:FingerID 硬搜 PubChem 的第一名候选',
                '  仍有错配风险，需结合内置 COSMIC Confidence Score 严审得分阈值；',
                '• 若得分未稳或属于极冷门微生物结构，宁可退回使用 CANOPUS 报告高可信的',
                '  MSI Level 3 化学家族富集（如特定生物碱或甘油磷脂大类）而非硬编具体单名！'), CORAL)

    s.foot('Dührkop et al., PNAS 2015 (CSI:FingerID), Nat Methods 2019 (SIRIUS 4), Nat Biotechnol 2021 (CANOPUS).')
    return s.save(dict(
        sirius_ref='Dührkop et al., Nat Methods 2019',
        canopus_ref='Dührkop et al., Nat Biotechnol 2021',
        csi_fingerid_ref='Dührkop et al., PNAS 2015',
        canopus_output_msi_level=3,
    ))


FIGURES = [
    xcms_and_mzmine,
    esi_camera_adducts,
    pooled_qc_drift,
    msi_levels,
    gnps_fbmn,
    sirius_canopus,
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
