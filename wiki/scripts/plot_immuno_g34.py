#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 19 Chapters 03–04."""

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

OUT = ROOT / '19-免疫信息学与适应性免疫组库/assets'


class ImmunoSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def changeo_shm():
    s = ImmunoSVG('19-03-changeo-immcantation-shm-lineage.svg',
                  'Immcantation / Change-O（Gupta 2015）：B 细胞 SHM 超突变动态谷底聚类家系树',
                  'SHM 让同一 B 细胞祖先后代积累点突变而无法死卡 100% 一致；Change-O 经 TIgGER 除个体 SNP 后抓最近邻汉明距离双峰谷底 <0.1–0.2 划出同源系谱', 920)
    pair(s, 678,
         ('为什么 B 细胞抗体组库不能像 TCR 死卡 100% 完全一致？', '生发中心 AID 酶疯狂引入 SHM，子代与母细胞天然相差几个氨基酸！'),
         ('Immcantation / Change-O：自适应谷底阈值与亲和选择', '抓同 V/J 与等长结合处，沿双峰谷底收拢家系再用 BASELINe 检验 CDR 选择'))

    smart_card(s, 78, 266, 678, 286, SKY, 'SHazaM 最近邻归一化汉明距离典型“双峰分布”与谷底切割线', (), BLUE)
    xp, yp = axes(s, 178, 350, 250, 116, [0, 0.15, 0.3, 0.5], [0, 50, 100], 0.55, 115, '最近邻归一化汉明距离', 'BCR 分布密度', xmin=0)
    bimodal = [(0.02, 72), (0.06, 56), (0.11, 14), (0.15, 8), (0.20, 24), (0.30, 88), (0.40, 62), (0.50, 12)]
    s.poly([(xp(x), yp(y)) for x, y in bimodal], BLUE, 3)
    s.line(xp(0.15), yp(0), xp(0.15), yp(105), CORAL, 2.2, dash='5 4')
    key(s, 465, 382, '左峰 (<0.15): 同宗 SHM 后代', BLUE)
    key(s, 465, 418, '右峰: 不同祖宗无关克隆', MUTED)

    smart_card(s, 78, 572, 678, 224, MINT, 'Immcantation 全家族工具链（Gupta et al., Bioinformatics 2015）',
               ('1. TIgGER：先排除个体独有新种系 IGHV 等位多态（防止把自身 SNP 错当 SHM！）；',
                '2. Change-O (DefineClones)：锁定相同 V、J 与完全等长 junction，在自动寻找的',
                '   双峰谷底处切开克隆（Clonal Lineage）；',
                '3. IgPhyML / Dowser & BASELINe：构系统树量化 CDR 正向选择 vs FWR 守恒负选择！'), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, '亲和力成熟树上常见生物误区：FWR vs CDR 突变分布',
               ('• 如果随机测序错或无关杂音占主导，突变会在 CDR 与架构支撑区 FWR 均等瞎分布；',
                '• 只有发生真正在生发中心经历呈递洗礼（Affinity Maturation）的家族，其暴露的',
                '  CDR1/2 区域才呈现出显著富集的非同义取代（Replacement），而维持立体折叠骨架',
                '  的 FWR 保持高度稳定保守！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, 'IgM → IgG / IgA 类别转换重链恒定区跟踪',
               ('• 在同一个 B 细胞谱系进化枝内部往往可见：靠近根部早期分支仍是未转换的 IGHM / IGHD，',
                '  随着树枝向右延伸累积更多 SHM 突变后逐步发生类别转换为高精度 IGHG1 / IGHA1！'), MUTED)

    s.foot('Gupta et al., Bioinformatics 2015 (Change-O / Immcantation); TIgGER + SHazaM bimodal valley threshold.')
    return s.save(dict(
        changeo_ref='Gupta et al., Bioinformatics 2015',
        valley_distance_cutoff=[0.1, 0.2],
        framework='Immcantation',
    ))


def dandelion_doublets():
    s = ImmunoSVG('19-03-dandelion-scvdj-doublet-filter.svg',
                  '单细胞 scVDJ 去噪与整合：Dandelion（Suo 2024）过滤双胞与构建特征空间',
                  '10x scVDJ 常含双胞造成的 2 IGH + 2 IGK 畸形配对；Dandelion（Suo, Nat Biotechnol 2024）严谨剔除双链并编码 V(D)J 特征空间追踪淋巴发育', 920)
    pair(s, 678,
         ('液滴单细胞致命污染：2 重链 + 2 轻链畸形多配体', '两颗不同 B 细胞混包成 Doublet，必须严查等位排斥规律清洗'),
         ('Dandelion（Suo 2024）：把离散序列升维成 V(D)J 发育图', '接入 Scanpy 空间实现基因表达 + 免疫受体联合成轨迹流'))

    smart_card(s, 78, 266, 678, 286, ROSE, 'scVDJ-seq 细胞链组合合格清洗铁律（BCR 与 TCR 等位排斥区别）', (), CORAL)
    for y0, fill, col, title, desc in [
        (330, MINT, TEAL, '合格单配对 (1 重 + 1 轻 / 1α + 1β)', '标准最纯正单细胞，完整留存所有定量分析'),
        (398, SKY, BLUE, '可宽容特例 (约 10–30% T 细胞含双 TRA)', '正常等位排斥允许部分双 α 链仅单功能蛋白；可按需保留'),
        (466, ROSE, CORAL, '必杀淘汰畸形 (2 IGH 或 >1 全套配对双联)', '99% 系两个不同细胞掉进同一液滴的 Doublet 污染，必须踢除！'),
    ]:
        s.rect(108, y0, 618, 52, fill, r=7, stroke=col, stroke_width=2)
        s.text(124, y0 + 23, title, 12, col, weight=700)
        s.text(124, y0 + 43, desc, 11, INK)

    smart_card(s, 78, 572, 678, 224, SKY, 'Dandelion（Suo et al., Nat Biotechnol 2024）核心工程突破',
               ('• 全面对接 scverse / Scanpy：联合 IgBLAST + Change-O 严格重新审查每个 contig；',
                '• 首创将全受体基因用法、V(D)J 组合与连接特征编码投射成连续邻近图空间',
                '  （V(D)J Feature Space），与 GEX 单细胞转录流无缝对齐描绘发育渐变轨迹！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '为什么不要盲目全盘相信 Cell Ranger 默认输出过滤？',
               ('• Cell Ranger 默认仅基于 UMI 总阈值就轻易保留高表达双胞或含非生产性片段的条码；',
                '• 经过 Dandelion 精审后的纯化集，能在胸腺 T 细胞 DN → DP → SP 发育阶段精准区分',
                '  αβ vs γδ T 细胞分支，消除跨越成熟节点的杂乱伪跳跃边！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '孤儿链（Orphan Chain）与无受体空位点处理',
               ('• 仅检测到单一 TRB 而漏检 TRA（dropout）或单链 IGL 的条码，仍可用于粗糙跟踪单链',
                '  克隆扩增，但在声明“跨组织相同配对克隆型（Paired Clonotype Sharing）”时应剔除！'), MUTED)

    s.foot('Suo et al., Nat Biotechnol 2024 (Dandelion single-cell V(D)J feature space & multi-chain QC).')
    return s.save(dict(
        dandelion_ref='Suo et al., Nat Biotechnol 2024',
        dual_tra_allowed_pct=[10, 30],
        doublet_signature='2 IGH / >1 full pairs',
    ))


def screpertoire_trajectory():
    s = ImmunoSVG('19-03-screpertoire-clonal-trajectory.svg',
                  '单细胞组库联合分析：scRepertoire 克隆扩增叠加转录衰竭态轨迹',
                  'Borcherding 等开发的 scRepertoire 将配对 VDJ 克隆频次与 Seurat/Scanpy 转录表型整合，量化克隆跨组织迁移 STARTRAC 与耗竭表型转化', 920)
    pair(s, 678,
         ('转录单细胞 UMAP + 克隆扩增尺度叠加（Super-expanded）', '精准指认肿瘤内部扩增最凶的效应 vs 耗竭 T 细胞究竟共享谁的 CDR3'),
         ('STARTRAC 跨组织迁移与状态转换指数评估', '用外周血、癌旁与肿瘤配对 scVDJ 直接证明扩增克隆外周溯源'))

    smart_card(s, 78, 266, 678, 286, SKY, '单细胞克隆扩增与 T 细胞耗竭态关联（Hyperexpanded 克隆归宿）', (), BLUE)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2, 3], [0, 50, 100], 3.3, 112, '克隆扩增尺寸分级 (Clone Size)', '肿瘤内耗竭细胞占比 %', xmin=0)
    for x0, val, fill, lbl in [(0.55, 12, TEAL, 'Single (1)'), (1.30, 28, BLUE, 'Medium (5–20)'), (2.05, 58, GOLD_INK, 'Large (20–100)'), (2.80, 76, CORAL, 'Hyper (>100!)')]:
        bx = xp(x0) - 24
        by = yp(val)
        s.rect(bx, by, 48, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, MINT, 'scRepertoire（Borcherding 等）核心连接工具栈',
               ('• 一键读入 10x / TRUST4 / AIRR 重排清单 combineTCR / combineBCR 与 Seurat 合并；',
                '• 输出克隆重叠度矩阵（Morisita / Jaccard 重叠系数）、分群克隆大小气泡占比与',
                '  STARTRAC 指数（Quantifying Expansion, Migration, State Transition）！'), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, '常见多组织配对溯源洞见（Blood → Adjacent → Tumor）',
               ('• 肿瘤原位测到某高扩增 CD8+ 衰竭克隆的同时，在外周血或淋巴结里发现一模一样的',
                '  相同配对 TCR 却处于高度活跃记忆效应态（Precursor Exhausted / Tpex）；',
                '• 这直接证明“免疫检查点抑制剂（PD-1）响应”主要靠不断从外周招募新鲜克隆入场替代！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, '小样本陷阱：避免拿未归一的绝对克隆计数跨样本硬画折线',
               ('• 当样本 1 仅测通 800 个有效 VDJ 细胞而样本 2 测通了 8,000 个细胞时，直接',
                '  比“Large 克隆占多少个”必遭采样深度碾压，必按相同比率分区或标准化百分比汇报！'), MUTED)

    s.foot('Borcherding et al., F1000Res 2020 (scRepertoire); Zhang et al., Nature 2018 (STARTRAC metrics).')
    return s.save(dict(
        screpertoire_tool='scRepertoire',
        overlap_metrics=['Morisita', 'Jaccard'],
        startrac_dimensions=['Expansion', 'Migration', 'Transition'],
    ))


def netmhcpan_ba_vs_el():
    s = ImmunoSVG('19-04-netmhcpan41-ba-vs-el-architecture.svg',
                  'NetMHCpan-4.1（Reynisson 2020）：融合质谱自然洗脱配体 EL 完胜老纯 BA 模型',
                  '体外亲和力 BA 忽略细胞内蛋白酶体切割与 TAP 转运壁垒；NetMHCpan-4.1 用 NNAlign_MA 对多等位质谱天然洗脱 EL 数据反卷积显著降低新抗原假阳', 920)
    pair(s, 678,
         ('老派纯 BA 体外亲和力打分：忽视活体细胞内部关卡', '试管里粘得再死，过不了蛋白酶体切割或 TAP 泵也上不去细胞膜！'),
         ('NetMHCpan-4.1（NAR 2020）：质谱天然洗脱 EL 联合预测', 'NNAlign_MA 反卷积活细胞真实膜递呈肽，精准涵盖天然全加工链路'))

    smart_card(s, 78, 266, 678, 286, SKY, '活体抗原递呈生理闯关链（只有 EL 数据完整隐式学透全链条！）', (), BLUE)
    for idx, (x0, w, fill, col, t1, t2) in enumerate([
        (104, 134, PALE, MUTED, '1. 蛋白酶体', '切出 8–14 mer'),
        (264, 134, SAND, GOLD_INK, '2. TAP 转运', '送入内质网腔'),
        (424, 134, SKY, BLUE, '3. MHC 锚定', '竞争进结合槽'),
        (584, 140, MINT, TEAL, '4. 膜表面 EL', '真呈给 T 细胞!'),
    ]):
        s.rect(x0, 354, w, 68, fill, r=8, stroke=col, stroke_width=2)
        center(s, x0 + w / 2, 384, t1, 12, col, 700)
        center(s, x0 + w / 2, 406, t2, 11, INK)
        if idx < 3:
            s.line(x0 + w + 2, 388, x0 + w + 24, 388, col, 2.2, arrow=True)
    s.text(104, 466, '• BA 仅模拟第 3 步体外试管结合；EL 直接拿高灵敏 MS 免疫肽组学洗脱第 4 步活膜真配体！', 12, INK, weight=700)
    s.text(104, 504, '• 配套 NetMHCIIpan-4.0 同步拓展至 MHC Class II（CD4+ 辅助 T 细胞 15-mer 核心识别）！', 13, BLUE)

    smart_card(s, 78, 572, 678, 224, MINT, 'NNAlign_MA（Multi-Allelic）破局多等位质谱反卷积难题',
               ('• 从真实肿瘤/细胞系免疫共沉淀洗脱出数万条肽段时，细胞膜同时带着 6 个不同',
                '  HLA Class I 分子，原本谁也分不清某条洗脱肽具体是由哪个 HLA 呈递上去的；',
                '• NNAlign_MA 用伪标签自迭代将混样肽精确归回各自专属 HLA 锚定口袋！'), TEAL)

    smart_card(s, 842, 266, 678, 252, ROSE, '新抗原临床验证联盟实证：EL 得分大幅砍掉单纯 BA 假阳性',
               ('• 许多由旧纯 BA 算法打分 < 200 nM 高挂榜首的新抗原候选，实际在肿瘤膜',
                '  免疫肽组上完全检测不到（因内质网 ERAAP 酶切毁或缺乏末端正确切割信号）；',
                '• 切换为 NetMHCpan-4.1 EL 模型后，真能诱发 CD8+ 杀伤流式阳性率成倍抬升！'), CORAL)

    smart_card(s, 842, 538, 678, 258, PALE, '肽长度范围设置建议（免疫信息学实战默认）',
               ('• MHC Class I（HLA-A/B/C）：核心主流 9-mer 占多数，通常全扫 8–11 mer（或 8–14 mer）；',
                '• MHC Class II（HLA-DR/DQ/DP）：沟槽两端开放，主流滑动切分 15-mer（核心 9-mer 锚）。'), MUTED)

    s.foot('Reynisson et al., Nucleic Acids Res 2020 (NetMHCpan-4.1 & NetMHCIIpan-4.0; EL + BA NNAlign_MA).')
    return s.save(dict(
        netmhcpan_ref='Reynisson et al., Nucleic Acids Res 2020',
        data_types=['BA (Binding Affinity)', 'EL (Eluted Ligand)'],
        algorithm='NNAlign_MA',
        class1_lengths=[8, 11],
    ))


def percentile_rank_bias():
    s = ImmunoSVG('19-04-percentile-rank-vs-ic50-bias.svg',
                  '为什么看 EL %Rank（0.5% / 2.0%）远比死卡绝对 IC50 < 500 nM 更公平？',
                  '不同 HLA 等位基线亲和分布完全不对称：强粘性 HLA-A*02:01 易刷低 IC50 而挑剔 HLA-B*27:05 高真抗原常超 500 nM；用背景归一 EL %Rank ≤0.5%/2.0% 拉平', 920)
    pair(s, 678,
         ('绝对 IC50 < 500 nM 偏斜陷阱：等位基因天然尺度不等', '强粘性 HLA 疯狂垄断假阳榜单，挑剔位点顶级真抗原全部漏光'),
         ('EL Percentile Rank 百分比秩：按自身背景池公平拉齐', 'Strong Binder ≤ 0.5%，Weak Binder ≤ 2.0% 跨全人 HLA 可比！'))

    smart_card(s, 78, 266, 678, 286, ROSE, '同一水平真实呈递能力在不同 HLA 等位上测出的原始 IC50 悬殊对比', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0, 500, 1000], 2.5, 1150, 'HLA 等位背景差异示例', '原始 IC50 (nM)', xmin=0)
    s.line(xp(0), yp(500), xp(2.5), yp(500), GOLD_INK, 2, dash='5 4')
    for x0, val, fill, lbl in [(0.7, 180, BLUE, 'HLA-A*02:01 真弱也180nM'), (1.7, 820, CORAL, '挑剔HLA真强也820nM(漏!)')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, 'Percentile Rank（%Rank）是如何彻底消除跨 HLA 尺度偏差的？',
               ('• 对每一个特定 HLA 等位（如 A*02:01 vs B*27:05），预先用几十万条人类',
                '  随机天然肽算好该等位专属的原始得分背景分布；',
                '• 计算你当前待测新抗原肽落在这套专属池里的前百分之几（如排 Top 0.3% 即为',
                '  %Rank = 0.3%），真正实现病人携带的全部 6 个 Class I 等位公平同台竞技！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '国际新抗原工程通用门槛定义（NetMHCpan 官方基准）',
               ('• Strong Binder（强呈递核心候选池）：EL %Rank ≤ 0.5%；',
                '• Weak Binder（次级补充候选池）：0.5% < EL %Rank ≤ 2.0%；',
                '• 淘汰线：EL %Rank > 2.0% 通常难以有效滞留表面激活初始 T 细胞；',
                '  (Class II NetMHCIIpan 对应强弱阈值通常设为 ≤ 1.0% 与 ≤ 5.0%！)'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '结合稳定性（NetMHCstabpan）：光结合不够，还要停留得够久！',
               ('• 即使初始结合力尚可，但若复合物在细胞膜表面半衰期仅有 10 分钟就散架脱落，',
                '  游走的初始 T 细胞依然来不及完成突触识别激活——通常要求呈递复合物表面',
                '  滞留半衰期 t_1/2 尽量 > 1–2 小时方可激发强效 CD8+ 免疫杀伤！'), MUTED)

    s.foot('NetMHCpan-4.1 standard thresholds: Strong Binder EL %Rank <= 0.5%, Weak Binder <= 2.0%.')
    return s.save(dict(
        strong_binder_rank_pct=0.5,
        weak_binder_rank_pct=2.0,
        legacy_ic50_cutoff_nm=500,
    ))


def dai_anchors():
    s = ImmunoSVG('19-04-dai-mutant-vs-wildtype-anchors.svg',
                  '新抗原排序修正：DAI 差亲和指数与 Anchor vs TCR 暴露位点的中枢耐受博弈',
                  '若对应野生型正常肽本来就以高亲和呈递，胸腺中枢耐受早把可识别该表面的 T 细胞清零；须选高 DAI（Anchor 新获结合）或中央朝向 TCR 突变位点', 920)
    pair(s, 678,
         ('隐藏的假阳性陷阱：Wild-type 也极强结合触发中枢耐受', '若突变在锚底而暴露面与正常一模一样，胸腺早就把相应 T 细胞清光了'),
         ('两类真正能唤醒高效 T 细胞的优势新抗原结构', '① 高 DAI 锚定突变（WT 不结合→MT 强结合）；② 中央朝向 TCR 突变'))

    smart_card(s, 78, 266, 678, 286, MINT, '九肽在 MHC 槽沟里的物理分工图：Anchor（P2/P9）vs TCR 接触区（P4–P8）', (), TEAL)
    for k in range(9):
        pos = k + 1
        is_anc = pos in (2, 9)
        is_tcr = pos in (4, 5, 6, 7)
        x0 = 104 + k * 68
        fill = SAND if is_anc else (SKY if is_tcr else PALE)
        col = GOLD_INK if is_anc else (BLUE if is_tcr else MUTED)
        s.rect(x0, 354, 58, 52, fill, r=6, stroke=col, stroke_width=2)
        center(s, x0 + 29, 385, f'P{pos}', 13, col, 700)
    s.text(104, 444, '• P2 / P9 (沙色 Anchor)：扎进 HLA 口袋决定能不能挂上去；若突变使 WT→MT 暴涨即高 DAI！', 12, GOLD_INK, weight=700)
    s.text(104, 482, '• P4–P7 (蓝色 TCR 朝向面)：直接外凸贴合 T 细胞受体！哪怕 WT 也能结合，换颗全新侧链照样能唤醒', 12, BLUE, weight=700)
    s.text(104, 514, '  极高特异性无中枢耐受的强效识别（注意防表面高度类似自身心肌蛋白引发交叉自免反应）！', 12, INK)

    smart_card(s, 78, 572, 678, 224, ROSE, '为什么高亲和突变也会零响应？（P2 锚定位点已有 WT 强粘）',
               ('• 设想某突变把 P2 从亮氨酸 L 换成同是强锚定氨基酸的蛋氨酸 M：MT %Rank = 0.2%，',
                '  看起来满分！然而一查 WT 原来自己就是 %Rank = 0.25%——整个中心 exposed P4–P8',
                '  和正常人胸腺每天展示的自身肽一模一样，识别该表位的 T 细胞在发育期已全被清空！'), CORAL)

    smart_card(s, 842, 266, 678, 252, SKY, '差亲和指数（DAI, Differential Agretopicity Index）数学定义',
               ('• 典型计算：DAI = Rank(Wild-Type) / Rank(Mutant) 或得分差 Score_MT − Score_WT；',
                '• 理想高 DAI 典范：WT %Rank > 10%（正常组织表面毫无展示，零中枢耐受风险）→',
                '  一经肿瘤点突变变成 P2/P9 强锚定序列后 MT %Rank 陡降至 ≤ 0.5%（DAI > 20×）！',
                '• 注：若突变发生于朝向 TCR 中心 P4–P8 位，就算 DAI ≈ 1 仍可极具免疫原性！'), BLUE)

    smart_card(s, 842, 538, 678, 258, PALE, '进阶免疫原性预测修正打分生态',
               ('• Prime / MixMHCpred 2.2 / TESLA 规则均明确对 P4–P8 侧链疏水/芳香大基团改变',
                '  额外加权；且对整段移码（Frameshift）产生的高异源新链直接跨越传统耐受制约。'), MUTED)

    s.foot('Duan et al., J Exp Med 2014 (DAI); Wells et al., Cell 2020 (TESLA neoantigen immunogenicity parameters).')
    return s.save(dict(
        anchor_positions=[2, 9],
        tcr_facing_positions=[4, 5, 6, 7],
        dai_metric='WT vs MT affinity/rank differential',
    ))


FIGURES = [
    changeo_shm,
    dandelion_doublets,
    screpertoire_trajectory,
    netmhcpan_ba_vs_el,
    percentile_rank_bias,
    dai_anchors,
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
