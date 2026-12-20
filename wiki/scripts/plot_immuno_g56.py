#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 19 Chapters 05–06."""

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


def gliph2_clustering():
    s = ImmunoSVG('19-05-gliph2-local-global-clustering.svg',
                  'GLIPH2（Huang, Nat Biotechnol 2020）：百万级 TCR 特异性聚簇与 HLA 限制推断',
                  'GLIPH2 从海量 TCRβ 中挖掘超越幼稚背景库期望的 3–4 aa 局部收敛模体及整体相似集群，并在无已知抗原表位下结合人群基因型推断受控 HLA', 920)
    pair(s, 678,
         ('为何“公共精确撞字（Public Exact Clone）”极其罕见？', '抓同一抗原的 TCR 只须在帕拉托普接触点共享 3–4 aa 模体'),
         ('GLIPH2（Nat Biotechnol 2020）三大聚簇与反推武器', '百万级极速计算 + Fisher 幼稚背景校验 + 患者 HLA 统计共现归因'))

    smart_card(s, 78, 266, 678, 252, SKY, 'GLIPH2 双路径聚簇策略（针对海量 TCRβ 受体）',
               ('1. 局部模体（Local Motifs）：在 CDR3β 中央接触区穷举连续 2–4 aa（经典 3–4 mer）',
                '   短模体，借助庞大未受刺激幼稚 T 细胞库算 Fisher 精确富集检验，剔除平庸高频杂段；',
                '2. 全局相似（Global Similarity）：同长且仅差 1–2 个保守氨基酸替换+相同 V 基因聚合；',
                '3. 从初代 GLIPH 的几万级算力直接跃升至百万级大队列无缝极速聚簇！'), BLUE)

    smart_card(s, 78, 538, 678, 258, MINT, '不需要提前知道抗原长啥样：HLA 共现统计学自动“追凶”',
               ('• 如果某个由共同模体聚出来的 35 名病人体内特异性集群中，高达 90% 的宿主',
                '  都携带同一条 HLA-DRB1*15:01 或 HLA-B*57:01 等位（显著超出全队列该等位频率）；',
                '• GLIPH2 直接把“HLA 限制性富集得分”打到该集群上，引导实验室直接锁定对应分子筛抗原！'), TEAL)

    smart_card(s, 842, 266, 678, 286, SAND, '真实抗原响应集群核心示例：不同个体 CDR3 在中央共享相同热模体', (), GOLD_INK)
    for y0, pre, mot, suf, pat in [
        (332, 'CASS ', 'L G G N', ' TEAFF', '患者1 (HLA-A*02:01)'),
        (398, 'CASS ', 'L G G E', ' QPQHF', '患者2 (HLA-A*02:01)'),
        (464, 'CASR ', 'L G G N', ' YGYTF', '患者3 (HLA-A*02:01)'),
    ]:
        s.rect(874, y0, 118, 42, PALE, r=5, stroke=MUTED, stroke_width=1.2)
        center(s, 933, y0 + 26, pre, 12, INK)
        s.rect(998, y0, 122, 42, ROSE, r=5, stroke=CORAL, stroke_width=2)
        center(s, 1059, y0 + 26, mot, 13, CORAL, 700)
        s.rect(1126, y0, 118, 42, PALE, r=5, stroke=MUTED, stroke_width=1.2)
        center(s, 1185, y0 + 26, suf, 12, INK)
        s.text(1262, y0 + 26, pat, 12, BLUE, weight=700)

    smart_card(s, 842, 572, 678, 224, PALE, '使用防坑：千万注意必须选定匹配物种与测序链的参考背景库',
               ('• 拿人类外周血幼稚参考背景去做小鼠胸腺或极偏斜单克隆富集样，会出现模体基线',
                '  误判；同时应配合 Clonal Expansion 单样本多拷贝扩增分数权重交叉剔除噪音！'), MUTED)

    s.foot('Huang et al., Nat Biotechnol 2020 (GLIPH2: million-scale TCR clustering & HLA restriction scoring).')
    return s.save(dict(
        gliph2_ref='Huang et al., Nat Biotechnol 2020',
        motif_lengths_aa=[3, 4],
        scale_tcr='million-scale',
    ))


def tcrdist_metaclonotype():
    s = ImmunoSVG('19-05-tcrdist-cdr123-metaclonotype.svg',
                  'TCRdist 与 tcrdist3（Dash 2017 / Mayer-Blackwell 2021）：CDR1/2/3 结构度量',
                  'TCRdist 对接触表位 CDR3 赋 3× 权重并联合接触 MHC 的 CDR1/2/2.5 计算 BLOSUM 结构几何度量，建立可跨队列搜寻的 Meta-clonotypes', 920)
    pair(s, 678,
         ('超越只盯着单条 CDR3β：纳入完整结合界三环四区', 'CDR1 与 CDR2 决定受体怎么斜靠着 MHC 螺旋停泊，CDR3 加 3× 权'),
         ('tcrdist3 元克隆型（Meta-clonotypes）跨队列复用', '卡死理论背景假阳性率 < 10⁻⁵ 定义高特异几何邻域簇与正则模体'))

    smart_card(s, 78, 266, 678, 286, SKY, 'TCRdist 全立体对接界面环权重模型（配对 α+β 或单 β 链）', (), BLUE)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2, 3], [0, 2, 4], 3.3, 4.4, 'TCR 互补决定结合环', '距离度量相对权重 (×)', xmin=0)
    for x0, val, fill, lbl in [(0.6, 1.0, TEAL, 'CDR1 (接触MHC: 1×)'), (1.6, 1.0, TEAL, 'CDR2 / 2.5 (1×)'), (2.6, 3.0, CORAL, 'CDR3 核心直触表位: 3×!')]:
        bx = xp(x0) - 28
        by = yp(val)
        s.rect(bx, by, 56, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 78, 572, 678, 224, MINT, '为什么纳入 CDR1 / CDR2 (即完整 V 基因立体形状) 能稳压误报？',
               ('• 如果只凭短短 3–4 aa CDR3 模体去查，来自完全无关 V 基因家族、整个骨架倾角',
                '  方向全错开的无关 T 细胞常巧合撞上相同短串；加入 CDR1/2 权重直接锁死物理构象！'), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, 'Meta-clonotypes（元克隆型）：如何在未知新病人库里精准搜寻？',
               ('1. 在已知刺激富集（如 MIRA / Tetramer 分选）队列里运行 tcrdist3 层次聚类；',
                '2. 针对每个簇中心（Centroid TCR）基于百万级合成随机 V(D)J 背景库校准专属半径；',
                '3. 只取背景偶遇假阳性率严控 < 10⁻⁵（极窄高纯半径 + 正则表达式约束）形成特征指纹，',
                '   瞬间就能跨越大队列盲测患者过往疫苗记忆或感染强响应！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, 'GLIPH2 vs tcrdist3 互补配合实战选型',
               ('• 当仅持有大批低深单 β 链且完全盲态探索时用 GLIPH2 快速撒网找显著热点模体与 HLA；',
                '• 当已有 10x 配对 α+β 单细胞或需要极严格特异性标准追随跨病程变化时选 tcrdist3！'), MUTED)

    s.foot('Dash et al., Nature 2017 (TCRdist); Mayer-Blackwell et al., eLife 2021 (tcrdist3 Meta-clonotypes).')
    return s.save(dict(
        cdr3_weight=3,
        cdr1_cdr2_weight=1,
        background_fpr_threshold=1e-5,
        tools=['TCRdist', 'tcrdist3'],
    ))


def unseen_epitope_wall():
    s = ImmunoSVG('19-05-tcr-pmhc-unseen-epitope-wall.svg',
                  'TCR–pMHC 深度学习最大陷阱：随机划分虚高 0.95 vs 未见新表位外推墙 ~0.55',
                  'VDJdb/IEDB 超 90% 数据挤在几十条熟脸病毒表位；按随机行切分刷出 AUC 0.95 属数据记忆泄漏，在 Unseen-Epitope Hard Split 下坠落至 ~0.50–0.62', 920)
    pair(s, 678,
         ('虚幻的顶刊数字：随机拆分（Random Split）AUC 0.95', '同款熟脸流感/CMV 多肽同时躺进训练与测试集，AI 靠死记硬背刷高分'),
         ('冷酷的真外推测评：Unseen-Epitope Split 跌穿 0.55', '面对从未入库的新肿瘤突变肽时，纯序列大模型几近盲猜掷硬币！'))

    smart_card(s, 78, 266, 678, 286, ROSE, '独立基准评测实证（Grazioli 2022）：分裂策略直接撕碎模型幻觉', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0.4, 0.75, 1.1], 2.5, 1.2, '数据集切分严苛度比较', '预测 AUC', xmin=0, ymin=0.4)
    s.line(xp(0), yp(0.5), xp(2.5), yp(0.5), MUTED, 1.8, dash='5 4')
    for x0, val, fill, lbl in [(0.7, 0.92, GOLD_INK, 'Random Split: 0.92–0.95 (泄漏!)'), (1.7, 0.56, CORAL, 'Unseen-Epitope: 0.50–0.62')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0.4) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, '数据偏差元凶：已知正样本库极端长尾集中（~90% 堆在熟脸病毒）',
               ('• VDJdb / IEDB / McPAS 里压倒性样本全围绕 GILGFVFTL (流感)、NLVPMVATV (CMV)',
                '  等不足百条超常见肽收集；AI 模型只需靠记住特定“高频 TCR-序列指纹匹配',
                '  已知几条老熟人肽段”，根本不需要真正学懂三维静电互补交互规则！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '为什么肿瘤新抗原领域今天绝不可盲信黑盒 Sequence-to-Binding 打分？',
               ('• 病人自身新肿瘤突变肽几乎 **100% 属于全宇宙从未登过库的 Unseen Epitope**！',
                '• 拿随机划分训练出来的打分模型去给病人筛选最该配对扩增哪条 TCR 细胞回输，',
                '  无异于闭着眼睛掷骰子——必须严格要求结构物理解析或真实多聚体功能验证！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '现阶段最诚实稳妥的实战路径',
               ('• 若研究对象恰好是上述少数熟脸病毒/共同体抗原：利用 tcrdist3 / GLIPH2 与已验证库高度可靠；',
                '• 若攻关全新癌症肿瘤抗原配对 TCR：切勿省钱纯靠 AI 筛选，必做单细胞抗原多聚体',
                '  dCODE Dextramer / 荧光分选 + 共培养 IFN-γ ELISpot 验证（或结合 AF3 立体结构精修）！'), MUTED)

    s.foot('Grazioli et al., Brief Bioinform 2022; Weber et al. (Unseen-epitope split exposes TCR-pMHC leakage).')
    return s.save(dict(
        benchmark_ref='Grazioli et al., Brief Bioinform 2022',
        random_split_auc=[0.92, 0.95],
        unseen_epitope_auc=[0.50, 0.62],
        well_known_bias_pct=90,
    ))


def neoantigen_5gate():
    s = ImmunoSVG('19-06-neoantigen-5gate-funnel.svg',
                  '个性化肿瘤新抗原疫苗五重临床漏斗（pVACseq / TESLA 过滤准则）',
                  'DNA 体细胞变定相 → RNA-seq 突变链确有转录 → 4位 HLA 配 LOHHLA 确认留存 → NetMHCpan EL ≤0.5% + DAI → 主克隆 CCF ≥0.8 与自体耐受过滤', 920)
    pair(s, 678,
         ('从 300 个 DNA 外显子突变里筛出 10–20 个真有效疫苗靶点', '层层硬卡漏斗剔除未转录、顺式未定相、HLA 被删与亚克隆逃逸伪靶'),
         ('不可缺少的核心协同流：DNA WES + Normal DNA + 肿瘤 RNA', '单靠纯 DNA 外显子跑新抗原设计有 70%–90% 都属于打出去无效的空包弹'))

    smart_card(s, 78, 266, 678, 286, SKY, '临床级五道严密筛选漏斗（300 DNA 突变 → 10–20 高保真候选）', (), BLUE)
    for k, (w, fill, col, txt) in enumerate([
        (626, PALE, MUTED, 'G1: 体细胞 SNV/移码/融合 + 顺式邻近种系单倍型 CIS-Phasing (~300)'),
        (580, ROSE, CORAL, 'G2: 同病人 RNA-seq 确认基因 TPM≥1–5 且突变等位链真表达 (~100)'),
        (540, SAND, GOLD_INK, 'G3: OptiType/HLA-HD 4-digit + LOHHLA 验证对应等位未丢失 (~70)'),
        (506, SKY, BLUE, 'G4: NetMHCpan-4.1 EL %Rank ≤0.5–2.0% + DAI/TCR 暴露核验 (~25)'),
        (482, MINT, TEAL, 'G5: 主克隆 CCF ≥0.8–1.0 + 正常人蛋白 BLASTP 去自免交叉 (~12 终选)'),
    ]):
        x0 = 417 - w / 2
        y0 = 326 + k * 44
        s.rect(x0, y0, w, 36, fill, r=6, stroke=col, stroke_width=2)
        center(s, 417, y0 + 23, txt, 11, col if fill != PALE else INK, 700)

    smart_card(s, 842, 266, 678, 252, ROSE, '为什么必须强制做“顺式邻近种系 SNP 定相（CIS-Phasing）”？',
               ('• 如果病人新抗原所在的外显子 8-mer 窗口内刚好顺带带着一个先天遗传的',
                '  良性生殖系 SNP（例如野生型本来是 Val 而病人体内是 Met），常规按参考拼出的',
                '  多肽连突变加错了，造出的疫苗长成“参考背景+突变”，与病人真实肿瘤相差 1 颗',
                '  氨基酸！用 WhatsHap / pVACseq phasing 把同物理分子单倍型真实拼实！'), CORAL)

    smart_card(s, 842, 538, 678, 258, MINT, '为什么移码插入缺失（Frameshift Indels）常碾压单点替换？',
               ('• 单核苷酸替换仅仅改掉 1 个氨基酸，全链有 8 个位置与自身正常蛋白高度雷同；',
                '• 移码 Indel 从断点开始彻底打乱后续密码子阅读框，生出一段长达几十个氨基酸的',
                '  全陌生“外星序列”，同时造出多个能同时结合多个自身 HLA 的超强无中枢耐受新肽！'), TEAL)

    s.foot('TESLA Consortium (Wells et al., Cell 2020) & Hundal et al. (pVACseq / pVACtools) clinical pipeline.')
    return s.save(dict(
        gates=5,
        cis_phasing_required=True,
        final_candidates_typical=[10, 20],
    ))


def unexpressed_dna_trap():
    s = ImmunoSVG('19-06-unexpressed-dna-mutation-trap.svg',
                  '新抗原头号假阳性来源：DNA 存在突变但肿瘤 RNA-seq 根本未转录突变等位链',
                  '单查 DNA WES 漏过两类空包弹：基因整条沉默 TPM≈0，或基因虽高表达但突变链被单侧沉默/NMD降解，必须核查 RNA BAM 确切支持读段数', 920)
    pair(s, 678,
         ('DNA WES 表面风光：300 个体细胞高分突变全上榜', '其实超半数落在当前癌种压根不开放表达的沉睡组织基因上！'),
         ('隐藏更深单边陷阱：基因总 TPM=20 却只有野生链转录', '携带突变体那条链受 NMD 降解或表观沉默，表面零呈现该突变肽'))

    smart_card(s, 78, 266, 678, 286, ROSE, '三类转录状态对决：为何光卡“基因总体 TPM ≥ 1”还不够安全？', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0, 15, 30], 2.5, 35, '三类候选体细胞突变样本比较', 'RNA 突变链支持数', xmin=0)
    for x0, val, fill, lbl in [(0.55, 0, MUTED, '静默基因 TPM=0: 0条'), (1.30, 0, CORAL, 'NMD/单边沉默 TPM=20: 0条!'), (2.05, 24, TEAL, '真正转录真靶: 24条')]:
        bx = xp(x0) - 26
        by = yp(val)
        s.rect(bx, by, 52, max(yp(0) - by, 4), fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, '生信硬过滤双条件（TESLA 联盟验证决定性特征）',
               ('1. 基因整体表达量门槛：肿瘤 RNA-seq 需达到 TPM ≥ 1–5（保障有原料合成底物）；',
                '2. 等位基因突变链直击检验：使用 bam-readcount 直接检查同病人肿瘤 RNA BAM',
                '   在该突变精确坐标处确实存在携带该突变的读段（RNA VAF > 0 且 Alt Reads ≥ 2–3）！'), BLUE)

    smart_card(s, 842, 266, 678, 252, SAND, '无义介导的 mRNA 降解（NMD）双刃剑陷阱',
               ('• 前述极为高产的新抗原来源——移码突变（Frameshift Indel）——常常同时在下游',
                '  不到几十碱基处制造了一个提前终止密码子（PTC）；',
                '• 细胞 RNA 质检警卫（NMD 机制，距离末外显子接头上游 > 50–55 nt 处触发）会在',
                '  翻译前瞬间把这条突变链全部绞碎销毁！唯有靠 RNA BAM 亲眼看见它幸存才算数！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, MINT, '幸存逃脱 NMD 的移码突变为何是临床神级目标？',
               ('• 一旦PTC 刚好落在末外显子之内或紧邻末接头 < 50 nt（免疫 NMD 降解逃逸区）',
                '  从而通过了 RNA BAM Alt Reads 校验，该新抗原极高概率呈爆发性表达！'), TEAL)

    s.foot('Litchfield et al. / TESLA Consortium (RNA-seq VAF & mutant read count confirmation prevents phantom neoantigens).')
    return s.save(dict(
        min_tpm_range=[1, 5],
        min_rna_alt_reads=[2, 3],
        nmd_rule_nt=50,
    ))


def clonal_ccf_priority():
    s = ImmunoSVG('19-06-clonal-ccf-lohhla-priority.svg',
                  '新抗原终极优先矩阵：主克隆 CCF ≥ 0.8 + HLA 留存 + 自体交叉排雷',
                  '针对仅占 15% 亚克隆的新抗原疫苗必遭其余 85% 细胞逃逸复发；须选全纯度校正主克隆 CCF ≈ 1.0、对应 HLA 未被 LOH 丢弃并经自体蛋白相似清筛', 920)
    pair(s, 678,
         ('亚克隆分支靶点致命教训 vs 主干克隆 CCF ≥ 0.8 统治力', '只杀死携带亚克隆突变的 15% 癌细胞，剩余 85% 肿瘤立马疯长复发'),
         ('终极安全出厂闸门：全正常蛋白 BLASTP 过滤防心肌神经交叉毒', '避免杀伤性 T 细胞认出仅差 1 颗类似氨基酸的心脏/中枢正常肽'))

    smart_card(s, 78, 266, 678, 286, MINT, '主克隆 vs 亚克隆疫苗临床结局对比（肿瘤演化树上的 CCF 分数）', (), TEAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0, 50, 100], 2.5, 115, '靶向候选抗原克隆性归属', '癌细胞覆盖占比 CCF %', xmin=0)
    for x0, val, fill, lbl in [(0.7, 96, TEAL, '主干 Clonal (CCF≈1.0)'), (1.7, 15, CORAL, '分支 Subclonal (15% 必复发)')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, '什么是癌症细胞分数（CCF, Cancer Cell Fraction）？',
               ('• 直接看裸测 DNA VAF = 0.25 极易受混入大量正常成纤维细胞（纯度仅 40%）误导！',
                '• 利用肿瘤纯度 Purity 与局部绝对拷贝数（如 ASCAT / PURPLE）还原每枚突变',
                '  真实存在于多少百分比肿瘤细胞体内：CCF ≥ 0.8–1.0 方列为主干 Clonal 靶点！'), BLUE)

    smart_card(s, 842, 266, 678, 252, ROSE, '历史血泪教训：自体交叉反应毒性过滤（Cross-reactivity Filter）',
               ('• 曾有靶向 MAGE-A3 的强效工程 TCR 临床试验竟迅速击毙患者——只因该合成肽在',
                '  核心 TCR 接触面向位置竟与人类健康心肌肌联蛋白（Titin）一个天然九肽极其相似！',
                '• 筛选流水线末尾必须执行全正常人类蛋白组同源扫描（BLASTP + 关键位置 4–8 aa',
                '  精确比对），淘汰任何跟重要生命脏器（心、脑、肺高表达正常蛋白）高度近亲者！'), CORAL)

    smart_card(s, 842, 538, 678, 258, SAND, '个性化 mRNA / 多肽疫苗组合构建（25–30 aa 长肽串联策略）',
               ('• 实际临床常一并包裹 10–20 个覆盖多主克隆、多不同未丢失 HLA（兼顾 Class I + II',
                '  抗原递呈以激发 CD4 辅助协同效应）的 25–30 mer 长肽形成复合鸡尾酒疫苗，全面封死单靶点逃逸！'), GOLD_INK)

    s.foot('McGranahan et al., Science 2016 (Clonal neoantigens CCF ~ 1.0); Linette et al., Blood 2013 (Titin cross-reactivity).')
    return s.save(dict(
        clonal_ccf_cutoff=[0.8, 1.0],
        subclonal_example_pct=15,
        vaccine_peptide_length_aa=[25, 30],
    ))


FIGURES = [
    gliph2_clustering,
    tcrdist_metaclonotype,
    unseen_epitope_wall,
    neoantigen_5gate,
    unexpressed_dna_trap,
    clonal_ccf_priority,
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
