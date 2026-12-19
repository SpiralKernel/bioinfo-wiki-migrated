#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 11 Chapters 05–06."""

from argparse import ArgumentParser
from pathlib import Path
import sys

sys.dont_write_bytecode = True

from plot_biofm_g12 import BioFMSVG
from plot_spatial_g12 import audit, badge, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, center, pair,
)

OUT = ROOT / '11-生物基础模型与Transformer应用/assets'
WHITE = '#FFFFFF'


def esm3_multimodal():
    s = BioFMSVG('11-05-esm3-multimodal-protein-token-unification.svg',
                 '多模态蛋白生成跃迁：ESM3 序列、结构与功能三轨道统一 Token',
                 'Hayes 等 (Science 2025) 用 VQ-VAE 将三维骨架离散成词汇，打破先造骨架再填序列的两步割裂限制', 920)
    pair(s, 678,
         ('三轨道离散化统一表示（Sequence + Structure + Function）', '同进单个掩码生成式 Transformer 协同预测任意条件缺失轨道'),
         ('两步串联路线（RFdiffusion → ProteinMPNN）vs 统一推理', '从零跨越进化距离生成荧光蛋白 esmGFP 的实战流程边界'))

    tracks = [
        (268, SKY, BLUE, '轨道 1：序列（Sequence Tokens）', '20 种标准氨基酸残基字符；可直接固定核心活性催化残基，屏蔽其余自由生成。'),
        (408, MINT, TEAL, '轨道 2：离散 3D 结构（Structure VQ-VAE）', '借几何 VQ-VAE 把连续主链三维坐标压缩量化为离散骨架局域结构词汇。'),
        (548, SAND, GOLD_INK, '轨道 3：功能标签（Function Keywords）', '纳入 InterPro 结构域、GO 注释与配体结合词表，实现语义化直接控向生成。'),
    ]
    for top, fill, ink, title, txt in tracks:
        smart_card(s, 78, top, 678, 122, fill, title, (txt,), ink)
    smart_card(s, 78, 686, 678, 128, PALE, '统一掩码生成推理核心优势',
               ('单一 Transformer 同时注意任意给定序列片段、局部几何原子与功能提示，并行迭代补全全部缺失位。',), INK)

    smart_card(s, 842, 266, 678, 174, SKY, '传统级联 vs 原生统一大模型协同设计',
               ('• 经典串行（见专题八）：先用扩散模型画定硬骨架再进 ProteinMPNN 反推序列，前期几何定死难回调；',
                '• ESM3 联合推理：允许边推演活性中心微调边协同寻找全局匹配序列与功能。'), BLUE)
    smart_card(s, 842, 458, 678, 174, MINT, '突破序列同源暮光区：人工新型荧光蛋白 esmGFP',
               ('依托模拟跨 5 亿年演化分布，成功生成序列相似度远低于已知天然家族却稳定发光的新型功能分子。',), TEAL)
    smart_card(s, 842, 650, 678, 164, ROSE, '湿实验前必经质检守门人（不可跳过物理验证）',
               ('大模型吐出的高分序列仍然存在局部折叠张力与假口袋可能，必须配合独立折叠自洽 scRMSD < 2 Å 与 SPR/酶活实测！',), CORAL)

    s.foot('详见 Hayes et al., Science 2025 (387:850–858)；与专题八结构折叠/自由能流水线衔接互补。')
    return s.save(dict(
        model='ESM3', reference='Hayes et al., Science 2025',
        tracks=['sequence', 'structure_VQVAE', 'function'],
        example_generated_protein='esmGFP',
    ))


def molecular_smiles_selfies():
    s = BioFMSVG('11-05-molecular-lm-smiles-vs-selfies-and-dti.svg',
                 '化学语言模型与 DTI 交叉注意力：SMILES vs SELFIES 及骨架泄漏防线',
                 'SMILES 易因括号闭合出错变为废串；SELFIES 保证 100% 有效化学拓扑；DTI 严防骨架死背', 920)
    pair(s, 678,
         ('小分子一维化表示对比：SMILES 脆弱性 vs SELFIES 100% 有效', 'ChemBERTa 与 MolFormer 如何把千万化合物库编入 Transformer'),
         ('配体–靶点交叉注意力（DTI Cross-Attention）假高分陷阱', '随机划分仅靠配体骨架记忆就刷高 R²，须强制 Scaffold Split'))

    smart_table(s, (78, 224, 488, 756), 270, 58,
                ('字符串表示', '编码与合法性特点', '对生成式 Transformer 影响'),
                [('SMILES', 'DFS 图遍历配圆括号与环编号；脆！', '漏一个括号/环号即解码成无效化学废串'),
                 ('SELFIES', '基于形式状态机保证每步化合价守恒', '任意合法序列组合 100% 解码有效分子！'),
                 ('ChemBERTa / MolFormer', '在大规模 PubChem/ZINC 上做掩码预训练', '学习通用分子物化描述符及 ADMET 先验')],
                highlights=(1,), font_size=15)

    smart_card(s, 78, 514, 678, 146, ROSE, 'SMILES 常见崩坏示例：c1ccccc（缺闭合环号报错）',
               ('生成语言模型不得不损耗大量模型容量学习数字匹配文法而非真正构效关系；',
                '切换 SELFIES 后所有采样突变皆天然生成稳定闭合且符合价键规则的候选结构。'), CORAL)
    smart_card(s, 78, 676, 678, 138, MINT, '无监督物化预训练合理定位',
               ('溶解度、透膜性与早期成药毒性（ADMET）初筛适用特征迁移，仍需后续对接筛查特异性。',), TEAL)

    smart_card(s, 842, 266, 678, 184, ROSE, '高发假阳性：DTI Cross-Attention 跨蛋白–配体随机划分陷阱',
               ('若在同一化合物骨架的衍生族内随机分配训练/测试，模型根本不需要看蛋白靶点氨基酸序列，',
                '只需记住“带某个常见激酶骨架就高活性”，甚至把无关蛋白输进去照样打出超高亲和力！'), CORAL)
    smart_card(s, 842, 468, 678, 168, SKY, '防背诵测试标准：Bemis–Murcko 骨架切分 + 蛋白聚簇留出',
               ('真实评测必须同时检验：1. 测试小分子骨架未在训练见过；2. 测试靶点与训练集相似度 ≤ 30%；',
                '缺一不可，否则看似高的 AUROC 纯属药效团先验过拟合。'), BLUE)
    smart_card(s, 842, 654, 678, 160, SAND, '交叉注意力分数 ≠ 三维口袋真实结合姿态',
               ('文字注意力连接既不包含溶剂排斥、也不守恒范德华碰撞；必与专题八 PoseBusters 和 MD/FEP 校验联动！',), GOLD_INK)

    s.foot('SELFIES 见 Krenn et al., 2020；化学预训练模型必须与物理几何验证联合使用。')
    return s.save(dict(
        representations=dict(smiles_validity_guaranteed=False, selfies_validity_guaranteed=True, selfies_pct=100),
        chemical_lms=['ChemBERTa', 'MolFormer'],
        dti_required_splits=['Bemis-Murcko_scaffold_split', 'protein_30pct_cluster_split'],
    ))


def pathology_uni_conch_bleep():
    s = BioFMSVG('11-05-pathology-fm-uni-conch-and-bleep-spatial.svg',
                 '计算病理基础模型 UNI/CONCH 与 H&E 推演空间基因表达（BLEEP）边界',
                 '大规模自监督/图文对齐可从普通 H&E 图像还原宏观谱系与淋巴浸润，却无法替代真实分子原位测序', 920)
    pair(s, 678,
         ('全片病理图像基础模型双路径：UNI vs CONCH', 'DINOv2 纯视觉表征提取 vs CLIP 式病理图文跨模态对比对齐'),
         ('从常规 H&E 预测空间表达：HisToGene 与 BLEEP 能力极限', '为何肉眼组织形态存在客观分子光学不可辨极限'))

    smart_card(s, 78, 266, 678, 174, SKY, 'UNI（Chen 等, Nat Med 2024）：纯视觉 ViT 组织基础模型',
               ('基于数千万病理 WSI 切片图块自监督训练，将组织微细形态压缩为高泛化视觉向量，',
                '擅长多癌种亚型划分、有丝分裂与肿瘤间质比例自动分级。'), BLUE)
    smart_card(s, 78, 458, 678, 174, MINT, 'CONCH（Lu 等, Nat Med 2024）：病理图–文跨模态对齐模型',
               ('联合百万级成对组织图像与病理诊断文本进行对比学习对齐，',
                '解锁免标注零样本文本检索、切片区域自动化语义注释。'), TEAL)
    smart_card(s, 78, 650, 678, 164, PALE, '图像切块分块聚合工程前提',
               ('WSI 像素通常逾十万级，工程上统一借特定倍镜分块与患者级聚合作业，防跨病人染色深度干扰。',), INK)

    smart_card(s, 842, 266, 678, 174, SKY, 'HisToGene（ViT 直接回归）vs BLEEP（双塔对比检索）',
               ('• HisToGene：把局部和周围 Patch 喂入 Transformer 直接回归数千基因数值；',
                '• BLEEP（Xie 等, NeurIPS 2023）：将图像与基因映射同一空间，按相似度从参考集检索生成表达。'), BLUE)
    smart_card(s, 842, 458, 678, 174, MINT, '✅ 可靠预测域：强绑定形态学宏观谱系通路',
               ('上皮细胞密集度（EPCAM）、胶原纤维致密带（COL1A1）、大型 TLS 免疫细胞灶堆积与组织坏死缺氧区域。',), TEAL)
    smart_card(s, 842, 650, 678, 164, ROSE, '❌ 不可替代实测红线：光学不可见瞬时通路与精细亚态',
               ('H&E 图片物理上看不清特定磷酸化级联、短时干扰素诱导或单一耐药拷贝变化；',
                '绝不能仅凭纯模型推演结果直接下新靶点因果结论或代替患者级空间验证！'), CORAL)

    s.foot('Chen et al., Nat Med 2024 (UNI); Lu et al., Nat Med 2024 (CONCH); Xie et al., NeurIPS 2023 (BLEEP)。')
    return s.save(dict(
        pathology_fms=['UNI', 'CONCH'],
        he_to_spatial_models=['HisToGene', 'BLEEP'],
        optical_invisibility_limit=['instantaneous_signaling', 'phospho_states', 'fine_resistant_clones'],
    ))


def leakage_splits():
    s = BioFMSVG('11-06-data-leakage-mmseqs30-and-chr-holdout.svg',
                 '生物大模型防数据泄漏准则：全组学独立测试集划分铁律',
                 '进化同源序列与嵌套患者违背 i.i.d. 假设；随意切分 train/test 刷出的 0.99 高分全属考前泄题', 920)
    pair(s, 678,
         ('随机切分为什么在大模型评测中必然造假？（泄题机制）', '序列同源记忆、滑窗物理重叠与单供体批量特征偷看'),
         ('四大生命模态合规独立测试切分协议（Splitting Rules）', 'MMseqs2 ≤ 30%、整条染色体留出、化学骨架与患者隔离'))

    smart_card(s, 78, 266, 678, 174, ROSE, '泄题路径 1：蛋白家族同源拷贝混分（记忆折叠而非学物理）',
               ('一个蛋白家族有 40 个序列相似达 65% 的直系同源物；随机切分把 30 个分进训练集、10 个进测试集，',
                '模型只需查“家族背诵模板”即拿 98% 准确率——遇到全新孤儿家族时瞬间垮成随机猜！'), CORAL)
    smart_card(s, 78, 458, 678, 174, ROSE, '泄题路径 2：DNA 滑窗物理重叠 + 多细胞单病人散落',
               ('• 全基因组每隔 50 kb 切段随机分两边：测试段往往与训练段重叠几十 kb 或共享旁系同源复制基因；',
                '• 10 万细胞按单颗随机分进训练与测试：其实是在拿病人张三左心室细胞“考”病人张三右心室！'), CORAL)
    smart_card(s, 78, 650, 678, 164, SAND, '防伪第一关：预训练语料去污染（Pretraining Contamination）',
               ('声称“零样本泛化”之前，须排除目标公开测试集是否早已纳入开源权重 3,000 万库或 UniRef 预训练集！',), GOLD_INK)

    smart_table(s, (842, 1004, 1272, 1520), 270, 64,
                ('生物模态', '防泄漏硬性划分策略', '核心检查指标 / 工具参数'),
                [('蛋白质', '同源聚簇整族留出（Cluster Split）', 'MMseqs2 --min-seq-id 0.30 (≤30%)'),
                 ('基因组 DNA', '整条染色体留出 + 旁系基因排除', '固定 Chr8 / Chr21 留出完全盲测'),
                 ('小分子药物', '化学骨架/时序切分（Scaffold/Time）', 'Bemis–Murcko 骨架测试新母核外推'),
                 ('单细胞 / 病理', '按患者（Patient）与未见扰动留出', '严格隔绝患者切片与未知基因交叉污染')],
                color=TEAL, highlights=(0, 1, 3), font_size=15)

    smart_card(s, 842, 620, 678, 194, MINT, '合格论文基准展示规范',
               ('审稿标准清单：务必公开最终 test set 与 train set 最高序列相似度分布、测试染色体编号、',
                '测试骨架新颖性及独立患者人头数 n_patients；严禁在无切分检验汇报下直接宣传“模型 SOTA”。'), TEAL)

    s.foot('MMseqs2 见 Steinegger & Söding, Nat Biotechnol 2017；严格防泄漏是生物大模型评价第一生命线。')
    return s.save(dict(
        split_policies=dict(protein='MMseqs2_max_30pct_identity', dna='chromosome_holdout',
                            molecule='Bemis-Murcko_scaffold_split', single_cell='patient_and_unseen_perturbation_holdout'),
        mmseqs_threshold_pct=30,
    ))


def attention_not_explanation():
    s = BioFMSVG('11-06-attention-not-explanation-and-saliency.svg',
                 '模型可解释性边界：Attention ≠ 物理因果解释与正交归因路径',
                 'Jain & Wallace (2019) 证明注意力权重可对抗改写而不改输出；须联合综合梯度/ISM 诱变与实验复证', 920)
    pair(s, 678,
         ('为何不能直接把 Attention 权重当成增强子或结构相互作用？', '深层残差融合导致索引混杂；等价对抗注意力重构反证'),
         ('生物可解释性正规四步路径（从归因计算到湿实验坐实）', 'Integrated Gradients / ISM 饱和诱变 → TF-MoDISco → CRISPRi/DMS'))

    smart_card(s, 78, 266, 678, 184, ROSE, 'Jain & Wallace (NAACL 2019) 震撼核心反证',
               ('1. 注意力权重与真正决定输赢的梯度归因分数往往相关性极其微弱；',
                '2. 可以人工大幅改写、对抗重排注意力分配矩阵，而模型最终预测分类概率保持完全一致！',
                '说明某处高亮 Attention weight 并非产生结论的充分或唯一解释原因。'), CORAL)
    smart_card(s, 78, 468, 678, 166, SAND, '深层 Transformer 残差混合导致的“位置错觉”',
               ('到第 10 层时，位置 j 的向量早就靠着前 9 层吸收了周围数万 bp 的综合信息；',
                '高权重指向 j 可能只说明 j 是个信息池化汇总中继站（如 [CLS] 或 GC 热点），不代表 j 本身是结合位点！'), GOLD_INK)
    smart_card(s, 78, 652, 678, 162, PALE, '结构接触图额外边界',
               ('仅在专门受监督训练接触图的模型 Head 里可评估成对接触预测分，不可拿普通 MLM 注意力头滥充接触图。',), MUTED)

    steps_e = [
        (268, 124, SKY, BLUE, '1. 输入端特征敏感度归因（Integrated Gradients / DeepSHAP）',
         ('沿着基线输入到目标碱基直接求梯度积分，避免浅层饱和与中间隐藏层符号混淆。',)),
        (410, 124, MINT, TEAL, '2. 计算机饱和诱变（In silico Saturation Mutagenesis, ISM）',
         ('逐一将全窗每个碱基替换为另外 3 种字母并观测模型输出真正偏移 Δŷ，直测功能核心足迹。',)),
        (552, 120, SAND, GOLD_INK, '3. 序列模体汇总（TF-MoDISco）跨区域提炼顺式密码',
         ('在海量高频 ISM/梯度高亮序列片段中聚类重现的 6–20 bp 真实转录因子基序核对先验数据库。',)),
        (690, 124, ROSE, CORAL, '4. 最终物理/功能因果裁决（CRISPRi 敲除 / DMS / Hi-C）',
         ('一切计算机序列归因只是优先级假说生成器；最终机制成立与否永远以湿实验扰动为准！',)),
    ]
    for idx, (top, h, fill, ink, title, lines) in enumerate(steps_e):
        smart_card(s, 842, top, 678, h, fill, title, lines, ink)
        if idx < 3:
            s.line(1181, top + h + 3, 1181, steps_e[idx + 1][0] - 3, MUTED, 1.5, arrow=True)

    s.foot('Jain & Wallace, NAACL 2019 (pp. 3543–3556); 可解释归因工具链应聚焦输入灵敏度与实验反事实扰动。')
    return s.save(dict(
        paper='Jain & Wallace, NAACL 2019',
        title='Attention is not Explanation',
        recommended_attribution=['Integrated Gradients', 'In silico Saturation Mutagenesis', 'TF-MoDISco', 'CRISPRi_DMS'],
    ))


def calibration_active_learning():
    s = BioFMSVG('11-06-calibration-uncertainty-and-active-learning.svg',
                 '生物大模型工程闭环：不确定性校准（OOD）与主动学习湿实验迭代',
                 '单一神经网络面临未知分布极度过自信；依托集成方差与保形校准指导有限湿实验通量逐步迭代收敛', 920)
    pair(s, 678,
         ('为什么高置信黑盒分数会把稀缺湿实验送进死胡同？', 'OOD 外推过自信机制 vs 集成方差与保形预测校准'),
         ('LoRA + 主动学习（UCB / EI）高性价比湿实验闭环', '每次筛选 48–96 变体测定定量表型，驱动快速迭代收敛'))

    smart_card(s, 78, 266, 678, 174, ROSE, 'Softmax 陷阱：超出训练分布（OOD）的虚高自信幻觉',
               ('遇到从未见过的新奇突变多体组合、新病原菌种或未知化学支架时，单一神经网络往往算出',
                '99.8% 极致置信概率——越是陌生未知区，越不能只凭单次前向推理做高代价合成决策！'), CORAL)
    smart_card(s, 78, 458, 678, 184, MINT, '两类主流不确定性防线（Uncertainty Quantification）',
               ('1. 深度集成方差（Deep Ensemble）与 MC Dropout：观察多个随机初始化预测分歧度判断认知不确定；',
                '2. 保形预测（Conformal Prediction）：依托独立校准集在严格统计学无分布假设下给出含真值置信带宽。'), TEAL)
    smart_card(s, 78, 660, 678, 154, SKY, '域内开发（Exploitation）vs 未知探索（Exploration）平衡',
               ('使用 UCB（均值 + κ·标准差）或 EI（预期改进）兼顾极高预计活性与极高探索不确定性。',), BLUE)

    steps_al = [
        (268, 128, SKY, BLUE, 'Round 1：零样本 / 先验预筛选与不确定性分层挑候选',
         ('由校准大模型配合 UCB/EI 策略挑出跨序列多样性高的少量核心（如 48–96 变体）。',)),
        (414, 128, MINT, TEAL, 'Round 2：高通量湿实验精密测定定量表型（非仅定性）',
         ('经 DMS、nanoDSF 熔解温度、SPR 亲和力或 CRISPRi 报告测定，产出去噪精确连续数值回流。',)),
        (560, 128, SAND, GOLD_INK, 'Round 3：防泄漏 LoRA 低秩单卡微调（256× 压缩高效重校准）',
         ('冻主干微调 LoRA 适配器吸收本实验室真实实验数据偏差，实时重算校验集保形误差门槛。',)),
        (706, 108, PALE, INK, 'Round 4+：定向收敛与全库闭环衔接',
         ('连续几轮将命中率大幅拉升并降低不确定性，实现 AI 生成与专题八/十精准湿实验无缝联姻。',)),
    ]
    for idx, (top, h, fill, ink, title, lines) in enumerate(steps_al):
        smart_card(s, 842, top, 678, h, fill, title, lines, ink)
        if idx < 3:
            s.line(1181, top + h + 3, 1181, steps_al[idx + 1][0] - 4, MUTED, 1.5, arrow=True)

    s.foot('专题十一全流程闭环收官：始终以统计稳健性、物理边界与定量实验验证作为生命模型落地的唯一裁决标准。')
    return s.save(dict(
        calibration_methods=['Deep Ensemble', 'MC Dropout', 'Conformal Prediction'],
        acquisition_functions=['UCB', 'EI'],
        wet_lab_batch_example=[48, 96],
        fine_tuning='LoRA',
    ))


FIGURES = (
    esm3_multimodal,
    molecular_smiles_selfies,
    pathology_uni_conch_bleep,
    leakage_splits,
    attention_not_explanation,
    calibration_active_learning,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='biofm-g56-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
