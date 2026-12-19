#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 10 Chapters 05–06."""

from argparse import ArgumentParser
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_spatial_g12 import SVG, audit, badge, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, axes, center, pair,
)

OUT = ROOT / '10-空间组学与单细胞多模态整合/assets'
WHITE = '#FFFFFF'


def spatial_ccc_commot():
    s = SVG('10-05-spatial-ccc-commot-and-cellchatv2.svg',
            '空间细胞通讯推断：COMMOT 最优传输竞争与 CellChat v2 距离截断',
            '脱离空间坐标会产生隔空伪连线；旁分泌需显式距离截断（dis_thr），膜接触须调小 contact.range', 920)
    pair(s, 678,
         ('非空间假阳性 vs COMMOT 非平衡最优传输', 'dis_thr = 50 µm：保留 20 µm 真实邻居，彻底切断 120 µm 远隔配对'),
         ('CellChat v2 距离参数体系与物理接触切换陷阱', 'interaction.range=250 µm vs contact.range (10 vs 100 µm)'))

    smart_card(s, 78, 266, 678, 232, SKY, '物理截断算例：dis_thr = 50 µm（核对 spatial 微米单位）', (), BLUE)
    badge(s, 175, 404, 72, 34, BLUE, '发送 L', WHITE, 15)
    badge(s, 355, 404, 76, 34, TEAL, '接收 R1', WHITE, 15)
    s.line(215, 404, 311, 404, TEAL, 3.0, arrow=True)
    center(s, 263, 374, '20 µm ≤ 50 (保留)', 15, TEAL, 700)

    badge(s, 645, 404, 62, 34, CORAL, '接收 R2', WHITE, 14)
    s.line(397, 404, 608, 404, CORAL, 2.5, dash='6 5')
    center(s, 502, 374, '120 µm > 50 (∞截断清零)', 15, CORAL, 700)
    s.text(102, 474, '注：若跑非空间 CellChat/CellPhoneDB，相隔数毫米的细胞簇仍会连线！', 15, CORAL, weight=700)

    smart_card(s, 78, 518, 678, 146, MINT, 'COMMOT（Cang 等, Nat Methods 2023）集体制约竞争',
               ('• 单个细胞分泌配体总量有上限，多通路/多受体共同争夺有限通量；',
                '• 异源多聚体受体采用 heteromeric_rule = "min"，由最稀缺亚基限流。'), TEAL)
    smart_card(s, 78, 682, 678, 132, ROSE, '与细胞分割溢漏联动复核',
               ('紧邻肿瘤与 T 细胞报出高膜接触互作时，必先核实是否扩核分割渗漏了彼此 mRNA。',), CORAL)

    smart_table(s, (842, 1086, 1254, 1520), 270, 56,
                ('CellChat v2 源码参数', '默认 / 常见设置', '生物学物理意义'),
                [('interaction.range', '250 µm', '分泌型配体扩散上限半径'),
                 ('scale.distance', '0.01', '距离核平滑缩放因子'),
                 ('k.min', '10', '允许评估通讯的最少点对数'),
                 ('contact.dependent = T', '10 vs 100 µm', '原位单细胞~10µm；Visium~100µm')],
                color=BLUE, highlights=(3,), font_size=15)
    smart_card(s, 842, 564, 678, 126, SAND, '接触依赖（Juxtacrine / Notch）的分辨率歧义',
               ('在 100 µm 点距 Visium 上设 contact.range=100 仅反映相邻多细胞孔共现，',
                '切勿标榜为单细胞物理膜接触！'), GOLD_INK)
    smart_card(s, 842, 706, 678, 108, PALE, '即使跑非空间 CellPhoneDB',
               ('也必须传 microenvs_file_path 锁死解剖隔室，阻断跨隔室空想连线。',), MUTED)

    s.foot('参考 COMMOT (Nat Methods 2023) 与 CellChat v2 (Jin et al., Nat Protoc 2025)。')
    s.model(dict(
        commot=dict(dis_thr_um=50, example_edges=[dict(dist_um=20, kept=True), dict(dist_um=120, blocked=True)],
                    heteromeric_rule='min', formulation='collective unbalanced optimal transport'),
        cellchat_v2=dict(interaction_range_um=250, scale_distance=0.01, k_min=10,
                         contact_range_single_cell_um=10, contact_range_visium_um=100),
    ))
    return s.save()


def misty_attribution():
    s = SVG('10-05-misty-multiview-spatial-attribution.svg',
            'MISTy 多视野空间特征拆分与方差归因解析（gain.R²）',
            '对比单纯细胞内预测（R²=0.30）与加入近邻/远距微环境后（R²=0.45，+15 个百分点），辨析共线性限制', 920)
    pair(s, 678,
         ('MISTy 三层空间视野结构与岭回归元模型', 'intraview（胞内）+ juxtaview（接触）+ paraview（高斯衰减 l）'),
         ('R² 增益算例（0.30 → 0.45）与两大因果警告', '方差贡献分担具有强共线性互换性，且不等价于配体因果证明'))

    views = [
        (268, SKY, BLUE, 'intraview（细胞内部表达基线）', '仅凭本细胞其他基因预测目标标志基因表达量。'),
        (394, MINT, TEAL, 'juxtaview（近邻物理接触视野）', '汇总紧密相邻阈值 neighbor.thr 内的邻居基因信号。'),
        (520, SAND, GOLD_INK, 'paraview（百微米远距扩散视野）', '按高斯权重 exp(−d²/l²) 聚合周边区域旁分泌上下文。'),
    ]
    for top, fill, ink, title, txt in views:
        smart_card(s, 78, top, 678, 106, fill, title, (txt,), ink)
    s.line(417, 630, 417, 666, MUTED, 2.0, arrow=True)
    smart_card(s, 78, 674, 678, 140, PALE, '各视图独立预测器 → Ridge 岭回归元模型融合',
               ('先用随机森林在交叉验证下独立拟合，再以岭回归综合相对重要性；',
                '若邻近呈大尺度渐变，岭惩罚会在 juxta 与 para 间共线性摊分系数。'), INK)

    smart_card(s, 842, 266, 678, 272, MINT, '空间微环境方差解释提升（gain.R² = +0.15 / +15 百分点）', (), TEAL)
    xp, yp = axes(s, 952, 358, 450, 124, (), [0, 0.3, 0.6], 3, 0.65,
                  '', 'R²', xmin=0)
    s.rect(xp(0.8) - 46, yp(0.30), 92, yp(0) - yp(0.30), BLUE, r=5)
    center(s, xp(0.8), yp(0.14), 'R² = 0.30', 16, WHITE, 700)
    center(s, xp(0.8), yp(0) + 23, '仅 intraview', 15, INK, 700)

    s.rect(xp(2.2) - 46, yp(0.45), 92, yp(0) - yp(0.45), TEAL, r=5)
    s.rect(xp(2.2) - 46, yp(0.45), 92, yp(0.30) - yp(0.45), GOLD, r=5)
    center(s, xp(2.2), yp(0.45) - 9, '0.45 (+0.15)', 17, TEAL, 700)
    center(s, xp(2.2), yp(0) + 23, '联合三视野', 15, INK, 700)

    smart_card(s, 842, 556, 678, 124, ROSE, '警告 1：高空间共线性导致 juxta / para 归属权重可互换',
               ('若近层与远层同处于大渐变带，拟合权值无法把效应严密贴签二分！',), CORAL)
    smart_card(s, 842, 696, 678, 118, ROSE, '警告 2：方差解释增量 ≠ 配受体物理因果机制',
               ('paraview 高贡献仅示空间上下文条件预测力，或源自缺氧诱因与细胞聚堆。',), CORAL)

    s.foot('MISTy 方法见 Tanevski et al., Genome Biol 2022；须跨样本评估 gain.R² 稳健性并对 neighbor.thr/l 做灵敏度切换。')
    s.model(dict(
        views=['intraview', 'juxtaview', 'paraview'],
        meta_model='ridge regression over view-specific predictions',
        example_r2=dict(intraview_only=0.30, full_multiview=0.45, gain_r2=0.15, gain_pct_points=15),
        caveats=['collinearity between juxta and para', 'predictive variance gain is not causal proof'],
    ))
    return s.save()


def nichecompass_tls():
    s = SVG('10-05-tissue-niches-nichecompass-and-tls.svg',
            '细胞微生态（Tissue Niche）界定：NicheCompass 基因程序图模型',
            '结合已知配受体先验字典与空间图自编码重构，把多切片映射至跨患者一致可解释微生态空间', 920)
    pair(s, 678,
         ('NicheCompass（Birk 等, Nat Genet 2025）基因程序编码', '先验掩码引导可解释程序（GP）+ 自由 de novo 维度'),
         ('微生态识别应用（TLS / 排斥边界）与独立验证防线', '跨独立患者留出集泛化性与多邻域尺度灵敏度必检'))

    smart_card(s, 78, 266, 678, 154, SKY, '1. 空间图构建与先验基因程序挂载',
               ('add_gps_from_gp_dict_to_adata() 绑定先验发送源/接收靶基因程序，',
                '为黑盒图神经网络隐空间维度植入明确可解释通路命名。'), BLUE)
    s.line(417, 424, 417, 456, MUTED, 2.0, arrow=True)
    smart_card(s, 78, 462, 678, 168, MINT, '2. 图注意力汇聚与边特征协同解码重建',
               ('• 编码器沿 spatial_connectivities 吸收中心细胞与生态邻居特征；',
                '• 双解码器同步重建表达及邻接边上的配受体交互，自然穿透切片批次。'), TEAL)
    smart_card(s, 78, 648, 678, 166, SAND, '区别于传统“邻域聚类”核心价值',
               ('不仅识别“生态域聚簇”，而且定量拆解是 CXCL13 还是 TGFB 程序主导。',), GOLD_INK)

    niches = [
        (268, MINT, TEAL, '成熟三级淋巴结构（TLS Niche）',
         ('CXCL13+ Tfh + 滤泡树突 + 生发中心 B 细胞程序富集，关联免疫治疗应答。',)),
        (398, ROSE, CORAL, '免疫排斥纤维壁垒边界（Immune-Excluded Margin）',
         ('POSTN / FAP 基质肌成纤维与 TGFβ 程序包围瘤巢外缘，将 CD8+ T 挡在外侧。',)),
        (528, SKY, BLUE, '免疫原性浸润核心（Inflamed Tumor Core）',
         ('干扰素刺激基因 ISG 与 CXCR3+ 效应 T 细胞程序广泛渗入瘤床与癌细胞贴合。',)),
    ]
    for top, fill, ink, title, txt in niches:
        smart_card(s, 842, top, 678, 114, fill, title, txt, ink)

    smart_card(s, 842, 660, 678, 154, PALE, '微生态真实性三维审核底线（防伪造生态名称）',
               ('① 跨患者留出验证：未见过独立病人须可投射复现； ② 多尺度 k=10–30 稳定性；',
                '③ 状态重编程验证：证明 Niche 内目标细胞比外部同类发生特异转录重编程。'), INK)

    s.foot('NicheCompass 模型见 Birk et al., Nat Genet 2025；任何新生“生态型”均须报告在独立验证患者的重现率。')
    s.model(dict(
        model='NicheCompass',
        reference='Birk et al., Nat Genet 2025 (10.1038/s41588-025-02120-6)',
        programs=['prior_gene_programs', 'de_novo_gene_programs'],
        representative_niches=['TLS', 'Immune-excluded barrier', 'Inflamed core'],
        validation_pillars=['cross-patient holdout reproducibility', 'multi-scale k robustness',
                            'within-cell-type transcriptional reprogramming'],
    ))
    return s.save()


def spatial_proteomics():
    s = SVG('10-06-spatial-proteomics-codex-and-imc.svg',
            '空间多重蛋白成像：CODEX 循环荧光 vs IMC 同位素溢漏补偿',
            'CODEX 提防轮间漂移与自发荧光；IMC 线性通道补偿 y = x S 严禁在 asinh 变换之后实施', 920)
    pair(s, 678,
         ('PhenoCycler / CODEX 多轮荧光循环成像', '10× / 20× / 40× 分别对应约 1.0 / 0.5 / 0.25 µm/px'),
         ('IMC 激光烧蚀质谱（~1 µm）与同位素溢漏补偿定律', '严格区分通道质谱溢漏（compCytof nnls）与细胞空间边界溢漏'))

    smart_table(s, (78, 260, 444, 756), 270, 56,
                ('CODEX 物镜倍率', '名义像素分辨率', '工程实用权衡'),
                [('10× 低倍全片', '1.0 µm / px', '极快初筛；紧贴淋巴边界分辨弱'),
                 ('20× 标准倍率', '0.5 µm / px', '兼顾分型精度与扫描通量（主力）'),
                 ('40× 高清细节', '0.25 µm / px', '亚细胞定位最优，扫描耗时暴增')],
                highlights=(1,), font_size=15)
    smart_card(s, 78, 514, 678, 154, SAND, 'CODEX 100+ 靶标扩展前提与三大荧光伪影',
               ('百重以上扩展严格取决于条码正交库与组织反复清洗耐久度；',
                '伪影：轮间热洗机械配准漂移、空白自发荧光干扰、洗脱残留鬼影。'), GOLD_INK)
    smart_card(s, 78, 686, 678, 128, PALE, 'CODEX 必采空白对照（Blank Cycles）',
               ('全流程需含空白循环采样，逐像素扣减胶原/红细胞广谱自发荧光基线。',), MUTED)

    smart_card(s, 842, 266, 678, 180, SKY, 'IMC（Giesen 等, 2014）：~1 µm 激光烧蚀 + TOF 金属信号',
               ('无自发荧光与漂移，但存在金属同位素纯度不均、±1 Da 峰拖尾与 +16 Da 氧化物；',
                '用单金属对照矩阵 S 拟合线性关系：y_obs = x_true · S。'), BLUE)
    smart_card(s, 842, 464, 678, 174, ROSE, 'IMC 铁律 1：CATALYST::compCytof(method="nnls") 时机不可逆！',
               ('非负最小二乘线性反演前提是信号保持线性叠加！',
                '必在未做双曲正弦 asinh(x/5) 或 log 变换前的原生态线性原始计数运行，先变换再补偿将全错！'), CORAL)
    smart_card(s, 842, 656, 678, 158, MINT, 'IMC 铁律 2：通道溢漏 ≠ 细胞膜几何边界溢漏',
               ('compCytof 只修复同像素内 155/156 等质量频道间的质谱串扰；',
                '相邻细胞贴紧渗入的分割污染无法靠矩阵消除，须回溯第 02 篇调整细胞掩膜。'), TEAL)

    s.foot('CODEX 见 Goltsev et al., Cell 2018；IMC 线性溢漏矩阵框架见 Chevrier et al., Cell Syst 2018 (CATALYST)。')
    s.model(dict(
        codex=dict(pixel_size_um_by_obj={'10x': 1.0, '20x': 0.5, '40x': 0.25},
                   hundred_plus_conditional_on='barcode compatibility and tissue durability'),
        imc=dict(ablation_resolution_um=1.0, model='y_obs = x_true * S',
                 catalyst_fn='compCytof(sce, sm, method="nnls")',
                 must_apply_before_asinh=True,
                 distinct_from_spatial_cell_boundary_bleedover=True),
    ))
    return s.save()


def spatial_metabolomics():
    s = SVG('10-06-spatial-metabolomics-maldi-and-spacem.svg',
            '空间质谱成像（MALDI-MSI / SpaceM）与离子抑制、注释分级边界',
            '光栅扫描步距不同于有效烧蚀足迹；TIC 归一不能修复盐基质离子抑制；一级精确质量无法分清同分异构体', 920)
    pair(s, 678,
         ('MALDI / DESI-MSI（20–50 µm）与 SpaceM 物理尺度', 'Cardinal v3 读取配对 .imzML + .ibd 执行谱处理'),
         ('离子抑制假象警示与 MSI 1–4 级化学注释置信上限', 'METASPACE 10% FDR 仍受一级质量分辨率固有盲区约束'))

    smart_card(s, 78, 266, 678, 172, SKY, '物理步距（Raster Pitch）vs 真实探针足迹直径',
               ('常规教学组织 MALDI 处于 20–50 µm；汇报须同时写清光栅行进步长与真实光斑大小；',
                '当光斑直径大于步长时，相邻像素存在过采样叠加与激光边缘干扰（Tillner 2017）。'), BLUE)
    smart_card(s, 78, 456, 678, 174, MINT, 'SpaceM 单细胞关联（Rappez 等, Nat Methods 2021）',
               ('把荧光细胞分割轮廓套准到 MALDI 激光烧蚀坑印上实现细胞尺度映射；',
                '跨越两颗以上紧贴细胞的像素仍为混合质谱，不可整像素全额划给单颗细胞！'), TEAL)
    smart_card(s, 78, 648, 678, 166, PALE, 'Cardinal v3 工程序列（Nat Methods 2023）',
               ('须确保 sample.imzML 与二进制 sample.ibd 同目录配对读取（readMSIData），',
                '接续归一化、peakPick、peakAlign 与空间收缩质心分区。'), INK)

    smart_card(s, 842, 266, 678, 184, ROSE, '盐度与基质引发“离子抑制（Ion Suppression）”假上调陷阱',
               ('肿瘤坏死带盐分浓集或基质喷涂不匀压低电离率；在丢失磷脂高信号区用 TIC 归一化，',
                '分母剧减会人为虚高残留峰，制造假上调！须依赖同位素内标喷涂排查。'), CORAL)

    smart_table(s, (842, 998, 1252, 1520), 466, 44,
                ('MSI 注释等级', '典型定性化学依据', '空间质谱发布科学上限'),
                [('Level 1（确证）', '标准品原位 MS/MS+LC-MS', '可明确唯一化合物归属'),
                 ('Level 2（推定）', '高分辨 m/z + 同位素+库图', '推定注释（异构体常混）'),
                 ('Level 3（同类）', '精确质量与分子式匹配', '一级无解（如亮/异亮氨酸）'),
                 ('Level 4（未知）', '未匹配已知库的 m/z 峰', '仅报信号特征，禁臆断名称')],
                color=TEAL, highlights=(0,), font_size=15)
    smart_card(s, 842, 702, 678, 112, SAND, 'METASPACE 诱饵 FDR（如 10%）不等于 Level 1',
               ('仅靠一级谱即使过 10% FDR，同分异构体依然无法仅凭单一 m/z 分辨！',), GOLD_INK)

    s.foot('遵循 MSI 标准（Sumner 2007）；Cardinal v3、SpaceM 与 METASPACE 均须配合质控校准区排查喷涂与电离偏差。')
    s.model(dict(
        maldi_teaching_range_um=[20, 50],
        cardinal_paired_files=['.imzML', '.ibd'],
        spacem_overlap_caveat='multi-cell ablation pixels remain mixtures',
        ion_suppression_not_removed_by_tic=True,
        msi_levels=[1, 2, 3, 4],
        metaspace_example_fdr=0.10,
    ))
    return s.save()


def spatialdata_cohort():
    s = SVG('10-06-spatialdata-zarr-and-cohort-design.svg',
            'SpatialData (OME-NGFF Zarr) 多模态容器与患者级临床统计防线',
            'SpatialData 借仿射变换统一图像/点/掩膜/表坐标；队列假设检验的独立样本数永远看患者人数而非万级 Spot', 920)
    pair(s, 678,
         ('SpatialData（Marconato 等, Nat Methods 2025）容器底座', 'Zarr / OME-NGFF 承载五大异构元素与跨尺度坐标转换'),
         ('临床转化终极护栏：严防 Spot 与切片级伪重复！', '6 名患者 × 2 张切片 × 1,000 Spot = 12,000 观测，真实 n 仅等于 6'))

    smart_table(s, (78, 198, 464, 756), 266, 48,
                ('Zarr 容器槽位', '承载的多模态物理实体', '工程配准防错核查要点'),
                [('images', 'H&E WSI / CODEX 金字塔', '查 (c, y, x) 轴序与金字塔尺度'),
                 ('labels', 'Cellpose/Baysor 整数细胞掩码', '整型 ID 与 table.obs 一一映射'),
                 ('points', 'Xenium/MERSCOPE 单分子点', '核查空间坐标单位与转换方向'),
                 ('shapes', 'Visium 圆点或分区多边形', '对齐圆形半径与原点坐标系'),
                 ('tables', 'AnnData 基因/蛋白/代谢矩阵', '经 region_key 与 instance_key 挂载')],
                color=BLUE, highlights=(0, 2, 4), font_size=15)
    smart_card(s, 78, 570, 678, 244, MINT, '显式全局对齐检查（SpatialData Transformations）',
               ('• get_transformation(elem, to_coordinate_system="global") 查缩放或仿射矩阵；',
                '• transform_to_coordinate_system("global")：切忌默认原点重合，',
                '  图像数组轴 (y, x) 与坐标散点 (x, y) 颠倒是跨模态配准翻转最常见隐形 Bug。'), TEAL)

    smart_card(s, 842, 266, 678, 174, SKY, '临床队列嵌套结构真实数字对照',
               ('队列：6 位独立患者（例如 3 例有效 vs 3 例耐药）× 每人 2 张切片 × 每片 1,000 Spot',
                '表面矩阵行数 = 6 × 2 × 1,000 = 12,000 个 Spot 观测！'), BLUE)

    smart_card(s, 842, 462, 330, 178, ROSE, '错把 n=12,000 当独立样本',
               ('• 错拿 Spot-level 跑统计或随机划分 CV；',
                '• 同人高相关刷出 p=10⁻⁵⁰、幻觉 AUC=0.98，上线测试即崩！'), CORAL, title_size=19, body_size=15)
    smart_card(s, 1190, 462, 330, 178, MINT, '合规：n=6 患者级独立口径',
               ('• 按 Patient_ID 分组划分交叉验证（严防泄漏）；',
                '• 聚合患者×微生态 Pseudobulk 或建嵌套随机效应混合模型。'), TEAL, title_size=19, body_size=15)

    smart_card(s, 842, 660, 678, 154, SAND, '总结审稿铁律：样本量取决于独立人头，而非 Spot 数量',
               ('增加切片与提高空间分辨率扩充单人微区精度，绝不能代替扩大真实独立患者数！',), GOLD_INK)

    s.foot('防伪重复原理见 Zimmerman et al., Nat Commun 2021 与 Squair et al., Nat Commun 2021；专题十全链路闭环完成。')
    s.model(dict(
        spatialdata=dict(format='OME-NGFF Zarr', elements=['images', 'labels', 'points', 'shapes', 'tables'],
                         check_axes_and_scale=True),
        cohort_pseudoreplication_example=dict(patients=6, slides_per_patient=2, spots_per_slide=1000,
                                            total_spot_observations=12_000, true_independent_n=6),
        valid_strategies=['patient-grouped cross-validation', 'patient-by-cell-type/niche pseudobulk',
                          'hierarchical mixed-effects model with Patient_ID random intercept'],
    ))
    return s.save()


FIGURES = (
    spatial_ccc_commot,
    misty_attribution,
    nichecompass_tls,
    spatial_proteomics,
    spatial_metabolomics,
    spatialdata_cohort,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='spatial-g56-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
