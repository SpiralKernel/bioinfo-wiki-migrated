#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 14 Chapters 05–06."""

from argparse import ArgumentParser
from pathlib import Path
import sys

sys.dont_write_bytecode = True

from plot_epi3d_g12 import Epi3DSVG, OUT
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROSE,
    SAND, SKY, TEAL, axes, center, key, pair,
)


def tad_insulation():
    s = Epi3DSVG('14-05-tad-insulation-score.svg',
                 '拓扑关联域 TAD（100 kb–2 Mb）与 Insulation Score 绝缘边界划定',
                 'TAD 内部高频自互作呈三角亮块；通过菱形滑窗计算 Insulation Score 并找局部深谷极小值即可精确定位边界与增强子劫持断点', 920)
    pair(s, 678,
         ('100 kb–2 Mb 拓扑关联域（TAD）与增强子隔离机制', '同一 TAD 共享调控微环境，跨边界接触急剧跌落保护邻近基因'),
         ('滑窗绝缘分数（Insulation Score）定位 TAD 境界壁', '计算正上方菱形框总互作取 log₂，局部极小值深谷即精确边界'))

    smart_card(s, 78, 266, 678, 286, SKY, '沿主对角线滑窗计算 Insulation Score 轨迹与境界壁极小值', (), BLUE)
    xp, yp = axes(s, 178, 362, 460, 104, [0, 1, 2, 3], [-1.0, 0.0, 1.0], 3.2, 1.25, '基因组坐标 (Mb)', 'Insulation log₂', xmin=0, ymin=-1.2)
    pts = [(0.1, 0.45), (0.5, 0.72), (0.85, 0.35), (1.15, -0.95), (1.45, 0.42), (1.8, 0.78), (2.15, 0.32), (2.45, -0.88), (2.75, 0.50), (3.05, 0.65)]
    s.poly([(xp(x), yp(y)) for x, y in pts], BLUE, 3.0)
    s.circle(xp(1.15), yp(-0.95), 6, CORAL, '#FFFFFF', 1.5)
    s.circle(xp(2.45), yp(-0.88), 6, CORAL, '#FFFFFF', 1.5)
    key(s, 390, 326, '深谷极小值 = TAD 绝缘边界', CORAL)

    smart_card(s, 78, 568, 678, 120, MINT, '为什么需要多窗尺度（Diamond Window, 100–500 kb）互验？',
               ('在 10–50 kb bin 分辨率上结合边界强度阈值（Boundary strength），可以清晰筛掉稀疏读段缺失导致的噪音假深谷！',), TEAL)
    smart_card(s, 78, 702, 678, 112, PALE, '经典尺度与跨物种保守性',
               ('哺乳动物 TAD 通常跨 100 kb – 2 Mb，不同组织发育间边界位置大体高度保守。',), MUTED)

    smart_card(s, 842, 266, 678, 184, ROSE, '结构变异撕裂 TAD 边界的致命后果：增强子劫持（Enhancer Hijacking）',
               ('若一次基因组缺失或倒位正好把 TAD_1 与 TAD_2 中间的绝缘边界墙删除，',
                '原本仅限在 TAD_1 里激活的超级增强子立刻越界跨向原本被严密隔离的 TAD_2 癌基因或发育基因，',
                '引爆异常异位高表达与肢体畸形或恶性肿瘤！'), CORAL)
    smart_card(s, 842, 468, 678, 174, SKY, '生信划界实战工具选型',
               ('• cooltools insulation：直接在 .cool / .mcool 矩阵滑菱形窗输出绝缘分数与 boundary_strength；',
                '• 早期 Directionality Index (DI)：通过衡量上下游非对称交互趋势切换定界，对参数窗口较敏感。'), BLUE)
    smart_card(s, 842, 660, 678, 154, SAND, '注意 TAD 内部的亚域嵌套（Sub-TADs）',
               ('小窗（100 kb）常在 1 Mb 大 TAD 内划出精细 Sub-TAD 层次，汇报边界差异务必固定相同窗口大小！',), GOLD_INK)

    s.foot('TAD 典型尺度 100 kb–2 Mb；Insulation Score 见 Crane et al., Nature 2015，以局部深谷标识绝缘边界。')
    return s.save(dict(
        tad_size_range=['100 kb', '2 Mb'],
        boundary_metric='Insulation Score local minima',
        hazard='Enhancer hijacking upon boundary deletion',
    ))


def ctcf_loop_mustache():
    s = Epi3DSVG('14-05-ctcf-convergent-loop-mustache.svg',
                   '染色质环 Loop 物理马达：Cohesin 挤出、收敛 CTCF 基序与 Mustache',
                   'Cohesin 挤出碰到左正右负反向收敛 CTCF 基序（>--> <--<）锁死成 10–300 kb Loop；对比 HiCCUPS GPU 与 Mustache CPU 检测', 920)
    pair(s, 678,
         ('环挤出模型与反向收敛 CTCF 基序（Convergent Rule）', '头对头基序锚定率压倒同向或背向几个量级，构成 Loop 真伪试金石'),
         ('两大热点染色质环检测引擎：HiCCUPS vs Mustache', '从高硬件 GPU 局部环形滤波转向 CPU 多尺度斑点空间检索'))

    smart_card(s, 78, 266, 678, 184, MINT, '环挤出（Loop Extrusion）分子驱动机械',
               ('1. 环形复合体 Cohesin 套在 DNA 上消耗 ATP 不断把两侧染色质纤维向环内拉入挤出；',
                '2. 当左右两个臂各自遇到结合在特定方向的边界蛋白 CTCF 时立刻刹车停驻；',
                '3. 在 Hi-C 热图三角形顶点呈现高亮度聚焦圆斑（Corner Peak），跨度典型在 10–300 kb！'), TEAL)
    smart_card(s, 78, 468, 678, 174, SKY, '绝对生信质控检验铁律：收敛对称基序原则（>--> ...... <--<）',
               ('检验你调用出的 Loop 清单是否生物学可靠：统计所有左锚点与右锚点 CTCF ChIP 峰的基序朝向！',
                '真环中左侧正向 (+) 配右侧反向 (−) 反向收敛比例必然远高于同向 (+/+) 或背向 (−/+) 对。'), BLUE)
    smart_card(s, 78, 660, 678, 154, PALE, 'Micro-C 分辨率收益',
               ('相比 10 kb Hi-C 容易把太贴近主对角线的 20 kb 短距离环吞没，Micro-C 在 1–5 kb 级看短程启动子环更清。',), MUTED)

    smart_table(s, (842, 1006, 1244, 1520), 270, 74,
                ('叫环核心引擎', '算法数学本质与硬件依赖', '工程实用定位与优点'),
                [('HiCCUPS', 'Juicer 局部 4 圈层背景富集模型 (GPU)', '早期基准，对 .hic 及 GPU 支持耦合极强'),
                 ('Mustache', '计算机视觉多尺度空间斑点检索 (CPU)', '纯 CPU 极速跨分辨率通吃 .cool 与 .hic')],
                color=BLUE, highlights=(1,), font_size=15)

    smart_card(s, 842, 560, 678, 254, SAND, '为什么同一组数据不同分辨率呼出的 Loop 重叠率只有 ~50%？',
               ('不同环本身真实尺度跨越 20 kb 至 1 Mb：在单一 5 kb 分辨率高稀疏矩阵下大尺度模糊环容易断裂漏检，',
                '而仅在 25 kb 粗矩阵又把紧贴对角线的增强子小环全部并成一团！',
                'Mustache（Roayaei Ardakany 等, Genome Biol 2020）用多尺度高斯平滑合并彻底改善跨分辨率一致率。'), GOLD_INK)

    s.foot('Loop 尺度多在 10–300 kb；Roayaei Ardakany et al., Genome Biol 2020 (Mustache); 收敛 CTCF 占比是真环黄金标尺。')
    return s.save(dict(
        loop_size_kb=[10, 300],
        motif_rule='Convergent CTCF (>--> ... <--<)',
        callers=['HiCCUPS', 'Mustache'],
    ))


def abc_enhancer_model():
    s = Epi3DSVG('14-05-abc-enhancer-target-model.svg',
                   '破解非编码 GWAS 靶基因迷局：ABC 模型（Activity × Contact）归一打分',
                   'Fulco (Nat Genet 2019) 对方圆 5 Mb 内所有增强子计活性 √(ATAC × H3K27ac) 与三维接触积并归一化，阈值 ≥0.02 锚定因果靶标', 920)
    pair(s, 678,
         ('为何不能机械把非编码 SNP 指派给物理直线最近的基因？', '强增强子常跳过旁边看家邻居激活几百 kb 外的远端靶启动子'),
         ('Activity-by-Contact（ABC）数学模型与 ≥0.02 筛线', '整合一维开放活性与三维 Hi-C 物理碰撞并按总顺式竞争归一化'))

    smart_card(s, 78, 266, 678, 184, ROSE, '传统“最近邻基因分配”为何高频指错致病元凶？',
               ('超过 90% 的复杂疾病与农艺性状 GWAS 高峰落在非编码内含子与基因间区；',
                '在三维折叠核内，某内含子里的增强子可能与所在宿主基因彼此隔着绝缘边界完全零互动，',
                '却被染色质环紧紧折叠并直接贴在 300 kb 外另一颗关键发育调控基因启动子上！'), CORAL)
    smart_card(s, 78, 468, 678, 174, MINT, 'ABC 模型核心算式（Fulco 等, Nat Genet 2019）',
               ('  ABC_E,G = (A_E × C_E,G) / Σ_{e ∈ 5 Mb} (A_e × C_e,G)',
                '• 分子：候选增强子自身的开放修饰活性 A_E 乘上其与基因 G 启动子的三维接触频率 C_E,G；',
                '• 分母：方圆 5 Mb 窗口内全部竞争性活跃增强子对同一启动子输入强度的总和！'), TEAL)
    smart_card(s, 78, 660, 678, 154, PALE, '为什么分母要作竞争性求和归一化？',
               ('如果一个启动子周边已经有 1 个极高活性大增强子垄断 90% 输入，即便外围某个微弱点碰到了它，真实相对贡献依然微弱。',), MUTED)

    smart_card(s, 842, 266, 678, 184, SKY, '输入轨道准备：活性 A 与三维接触 C 如何取值？',
               ('• 活性 A_E：对定量归一化后的开放区（ATAC-seq / DNase）与激活标志 H3K27ac 信号取几何平均数 √(ATAC × H3K27ac)；',
                '• 接触 C_E,G：首选目标原代细胞实测均衡后的 Hi-C 频率；当缺乏对应样本高深 Hi-C 时，可由多组织均值矩阵或幂律近似替代。'), BLUE)
    smart_card(s, 842, 468, 678, 174, MINT, '高置信调控连线阈值与 CRISPRi 黄金验证',
               ('经上千组 CRISPRi 干湿抑制试验回归验证，保留 ABC ≥ 0.02 的增强子–基因配对关系，',
                '在精确预测非编码功能靶基因的召回率与精确率方面大幅碾压单纯线性物理最近邻规则！'), TEAL)
    smart_card(s, 842, 660, 678, 154, SAND, '结合 Finemapping / eQTL 共定位闭环',
               ('拿专题三 SuSiE 精细定位的 95% 置信区间（Credible Set）SNP 直接交集 ABC ≥ 0.02 增强子，直锁因果分子回路。',), GOLD_INK)

    s.foot('Fulco et al., Nat Genet 2019 (ABC model: window = 5 Mb, geometric mean ATAC & H3K27ac, cutoff ABC >= 0.02)。')
    return s.save(dict(
        reference='Fulco et al., Nat Genet 2019',
        window_mb=5,
        activity_formula='sqrt(ATAC * H3K27ac)',
        recommended_cutoff=0.02,
    ))


def scatac_tfidf_lsi():
    s = Epi3DSVG('14-06-scatac-sparsity-tfidf-lsi.svg',
                   'scATAC-seq 极端二值稀疏性：TF-IDF 降权与 LSI 降维剔除深度成分 LSI_1',
                   '单细胞表观峰值阵 95%–99% 为零且近似 0/1 二值化；TF-IDF 抑制普遍启动子并运行 SVD LSI，聚类前必须踢掉高度关联深度的 LSI_1', 920)
    pair(s, 678,
         ('为何 scRNA-seq 标准 LogNormalize + PCA 在 scATAC 失效？', '每细胞仅有 2 拷贝 DNA，3k–15k 片段洒入 30 万峰导致 >95% 全零'),
         ('TF-IDF + SVD LSI 降维规范与 LSI_1 陷阱清洗', '先检验所有 LSI 成分与 log(nFrags) 相关度，|r|>0.5–0.7 必须删除'))

    smart_card(s, 78, 266, 678, 184, ROSE, 'scATAC-seq 矩阵极端特性（95%–99% 以上稀疏二值化）',
               ('• 单细胞 RNA 同一个高表达基因有数百个 UMI 计数，方差充沛；',
                '• 单细胞 ATAC 任何物理峰落在一颗二倍体细胞上最多仅有 2 份 DNA！每颗细胞仅捕获 3,000–15,000 条片段，',
                '  映射进几十万个开放峰后基本全是 0（关闭）与 1（开启），常规 HVG 高变基因筛选彻底失明！'), CORAL)
    smart_card(s, 78, 468, 678, 174, MINT, '文本挖掘借力：TF-IDF 重加权突出细胞特异远端增强子',
               ('• TF（词频）：消除各细胞自身捕获总片段数不均；',
                '• IDF（逆文档频率）：剧烈惩罚“90% 细胞全都开放的普遍看家启动子”，大幅放大“只在特定亚群现身的远端增强子”权重！'), TEAL)
    smart_card(s, 78, 660, 678, 154, PALE, '为什么是 SVD LSI 而非传统全稠密 PCA？',
               ('LSI 直接对未减均值的超大稀疏 TF-IDF 矩阵求奇异值分解 SVD，避免减去均值矩阵瞬间变成稠密 100 GB 爆内存！',), MUTED)

    smart_card(s, 842, 266, 678, 286, ROSE, '聚簇前头号死穴检测：LSI 维度 vs 单细胞总测序碎片数相关性 |r|', (), CORAL)
    xp, yp = axes(s, 960, 350, 440, 116, (), [0.0, 0.45, 1.15], 3.4, 1.25, '', '与测序深度 log(nFrags) 相关性 |r|', xmin=0)
    s.rect(xp(0.7) - 36, yp(0.84), 72, yp(0) - yp(0.84), CORAL, r=4)
    center(s, xp(0.7), yp(0.84) - 9, 'r ≈ 0.93 (必踢除!)', 15, CORAL, 700)
    center(s, xp(0.7), yp(0) + 22, 'LSI_1', 15, INK, 700)
    s.rect(xp(1.7) - 36, yp(0.18), 72, yp(0) - yp(0.18), TEAL, r=4)
    center(s, xp(1.7), yp(0.18) - 9, '0.18 (保留)', 15, TEAL, 700)
    center(s, xp(1.7), yp(0) + 22, 'LSI_2', 15, INK, 700)
    s.rect(xp(2.7) - 36, yp(0.11), 72, yp(0) - yp(0.11), TEAL, r=4)
    center(s, xp(2.7), yp(0.11) - 9, '0.11 (保留)', 15, TEAL, 700)
    center(s, xp(2.7), yp(0) + 22, 'LSI_3', 15, INK, 700)

    smart_card(s, 842, 568, 678, 246, SAND, '绝对工程规则：严禁盲目直接带入 LSI_1 跑 UMAP 和分群！',
               ('由于不做中心化，几乎所有 Signac / ArchR 流程跑出的第一潜语义成分 LSI_1 与技术测序深浅相关性常高逾 r = 0.85–0.98！',
                '不删 LSI_1 直接聚类，得到的所谓“细胞新亚群分化轨迹”其实纯粹是“高深度好细胞 vs 低深度残细胞”的技术伪影！'), GOLD_INK)

    s.foot('Signac / ArchR 标准流必检 DepthCorrelation：凡 LSI 维度与 nFrags 相关 |r| > 0.5–0.7（常为 LSI_1）立刻移除。')
    return s.save(dict(
        sparsity_pct=[95, 99],
        fragments_per_cell=[3000, 15000],
        lsi1_depth_corr_example=0.93,
    ))


def archr_vs_snapatac2():
    s = Epi3DSVG('14-06-archr-vs-snapatac2.svg',
                   '单细胞表观双代旗舰：ArchR (Iterative LSI) vs SnapATAC2 (Jaccard 谱嵌入)',
                   '避开先全群混建峰淹没稀有细胞的缺陷，ArchR 借 500 bp 分箱 + Iterative LSI，SnapATAC2 凭 Rust 谱嵌入无痛缩放至百万细胞', 920)
    pair(s, 678,
         ('为何不能在未经分群的原始混合细胞上直接 Call Peak？', '仅占 1% 的稀有细胞增强子会被 99% 主流背景彻底埋没'),
         ('ArchR (R 外存 .arrow) vs SnapATAC2 (Python/Rust 谱嵌入)', '对比分箱迭代构建、深度鲁棒性与超百万细胞规模扩展力'))

    smart_card(s, 78, 266, 678, 184, ROSE, '历史级谬误：未先聚类就在全混合样本 BAM 上运行一遍 MACS2 建峰',
               ('如果一个器官里 90% 是普通成纤维细胞，只占 1% 的稀有神经元/干细胞特异打开了几百个决定命运的增强子：',
                '在全混合大杂烩里这 1% 读段根本达不到建峰显著性门槛，还没开始下游聚类就被永久切除丢失！'), CORAL)
    smart_card(s, 78, 468, 678, 174, MINT, '现代共解第一步：先拿 500 bp 无偏基因组网格窗口做初始分群！',
               ('无需预先知道哪些地方是 Peak，把全基因组均匀切成几百万个 500 bp 格子做初始降维分出大类亚群，',
                '再回到每个孤立纯化亚群单独建峰（Pseudo-bulk MACS2）并迭代去重叠拼成无偏全峰集！'), TEAL)
    smart_card(s, 78, 660, 678, 154, PALE, '细胞碎片过滤基础线',
               ('单细胞 QC 同样套用单细胞版 TSS Enrichment（一般 >4–6）与至少 >1,000–3,000 个独立核碎片门槛。',), MUTED)

    smart_table(s, (842, 1002, 1254, 1520), 270, 66,
                ('核心对比维度', 'ArchR (R 生态旗舰)', 'SnapATAC2 (Python/Rust 新生代)'),
                [('底层存储加速', '磁盘压缩列存 .arrow 索引防内存爆', 'Rust 原生多线程直读 AnnData .h5ad'),
                 ('核心降维数学', '多轮 Iterative LSI（反复聚焦高变）', 'Jaccard/余弦相似度 + 拉普拉斯谱嵌入'),
                 ('深度偏差鲁棒', '中度依赖踢除 LSI_1 与迭代校正', '数学证对测序深度波动极鲁棒无需启发删维'),
                 ('百万细胞扩展', '十万级表现稳，百万级文件 I/O 稍重', '极速轻松扩展至 10⁶+ 超大型表观图谱')],
                color=BLUE, highlights=(1, 3), font_size=15)

    smart_card(s, 842, 594, 678, 220, SKY, '怎么在项目选 ArchR vs SnapATAC2？',
               ('• 深度浸泡 R 生态、追求全套内置 Footprint / 峰值共关联（Peak2Gene）及优雅报告：首选 ArchR；',
                '• 面临 ≥20 万–百万细胞超大队列、需要 Python 无缝衔接 scVI / MultiVI / GLUE 深度集成模型：首选 SnapATAC2！',), BLUE)

    s.foot('Granja et al., Nat Genet 2021 (ArchR); Zhang et al., Nat Methods 2024 (SnapATAC2); 皆基于 500 bp 无偏分箱破除混峰失真。')
    return s.save(dict(
        bin_size_bp=500,
        engines=['ArchR (Iterative LSI, .arrow)', 'SnapATAC2 (Spectral embedding, .h5ad)'],
        scale_cells_million=1,
    ))


def amulet_doublets_genescore():
    s = Epi3DSVG('14-06-amulet-doublets-and-gene-score.svg',
                   'scATAC 专属除双胞法 AMULET（同位 >2 片段）与 Gene Activity Score 桥接',
                   '二倍体单细胞在同基因组位点最多仅允许 2 条染色质拷贝；AMULET 精准擒获 RNA 工具捉不到的同型双胞，再借基因活性注释', 920)
    pair(s, 678,
         ('为何转录组 Scrublet / DoubletFinder 面对同型双胞会漏检？', '两颗相同细胞类型混包在一起没有任何互斥 Marker 差异'),
         ('AMULET 物理拷贝防线（>2 片段）+ Gene Activity 桥接注释', '同位重叠出现 3+ 个独立片段铁证双胞体，加权距离得伪基因分'))

    smart_card(s, 78, 266, 678, 184, SKY, 'AMULET（Thibodeau 等, Genome Biol 2021）绝妙物理学逻辑',
               ('1. 正常二倍体单细胞在人类基因组任意单碱基坐标点，物理极限只有母源与父源共 2 条 DNA 拷贝；',
                '2. 去除相同起止 PCR 扩增重复后，同一个细胞条形码下在完全重叠位点绝对不可能切出第 3 个独立碎片；',
                '3. 若频繁观测到同一单细胞在某峰内重叠 >2 个（3/4/5 个）独特起止片段，直接铁证抓出双/多胞体！'), BLUE)
    smart_card(s, 78, 468, 678, 174, MINT, '杀手锏优势：专抓“同型双胞体（Homotypic Doublets）”！',
               ('传统基于模拟混合表达的算法只能识别“T细胞+巨噬细胞”这种异型双胞体；',
                '两颗 T 细胞粘在一起看似信号翻倍却难定型，AMULET 照样靠 >2 拷贝物理冲突精准清除！'), TEAL)
    smart_card(s, 78, 660, 678, 154, ROSE, '使用边界告警：排除整倍多倍体与高拷贝肿瘤扩增区！',
               ('分析高度非整倍体癌细胞（如四倍体）或已知超级拷贝数扩增基因位点时，务必先屏蔽异常 CNV 区再跑 AMULET！',), CORAL)

    smart_card(s, 842, 266, 678, 184, SAND, '无配对 RNA 时如何给 scATAC 细胞簇准确命名？—— Gene Activity Score',
               ('利用基因主体及启动子上游各距离的开放碎片（按距 TSS 距离指数衰减加权求和）换算单细胞“伪表达”矩阵；',
                '从而借用常规 scRNA 已知 Marker（如 CD3D / MS4A1）快速完成聚类注释，再用 Seurat/GLUE 跨组学投影对齐。'), GOLD_INK)
    smart_card(s, 842, 468, 678, 174, SKY, 'chromVAR 转录因子活性偏差计算核心避坑',
               ('计算每个单细胞相对全局期望背景在特定 TF 基序（Motif）上的可及性富集 Z-score 偏差（chromVAR），',
                '注意在核对基序富集驱动因子前需比对真实表达/基因活性（因为同一家族如 SOX/ETS 共享极近似基序！）。'), BLUE)
    smart_card(s, 842, 660, 678, 154, PALE, 'Multiome 黄金配置',
               ('若采用 10x Multiome 同核双测 RNA+ATAC，务必结合主题十第 04 篇 WNN 加权图同步融合双模态注释。',), MUTED)

    s.foot('Thibodeau et al., Genome Biol 2021 (AMULET: >2 overlapping fragments at diploid locus); chromVAR 识别 TF 基序活性。')
    return s.save(dict(
        diploid_max_copies=2,
        amulet_overlap_gt=2,
        downstream_tools=['Gene Activity Score', 'chromVAR', 'Seurat/GLUE label transfer'],
    ))


FIGURES = (
    tad_insulation,
    ctcf_loop_mustache,
    abc_enhancer_model,
    scatac_tfidf_lsi,
    archr_vs_snapatac2,
    amulet_doublets_genescore,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='epi3d-g56-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
