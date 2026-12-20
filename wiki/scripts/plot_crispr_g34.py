#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 20 Chapters 03–04."""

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

OUT = ROOT / '20-CRISPR功能筛选与PerturbSeq/assets'


class CrisprSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def cnv_dsb_bias():
    s = CrisprSVG('20-03-cnv-amplification-dsb-false-positive.svg',
                  '基因独立假阳性陷阱：高拷贝 CNV 扩增区触发多发 DSB 导致 G2/M 周期阻滞',
                  '在8–30×扩增染色体臂（如17q12/8q24），Cas9切任何不表达基因甚至基因间区都会瞬间造成几十处DSB触发TP53/ATM警报令癌细胞凋亡假阳性', 920)
    pair(s, 678,
         ('为何敲不表达假基因，高扩增癌细胞也同样猛掉？', '不是基因本身有什么隐藏功能，而是 Cas9 在同一区段瞬间砸出二三十个 DSB 断口！'),
         ('肉眼识别信号与物理避开法', '染色体长轴连续 2–15 Mb 齐刷刷坠成凹槽；改用无 DSB 的 CRISPRi 可根除伪影'))

    smart_card(s, 78, 266, 678, 286, ROSE, '沿着 1–22 号染色体物理坐标平铺绘制的“CNV 槽沟假阳”指纹', (), CORAL)
    xp, yp = axes(s, 178, 350, 245, 116, [0, 50, 100], [-2.5, -1, 0.5], 110, 0.8, '17 号染色体物理位置 (Mb)', '敲除 log2FC', xmin=0, ymin=-2.6)
    profile = [(5, 0.1), (20, -0.1), (35, 0.0), (42, -2.0), (48, -2.1), (55, -2.0), (62, -0.1), (85, 0.1), (105, -0.1)]
    s.poly([(xp(x), yp(y)) for x, y in profile], CORAL, 3)
    key(s, 455, 382, '高CNV槽沟 (含TPM=0)', CORAL)
    key(s, 455, 418, '正常2拷贝稳定区', BLUE)

    smart_card(s, 78, 572, 678, 224, SKY, '细胞生物学分子元凶（Aguirre et al., Cancer Discov 2016）',
               ('• 10–30× 串联扩增或染色体外环 ecDNA 被 sgRNA 同步精准切开几十处双链断裂（DSB）；',
                '• 强烈激发 γ-H2AX / ATM / TP53 细胞周期 G2/M 死锁或触发凋亡死亡；',
                '• 令人惊悚的是：哪怕切完全无开放读框的基因间非编码安全区，杀伤力同样巨大！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '两道立即防乌龙查验手段',
               ('1. 对排名前 50 的“细胞系特异致命基因”立刻查同株 RNA-seq 表达量：凡 **TPM ≈ 0** 却',
                '   在 KO 筛查中高度致死且聚簇同一条染色体带上，100% 属 CNV 切段毒假阳！',
                '2. 在极高异倍体或专门研究扩增子附近基因功能时，换 **CRISPRi (dCas9-KRAB)** 复核！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, 'TP53 野生型 vs 突变型细胞系毒性差异误解',
               ('• 并非仅有 TP53 正常细胞才有反应——极高拷贝扩增（>15×）在 TP53 失活系一样触发复制叉崩塌！',), MUTED)

    s.foot('Aguirre et al., Cancer Discov 2016; Munoz et al., Cancer Discov 2016 (Copy-number DSB toxicity bias).')
    return s.save(dict(
        mechanism_ref='Aguirre et al., Cancer Discov 2016',
        amplified_copies_example=[10, 30],
        arrest_phase='G2/M',
        immune_modality='CRISPRi (dCas9-KRAB)',
    ))


def crisprcleanr_vs_chronos():
    s = CrisprSVG('20-03-crisprcleanr-segment-vs-chronos-dynamics.svg',
                  '两大去伪引擎：CRISPRcleanR 无监督分段 vs Chronos 增殖动力学模型',
                  'CRISPRcleanR无需实测CNV谱，靠CBS沿物理坐标拉平连续异常槽；Chronos (Dempster 2021)融合复制滞后期、生长率与CNV拟合取代CERES', 920)
    pair(s, 678,
         ('CRISPRcleanR（Iorio 2018）：免配套 CNV 的单株救星', '假定真实必备基因不堆在百万碱基长条上，按 CBS 分段回调归零'),
         ('Chronos（Dempster 2021）：DepMap 动力学新核心', '动力学建模：显式分离开“编辑延迟、细胞倍增快慢与非线性 CN 毒性”'))

    smart_card(s, 78, 266, 678, 252, SKY, 'CRISPRcleanR（Nat Commun 2018）无监督算法流程与限制',
               ('• 输入：不需要任何 SNP-array 或 WGS CNV 文件，仅需单组或少数细胞系原始计数；',
                '• 按基因组 1–22 号染色体精确坐标串联全部 sgRNA，运行循环二元分段算法 **`CBS`**；',
                '• 一旦检测连续几十个不同基因同步单边偏移，自动扣减整片平台中位数并还原出干净计数！',
                '• **警戒边界**：窄幅扩增子恰好只藏着 `MYC / ERBB2` 真驱动基因时可能过矫正，必看 RNA 表达！'), BLUE)

    smart_card(s, 78, 538, 678, 258, MINT, '为什么 DepMap 用 Chronos（Genome Biol 2021）全面迭代替代了 CERES？',
               ('• 老代 CERES 对各细胞系拷贝数近似直线扣减且易被不同传代倍增代数带偏；',
                '• **Chronos** 建立明确的细胞群动力学微积分：纳入 **编辑效率延迟（Lag ~2–4 天）**、不同系',
                '  自身分裂速率差异、分段平滑曲线毒性和负二项极大似然计数拟合，极大兼顾高敏与去噪！'), TEAL)

    smart_card(s, 842, 266, 678, 286, SAND, '三大主流 CRISPR-KO 校正算法选型路标', (), GOLD_INK)
    for y0, fill, col, title, desc in [
        (332, SKY, BLUE, 'CRISPRcleanR（零 CNV 先验）', '自建少株原代肿瘤细胞筛选、无配套 WGS 拷贝谱时的最佳立即可用方案'),
        (402, PALE, MUTED, 'CERES（初代多系线性模型）', '2017 年早期 DepMap 基准框架，在多时间点动态与局部过平滑方面略逊 Chronos'),
        (472, MINT, TEAL, 'Chronos（现代 DepMap 金标）', '跨 50–1,000+ 癌细胞系联合拟合及多时间点纵向采样动力学最优解'),
    ]:
        s.rect(872, y0, 618, 54, fill, r=7, stroke=col, stroke_width=2)
        s.text(888, y0 + 23, title, 12, col, weight=700)
        s.text(888, y0 + 44, desc, 11, INK)

    smart_card(s, 842, 572, 678, 224, ROSE, '别把极低质量筛查系塞进跨样本联合模型拖水',
               ('• 跑 Chronos 前务必先踢掉前文 CEG2/NEG1 分离 AUC 低于 0.75 的烂样本，防止噪声感染全队列全局参数！',), CORAL)

    s.foot('Iorio et al., Nat Commun 2018 (CRISPRcleanR CBS); Dempster et al., Genome Biology 2021 (Chronos replaces CERES).')
    return s.save(dict(
        crisprcleanr_ref='Iorio et al., Nat Commun 2018',
        chronos_ref='Dempster et al., Genome Biol 2021',
        lag_days=[2, 4],
    ))


def depmap_gene_effect():
    s = CrisprSVG('20-03-depmap-gene-effect-scale-and-bias.svg',
                  'DepMap Gene Effect 标准尺度解析：0 vs -1.0 基线与“选择性依赖”挑靶原则',
                  'DepMap将中性非必备设为0、全人共同必备中位数锚定在-1.0；真正成药靶标并非全癌均-1.2的普杀毒物，而是仅限特定分子分型骤降的选择性依赖', 920)
    pair(s, 678,
         ('Gene Effect 刻度含义：0 = 无作用，-1.0 = 共同核心必备线', '单细胞系得分跌破 -0.5 已代表显性增殖抑制依赖'),
         ('成药靶标黄金判据：区分“泛癌普杀毒物”与“选择性依赖”', '寻找只在 MSI-H / BRAF 突变亚型陡降而其余正常系安稳处于 0 的靶点（如 WRN）'))

    smart_card(s, 78, 266, 678, 286, MINT, '两类完全不同的 DepMap Gene Effect 跨癌株系分布形态对照', (), TEAL)
    xp, yp = axes(s, 178, 350, 245, 116, [-1.5, -1.0, -0.5, 0.0], [0, 50, 100], 0.4, 112, 'Chronos Gene Effect 分数', '株系密度', xmin=-1.6)
    pan = [(-1.4, 16), (-1.0, 92), (-0.7, 26), (-0.4, 4)]
    sel = [(-1.3, 18), (-0.9, 28), (-0.1, 88), (0.2, 22)]
    s.poly([(xp(x), yp(y)) for x, y in pan], CORAL, 3)
    s.poly([(xp(x), yp(y)) for x, y in sel], BLUE, 3)
    key(s, 455, 382, '泛癌普杀毒物 (全-1.0)', CORAL)
    key(s, 455, 418, '选择性靶标 (双峰极化!)', BLUE)

    smart_card(s, 78, 572, 678, 224, SKY, '为什么千万不能看到某基因分数在全癌均值 -1.2 就当抗癌神药？',
               ('• 如果一个基因在 900 株癌细胞里 99% 全都死在 `-1.2`，它本质上是“细胞生存绝对底线骨架”（类似核糖体/剪接因子）；',
                '• 拿它做成小分子靶向药放进病人体内，必然对正常造血干细胞、肠上皮干同步大杀伤造成无法承受的临床毒性！'), BLUE)

    smart_card(s, 842, 266, 678, 252, SAND, 'DepMap 选择性依赖（Selective Dependency）真实典范：WRN 解旋酶',
               ('• `WRN` 在绝大多数微卫星稳定（MSS）肠癌/胃癌细胞系里 Gene Effect 高居 `0.0` 线毫无影响；',
                '• 一旦进入微卫星高度不稳定（**MSI-H**，含大量错配修复 `dMMR` 伴 `[TA]n` 串联断裂扩增）株系，',
                '  `WRN` 分数直接断崖暴跌至 **`-1.0` 以下**，展现出完美的肿瘤精确合成致死治疗窗！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, '倍增速率（Doubling Time）隐形偏置复查',
               ('• 慢生长肿瘤细胞系（如分裂周期 `72h`）在常规 `14 天` 筛选期内经过代次太少，导致分数绝对幅度天然偏缩，比较跨系必纳生长率协变量。',), MUTED)

    s.foot('Broad DepMap Chronos scale: 0 = NEG1 median, -1.0 = Common Essentials median; Selective vs Pan-essential.')
    return s.save(dict(
        nonessential_scale=0.0,
        common_essential_scale=-1.0,
        strong_dependency_cutoff=-0.5,
        exemplar_selective_gene='WRN',
    ))


def cropseq_vs_direct():
    s = CrisprSVG('20-04-perturbseq-feature-barcoding-vs-cropseq.svg',
                  'Perturb-seq 单细胞扰动捕获对比：CROP-seq 3′ LTR vs Feature Barcoding 直捕',
                  '标准U6 sgRNA缺少poly(A)尾巴；CROP-seq(Datlinger 2017)借3-prime LTR搭载Pol II顺转polyA长链，Direct Capture加CS1探针避免10-50%模板切换失配', 920)
    pair(s, 678,
         ('物理壁垒：U6 sgRNA 缺乏 poly(A) 尾巴无法被 dT 磁珠直接捕获', '传统远端条形码反推易在联合包装慢病毒时发生 10–50% 模板切换错配！'),
         ('现代两大完美无错方案：CROP-seq vs Direct Capture (CS1)', 'CROP-seq 低成本兼容全 3′ 常规流；Direct Capture 原生直抓环区提率除失配'))

    smart_card(s, 78, 266, 678, 252, SKY, 'CROP-seq（Datlinger et al., Nat Methods 2017）绝妙载体原理',
               ('1. 把 U6-sgRNA 整个小表达单元塞进慢病毒右末端 **3′ LTR** 内部区域；',
                '2. 慢病毒逆转录整合进宿主 DNA 后，3′ LTR 连带着整个 sgRNA 自动复制粘贴到 5′ 端正常发卡转录；',
                '3. 最绝妙的是：上游自身 **Pol II 抗性驱动启动子** 一路顺读穿过 3′ LTR，产出了一条带完整 **poly(A) 尾**',
                '   且序列与目标 sgRNA 完全锁死的孪生长链，直接被普通单细胞 Oligo(dT) 顺便抓取！'), BLUE)

    smart_card(s, 78, 538, 678, 258, MINT, 'Direct Capture（10x Feature Barcoding CS1 / CS2）直捕升级',
               ('• 直接往成熟 sgRNA 发卡环外缘嵌接一段 **22 nt Capture Sequence (`CS1`)**；',
                '• 液滴内的磁珠除标准 dT 外额外带有能精准杂交 `CS1` 的捕获引物，不需要绕弯借长',
                '  Pol II 转录，既直接捕捉高纯原生 sgRNA 又完全避开了远端条形码重组失配陷阱！'), TEAL)

    smart_card(s, 842, 266, 678, 286, ROSE, '为什么必须淘汰老派“远端编码长距离 Barcode + 混合制毒”？', (), CORAL)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 30, 60], 2.5, 65, '载体包装条形码错配风险对比', '逆转录模板交换错配率 %', xmin=0)
    for x0, val, fill, lbl in [(0.7, 35, CORAL, '远端混合包装: 10–50%错配!'), (1.7, 1, TEAL, 'CROP/Direct Capture: ~0%')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 842, 572, 678, 224, SAND, '低 MOI 细胞筛 vs 高 MOI 增强子微扰测序设计对照',
               ('• 编码基因全转录组 Perturb-seq 通常押 **低 MOI (0.1–0.3)** 保一细胞对应单一清晰表型；',
                '• 非编码增强子调控图谱筛查常用 **高 MOI (10–30 sgRNAs/细胞)** 加多重回归降低单基因成本十倍！'), GOLD_INK)

    s.foot('Datlinger et al., Nat Methods 2017 (CROP-seq 3-prime LTR); Hill et al. (Lentiviral template switching 10-50%).')
    return s.save(dict(
        cropseq_ref='Datlinger et al., Nat Methods 2017',
        template_switching_loss_pct=[10, 50],
        capture_method=['CROP-seq 3-prime LTR', 'Direct Capture CS1'],
    ))


def mixscape_gmm():
    s = CrisprSVG('20-04-mixscape-escaper-gmm-classification.svg',
                  'Mixscape（Papalexi, Nat Genet 2021）：GMM 清洗 30–70% 单细胞未扰动“逃逸细胞”',
                  '抓到sgRNA的细胞内常混入30-70%因框内突变或未切开的逃逸细胞Escapers；Mixscape借局部K=20对照签名与双峰GMM剔除NP留取真KO倍增效能', 920)
    pair(s, 678,
         ('隐藏大灾难：拿到了 sgRNA ≠ 基因一定被成功敲除！', '单细胞里高达 30%–70% 是 In-frame 或蛋白半衰期拖住的“逃逸细胞”'),
         ('Mixscape（Nat Genet 2021）：双峰高斯混合模型提纯', '基于局部背景微扰签名分离假标签 NP 与真效应 KO，下游靶基因翻倍暴现'))

    smart_card(s, 78, 266, 678, 286, ROSE, '单基因 sgRNA 液滴在 Mixscape 微扰得分轴上的典型“双峰混叠”', (), CORAL)
    xp, yp = axes(s, 178, 350, 245, 116, [0, 0.5, 1.0], [0, 50, 100], 1.1, 112, '真扰动后验概率分布轴', '细胞数密度', xmin=0)
    np_peak = [(0.02, 12), (0.08, 86), (0.16, 48), (0.28, 12)]
    ko_peak = [(0.68, 10), (0.85, 58), (0.94, 88), (0.99, 32)]
    s.poly([(xp(x), yp(y)) for x, y in np_peak], MUTED, 3)
    s.poly([(xp(x), yp(y)) for x, y in ko_peak], TEAL, 3)
    key(s, 455, 382, 'NP 逃逸群 (30–70%)', MUTED)
    key(s, 455, 418, 'KO 真扰动纯群', TEAL)

    smart_card(s, 78, 572, 678, 224, SKY, 'Mixscape 核心两步数学清洗流程',
               ('1. 剥离技术协变量（Perturbation Signature）：对每个细胞从同库最近 **`K = 20`** 颗',
                '   非靶向阴性对照（NT）求取转录差分矩阵，消除细胞周期与单细胞 UMI 深浅干扰；',
                '2. 双高斯混合（GMM）：一条锁定重合于 `NT` 中心的伪造 `NP`，一条锁住位移 `KO` 峰，',
                '   把误混其间的逃逸细胞无情踢出后续差异表达模型！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '提纯收益 vs 绝对禁区边界警告',
               ('• 正向案例：Papalexi 等在单细胞 `IFN-γ` 免疫检查点 `PD-L1` 调控网中清理 `NP` 细胞后，',
                '  原来被稀释到几乎看不见的主效下游调控因子在聚类图上瞬间清晰现形！',
                '• **绝对禁区**：仅针对自身诱导足够明显转录变化的靶点有效；千万别对本身完全',
                '  没有触发转录重编程的沉默基因硬套双峰切割制造人为循环验证！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '为何 CRISPRi 逃逸比例往往远低于 CRISPR-KO？',
               ('• KO 依赖随机 NHEJ，天然固定伴随约 1/3 产生保存阅读框的 `3n` 框内突变逃逸；而高效 CRISPRi 只要靶点处于主 TSS 开放区，整体转录沉默趋于均一一致！',), MUTED)

    s.foot('Papalexi et al., Nat Genetics 2021 (Mixscape GMM separates 30-70% non-perturbed escapers).')
    return s.save(dict(
        mixscape_ref='Papalexi et al., Nat Genetics 2021',
        escaper_pct_range=[30, 70],
        k_neighbors=20,
        model='Gaussian Mixture Model (GMM)',
    ))


def sceptre_calibration():
    s = CrisprSVG('20-04-sceptre-conditional-glm-calibration.svg',
                  'SCEPTRE（Barry, Genome Biol 2021）：条件重抽样彻底校准单细胞 QQ 假阳性爆发',
                  '细胞UMI测序深度同时耦合gRNA捕获率与背景表达，让Wilcoxon或Seurat NB在阴性对照乱喷假阳性；SCEPTRE以条件置换完美贴合y=x校准线', 920)
    pair(s, 678,
         ('惊悚的假阳性警报：Wilcoxon 与参数 NB 对阴性 NTC 的背叛', '只因捕获 gRNA 高度耦联细胞高 UMI 深度，空放阴性对照也喷千个假显著'),
         ('SCEPTRE（Genome Biol 2021）：条件逻辑回归倾向重抽样', '完全保留基因稀疏原矩阵而只重抽检出指示位，QQ Plot 紧扣零对角线！'))

    smart_card(s, 78, 266, 678, 286, ROSE, '非靶向阴性对照（NTC）在 QQ Plot 上实测出的假阳性失控对比', (), CORAL)
    xp, yp = axes(s, 178, 350, 245, 116, [0, 2, 4], [0, 4, 8], 4.5, 9.0, '理论期望 -log10(p)', '实测假阳 -log10(p)', xmin=0)
    diag = [(0, 0), (4, 4)]
    wilc = [(0, 0), (1, 1.5), (2, 3.8), (3, 6.2), (4, 8.3)]
    scep = [(0, 0), (1, 1.0), (2, 2.05), (3, 3.0), (4, 4.1)]
    s.poly([(xp(x), yp(y)) for x, y in diag], MUTED, 1.5, stroke_dasharray='5 4')
    s.poly([(xp(x), yp(y)) for x, y in wilc], CORAL, 3)
    s.poly([(xp(x), yp(y)) for x, y in scep], TEAL, 3)
    key(s, 455, 382, 'Wilcoxon/NB (严重失控)', CORAL)
    key(s, 455, 418, 'SCEPTRE (紧贴零校准)', TEAL)

    smart_card(s, 78, 572, 678, 224, SKY, '混杂伪关联是如何悄无声息伪造出来的？',
               ('• 在同一个单细胞液滴里：反转录酶效率更高、囊泡裂解更好的高质液滴总计 `UMI` 高，',
                '  同时导致这个液滴顺便抓出更多拷贝 `sgRNA` 读段；',
                '• 若简单切分“拿到了 sgRNA” vs “没拿”做组间秩和比较，实际上在拿高质深度细胞跟',
                '  低质浅测细胞比所有基因，连随机 NTC 都全面飙升虚低 `p` 值！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, 'SCEPTRE（Barry et al., Genome Biol 2021）两大不对称优势',
               ('1. **不假定基因分布模型**：对单细胞高度零膨胀稀疏基因计数完全免去强套参数分布风险；',
                '2. **条件置换保协变量校准**：先借逻辑回归拟合每颗细胞基于总 UMI、线粒体% 与测序',
                '   通道检出 sgRNA 的条件概率 $\\hat{p}_i$，再按此精确倾向概率高速置换生成稳健零分布！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '工程实战避坑清单：必看 Negative Control QQ-Plot',
               ('• 永远不要只汇报正向靶点 Manhattan/Volcano 图——任何单细胞 CRISPR 筛选报告都必须附带“全部 NTC 阴性对照的 QQ Plot 校准检验图”！',), MUTED)

    s.foot('Barry et al., Genome Biology 2021 (SCEPTRE conditional resampling permutation eliminates technical confounding).')
    return s.save(dict(
        sceptre_ref='Barry et al., Genome Biol 2021',
        calibration_diagnostic='NTC QQ-Plot y=x',
        confounders=['Total UMI depth', 'Mitochondrial pct', 'Batch'],
    ))


FIGURES = [
    cnv_dsb_bias,
    crisprcleanr_vs_chronos,
    depmap_gene_effect,
    cropseq_vs_direct,
    mixscape_gmm,
    sceptre_calibration,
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
