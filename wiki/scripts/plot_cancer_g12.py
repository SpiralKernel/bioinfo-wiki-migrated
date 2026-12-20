#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 21 Chapters 01–02."""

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

OUT = ROOT / '21-肿瘤体细胞基因组与精准肿瘤/assets'


class CancerSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def mutect2_contam():
    s = CancerSVG('21-01-mutect2-somatic-vs-germline-contamination.svg',
                  'Mutect2（Cibulskis 2013）体细胞似然比 TLOD 与样本交叉污染防线',
                  'HaplotypeCaller仅抓0/50/100%种系位点而漏失低频亚克隆；Mutect2配对Normal算TLOD捕获1-5%突变，用CalculateContamination封杀1-2%样本混杂假阳', 920)
    pair(s, 678,
         ('遗传病 HaplotypeCaller 失明 vs Mutect2 体细胞 TLOD', '癌组织常呈 VAF 2–15% 亚克隆偏态；Mutect2 放开频率预设安全抓捕'),
         ('仅 1–2% 跨人污染即可批发出几千个“低频假体细胞突变”', '必跑 CalculateContamination 与 CrosscheckFingerprints 严查混样换管'))

    smart_card(s, 78, 266, 678, 286, SKY, '样本混入 2% 外人 DNA 如何在 VAF 谱上造出几千条假阳性？', (), BLUE)
    xp, yp = axes(s, 178, 350, 245, 116, [0, 0.25, 0.5, 1.0], [0, 50, 100], 1.1, 112, '肿瘤测序等位频率 VAF', '变异密度', xmin=0)
    germ = [(0.45, 18), (0.50, 92), (0.55, 16)]
    cont = [(0.01, 20), (0.02, 86), (0.04, 14)]
    s.poly([(xp(x), yp(y)) for x, y in germ], MUTED, 2.8)
    s.poly([(xp(x), yp(y)) for x, y in cont], CORAL, 3)
    key(s, 455, 382, '外人 2% SNP假峰!', CORAL)
    key(s, 455, 418, '自身 50% 杂合峰', MUTED)

    smart_card(s, 78, 572, 678, 224, MINT, 'Mutect2 + GATK 必跑防污染与混管校验三件套',
               ('1. GetPileupSummaries + CalculateContamination：追踪人群常见纯合背景出现的一致 1–2% 异常抬升；',
                '2. CrosscheckFingerprints：在配对跑前校验 Tumor 与 Normal 绝对来自同一个体患者；',
                '3. FilterMutectCalls：将估算污染率纳入后验过滤压杀所有落在污染频段上的 gnomAD 假点！'), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, 'Mutect2（Cibulskis et al., Nat Biotechnol 2013）核心双指标',
               ('• **TLOD**（Tumor Log-Odds）：支持肿瘤体细胞存在真实可变等位基因（相对纯粹测序报错）的对数优势比；',
                '• **NLOD**：证明匹配正常白细胞确实不带种系多态的信心分（需谨防重度循环瘤血 `TiN` 污染正常血！）。'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, '深层肿瘤“Normal 血混入微量 Tumor” (TiN) 反杀陷阱',
               ('• 在白血病或超高负荷晚癌患者中，正常对照外周血往往掺进几颗真肿瘤突变读段，需留心 DeTiN 检查防强致癌热点错滤！',), MUTED)

    s.foot('Cibulskis et al., Nat Biotechnol 2013 (MuTect); GATK CalculateContamination & CrosscheckFingerprints.')
    return s.save(dict(
        mutect_ref='Cibulskis et al., Nat Biotechnol 2013',
        low_vaf_pct=[1, 5],
        contamination_trap_pct=[1, 2],
    ))


def ffpe_orientation():
    s = CancerSVG('21-01-ffpe-deamination-8oxog-orientation-bias.svg',
                  'FFPE 石蜡脱氨（C>T）与 8-oxoG（C>A）单链方向偏倚及 EM 过滤',
                  'FFPE脱氨与超声8-oxoG均只伤及DNA单链，导致PCR读段在F1R2与F2R1间呈现极度单边偏斜；LearnReadOrientationModel借EM模型清洗', 920)
    pair(s, 678,
         ('物理真突变：双螺旋互补两链兼备，F1R2 / F2R1 各半', '活细胞长期固化改变同时印在正反链上，建库读段朝向均匀对称'),
         ('化学/物理单链假伤：F1R2 与 F2R1 极端单边倾斜', 'FFPE C>U(T) 脱氨与超声 8-oxoG(C>A) 仅存单一单链，EM 模型抓原形！'))

    smart_card(s, 78, 266, 678, 286, ROSE, '双端读段方向比例对比：真正体细胞突变 vs 单链 FFPE / 8-oxoG 损伤', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0, 70, 125], 2.5, 136, '突变支持读段来源特征对比', 'F1R2 单侧方向垄断比例 %', xmin=0)
    for x0, val, fill, lbl in [(0.7, 50, TEAL, '真双链突变 (~50% 对称)'), (1.7, 98, CORAL, 'FFPE / 8-oxoG (95-100%单边!)')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, '两大高频实验来源单链诱变机理（Costello et al., NAR 2013）',
               ('• **FFPE 石蜡包埋老化（`C>T / G>A`）**：福尔马林与酸性水环境引起胞嘧啶去氨基变尿嘧啶（U）；',
                '• **高频声波打断（`8-oxoG`, `C>A / G>T`）**：空气氧化鸟嘌呤为 8-氧代鸟嘌呤与腺嘌呤错配；',
                '• 这些只改单条链的破损在低频 `VAF 1%–8%` 上数量庞大，不加去除将全面污染 TMB！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, 'GATK LearnReadOrientationModel 破案流程',
               ('1. Mutect2 添加 `--f1r2-tar-gz f1r2.tar.gz` 按全部三联体上下文收集方向计数；',
                '2. 运行 **`LearnReadOrientationModel`** 利用期望最大化（EM）推断本份切片专属损伤率；',
                '3. FilterMutectCalls 标记 `orientation` 过滤假阳性，大幅收净石蜡包埋样本噪音！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '为什么在建库时用 UDG 尿嘧啶糖基化酶预处理可物理减少 FFPE 损伤？',
               ('• 在湿实验环节加入 UDG 提前切碎已经变质的尿嘧啶碱基可斩除部分陈旧脱氨链，但对高氧化损伤仍需依赖生信 F1R2 方向防线！',), MUTED)

    s.foot('Costello et al., Nucleic Acids Res 2013 (8-oxoG F1R2/F2R1 bias); GATK LearnReadOrientationModel EM.')
    return s.save(dict(
        artifact_ref='Costello et al., Nucleic Acids Res 2013',
        ffpe_signature='C>T / G>A',
        oxog_signature='C>A / G>T',
        filter_step='LearnReadOrientationModel',
    ))


def pon_and_tumor_only():
    s = CancerSVG('21-01-panel-of-normals-and-tumor-only-traps.svg',
                  'Panel of Normals (≥40 例 PoN) 黑斑剔除与 Tumor-Only 私有种系漏网陷阱',
                  '同平台捕获探针或比对黑洞只在深测肿瘤里显露系统伪影，须用40+同工艺正常组PoN拦截；缺乏配对正常血的Tumor-Only模式永远滤不净私有罕见SNP', 920)
    pair(s, 678,
         ('为何有配对 Normal 还要建 ≥ 40 例同工艺 PoN？', '肿瘤常测得比对照深数倍（150× vs 40×），同系统比对假象在肿瘤更易露头'),
         ('无正常对照 Tumor-Only：gnomAD 拦不住私有罕见良性 SNP', '即便剔掉常见人群 AF>1e-3 多态，每人仍有数百个独家种系单倍型漏进榜单'))

    smart_card(s, 78, 266, 678, 252, SKY, 'Panel of Normals (PoN) 的唯一不可替代性',
               ('• 用 **`≥ 40` 例同建库试剂盒、同测序平台、同参考基因组** 的健康个体正常样品单跑 Mutect2；',
                '• 利用 CreateSomaticPanelOfNormals 汇总那些高概率固定出现在特定位置的人工比对',
                '  假点或复杂同源假基因错配坐标黑名单，在检验病人样本时一网打尽系统坐标假影！'), BLUE)

    smart_card(s, 78, 538, 678, 258, ROSE, 'Tumor-Only（缺失患者配对正常血）三大高风险隐患',
               ('1. 即使比完 `gnomAD`（`AF > 10⁻⁴–10⁻³`），患者自身几百颗跨世代罕见私有种系',
                '   SNP 依然伪装在 **`VAF ≈ 0.50` / `1.00`** 中无法去除；',
                '2. 直接拿无配对原始计数计算 **`TMB`** 会导致大量亚裔或小众族群被系统错高估！'), CORAL)

    smart_card(s, 842, 266, 678, 286, SAND, '配对检测 vs Tumor-Only 在临床假体细胞残余率比较', (), GOLD_INK)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 200, 420], 2.5, 450, '外显子WES流程对照配置对比', '遗留稀有私有种系假计数(个)', xmin=0)
    for x0, val, fill, lbl in [(0.7, 320, CORAL, 'Tumor-Only+gnomAD (~320!)'), (1.7, 4, TEAL, '配对 Normal+PoN (<5)')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 842, 572, 678, 224, MINT, '无正常血实操补救边界（SGZ 算法与仅报截短/热点）',
               ('• 确无 Normal 血时，需依赖纯度拷数模型反推 VAF 处于杂合平台带的位点，或仅作靶向已知体细胞热点及截短突变提示！',), TEAL)

    s.foot('GATK Best Practices: >=40 same-tech samples for PoN; Private germline SNPs inflate Tumor-Only TMB.')
    return s.save(dict(
        pon_min_samples=40,
        gnomad_af_bounds=[1e-4, 1e-3],
        tumor_only_risk='Private germline SNPs & TMB inflation',
    ))


def ascat_purple():
    s = CancerSVG('21-02-ascat-purple-purity-ploidy-baf-logr.svg',
                  'ASCAT（Van Loo 2010）与 PURPLE（Priestley 2019）：BAF + LogR 定纯度倍性',
                  '单看测序深度LogR完全看不出整倍体WGD与拷贝中性LOH；必须结合种系杂合位点BAF分离偏离度搜索格点，PURPLE结合GRIDSS断点稳破15-20%低纯度', 920)
    pair(s, 678,
         ('仅看测序深度 LogR 的盲区：2+2 四倍体与 cnLOH(2+0) 归零', '文库深度整体按均值归一后，WGD 全加倍和 2+0 均显示 LogR = 0！'),
         ('ASCAT / PURPLE 双维解密：BAF 镜像分裂度 + 整数格点惩罚', 'PURPLE 更整合 GRIDSS 结构断点与体细胞 VAF 峰破高倍性简并歧义'))

    smart_card(s, 78, 266, 678, 286, SKY, '高纯度 (80%) vs 低纯度 (30%) 下单臂缺失 1+0 的杂合 BAF 分裂距离', (), BLUE)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0, 0.28, 0.56], 2.5, 0.64, '单拷贝缺失区间 (1+0) 等位分布', '杂合 BAF 两条带偏移', xmin=0)
    for x0, val, fill, lbl in [(0.7, 0.42, TEAL, '高纯度80%: 带离至 0.17/0.83'), (1.7, 0.18, GOLD_INK, '低纯度30%: 缩紧至 0.41/0.59')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, MINT, 'ASCAT（Van Loo et al., PNAS 2010）整数格点扫描核心思路',
               ('• 对给定一组候选（纯度 $\\rho$, 倍性 $\\psi$），计算所有染色体段推断的绝对等位拷数 $(n_A, n_B)$；',
                '• 最优真解的标志是全基因组大段区间精准紧紧贴靠整数 `(1,1), (1,0), (2,0), (2,2)` 而无半整数碎漂！'), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, 'PURPLE（Hartwig / Priestley 2019）如何完胜纯拷贝算法？',
               ('• 引入配对 **GRIDSS 结构变异精确断点** 把片段台阶划严实（零错段拖影）；',
                '• 同时把已知体细胞 SNV 的 **实测 VAF 主峰值分布** 纳入倍性解评估打分，彻底告别',
                '  常规纯深算法把“二倍体”误翻成“四倍体+减半纯度”的典型数学对称简并死穴！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, '低纯度底线红线警告（< 15%–20%）',
               ('• 一旦样本肿瘤真实纯度跌破 15%–20%，由于间质 80% 以上信号死死把 BAF 拖回 0.5 中线且覆盖信噪崩塌，任何单靠 WGS CNV 模型都不应强报倍性！',), MUTED)

    s.foot('Van Loo et al., PNAS 2010 (ASCAT); Cameron / Priestley et al., Nature 2019 (PURPLE + GRIDSS).')
    return s.save(dict(
        ascat_ref='Van Loo et al., PNAS 2010',
        min_reliable_purity_pct=[15, 20],
        cnloh_state='2+0',
    ))


def vaf_to_ccf():
    s = CancerSVG('21-02-vaf-to-ccf-copynumber-correction.svg',
                  '为什么绝不可拿裸 VAF 判断主克隆？纯度与拷数还原癌症细胞分数 CCF',
                  '在纯度40%癌组织里一个所有癌细胞全携带的主克隆突变VAF仅0.20；唯有代回纯度ρ、局部总拷数CNT与拷贝多重数m方还原真实CCF≈1.0', 920)
    pair(s, 678,
         ('裸测 VAF 的大幻觉：0.20 就一定是晚期分支小克隆吗？', '错！在混有 60% 正常成纤维细胞的组织里全肿瘤主克隆恰好也是 0.20！'),
         ('CCF 公式校准还原：统一不同样本与拷贝状态的生物学主次线', 'CCF >= 0.8–1.0 为 Clonal 主干驱动（最适合做治疗/疫苗黄金靶点）'))

    smart_card(s, 78, 266, 678, 286, ROSE, '同一位点全主克隆（真实 CCF = 1.0）在不同肿瘤工况下的测出裸 VAF 悬殊！', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2, 3], [0, 0.4, 0.8], 3.3, 0.90, '全部 CCF = 1.0 主克隆在不同样本环境', '直接测得裸 VAF 读数', xmin=0)
    for x0, val, fill, lbl in [(0.55, 0.20, CORAL, 'ρ=40% 正常2n: 0.20!'), (1.55, 0.40, BLUE, 'ρ=80% 正常2n: 0.40'), (2.55, 0.67, TEAL, 'ρ=80% LOH 1+0: 0.67!')]:
        bx = xp(x0) - 26
        by = yp(val)
        s.rect(bx, by, 52, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, 'VAF → CCF 核心数学关系与多重数 (Multiplicity m) 解析',
               ('• 精确预期关系：$\\mathbb{E}(\\text{VAF}) = \\frac{\\rho \\cdot m \\cdot \\text{CCF}}{\\rho \\cdot CN_T + (1 - \\rho) \\cdot 2}$；',
                '• 举例：当肿瘤纯度 $\\rho = 0.40$、局部保持二倍体 $CN_T = 2, m = 1$ 时，主克隆 $\\text{CCF}=1.0$ 算得 $\\mathbf{0.20}$！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '全基因组加倍 (WGD, 2+2) 前后诞生突变的拷贝多重数 m 密钥',
               ('• 若该主干驱动突变**早于**四倍体翻倍发生，则随后整条染色体加倍时突变随之被拷成 **`m = 2`**；',
                '• 若它发生于 `WGD` **之后**，仅位于 4 条里的 1 条拷贝（`m = 1, CN_T = 4`），从而能巧妙',
                '  作为分子演化“时序时钟”测定体细胞危机到底是发生在全基因组加倍前还是加倍后！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '临床与生信实践红线总结',
               ('• 永远别只看 VCF 里 `AD/DP = 0.15` 就随手标注“亚克隆（Subclonal）”！必联立纯度与局域拷贝态算净 **`CCF`** 方定克隆早期与后期！',), MUTED)

    s.foot('McGranahan et al. / TRACERx (CCF = VAF*(rho*CNT + 2*(1-rho)) / (rho*m); WGD timing via m=2 vs m=1).')
    return s.save(dict(
        example_purity=0.40,
        example_vaf=0.20,
        example_ccf=1.0,
        clonal_cutoff=[0.8, 1.0],
    ))


def pyclone_vi():
    s = CancerSVG('21-02-pyclone-vi-subclonal-reconstruction.svg',
                  'PyClone-VI（Gillis & Roth, BMC Bioinform 2020）：大规模 WGS 亚克隆演化重构',
                  '初代PyClone靠慢速MCMC难撑上万WGS位点；PyClone-VI用均值场变分推断数分钟内边际化拷贝多重数聚集Clonal与Subclonal簇', 920)
    pair(s, 678,
         ('PyClone-VI（BMC Bioinform 2020）：变分推断提速百倍', '边际化局部多拷贝可能性 m，数分钟完成 PCAWG/TRACERx 全基因组聚类'),
         ('单点活检“假主克隆”警示与多点取材进化纠偏', '只在一个解剖角落取样呈现 CCF≈1.0，多灶联合聚类瞬间露出局部亚克隆真容'))

    smart_card(s, 78, 266, 678, 286, SKY, 'PyClone-VI 基于 CCF 概率聚集出的清晰“主干 vs 亚克隆分支”簇谱', (), BLUE)
    xp, yp = axes(s, 178, 350, 245, 116, [0, 0.4, 0.8, 1.0], [0, 50, 100], 1.15, 112, '癌症细胞分数 CCF 后验估计', '突变分布密度', xmin=0)
    sub = [(0.15, 8), (0.28, 62), (0.38, 24), (0.48, 6)]
    clo = [(0.84, 12), (0.96, 94), (1.02, 52)]
    s.poly([(xp(x), yp(y)) for x, y in sub], GOLD_INK, 3)
    s.poly([(xp(x), yp(y)) for x, y in clo], TEAL, 3)
    key(s, 455, 382, 'Subclonal 分支簇', GOLD_INK)
    key(s, 455, 418, 'Clonal 主干 (CCF≈1)', TEAL)

    smart_card(s, 78, 572, 678, 224, MINT, '为什么 PyClone-VI 比原始 PyClone 更契合现代大型测序队列？',
               ('• 联合平均场变分推断（Mean-field Variational Inference）彻底免去漫长 MCMC 链收敛等待；',
                '• 支持 Beta-Binomial 计分容纳测序过离散方差，并能跨单个患者的原发/转移多点空间活检联聚演化！'), TEAL)

    smart_card(s, 842, 266, 678, 252, ROSE, '多区域取材（Multi-region）拆穿“单孔假主克隆”幻觉',
               ('• 若仅取肿瘤顶部一小块穿刺孔，某只在顶部扩增占绝对优势的后期亚克隆会展现 `CCF = 1.0`；',
                '• 在 TRACERx 等多区联合建模下，一旦把底部与淋巴转移灶一并输入，那批局部“假主干”瞬间分离回落为地域专属分支！'), CORAL)

    smart_card(s, 842, 538, 678, 258, PALE, '拒绝垃圾输入：低深低纯度不要硬算亚克隆数量',
               ('• 当肿瘤纯度 `< 15–20%` 或平均覆盖 `< 40×` 时，`VAF` 统计方差跨越半个横轴，拟合出来的多个“亚克隆山峰”多半纯属二项抽取抖动伪峰！',), MUTED)

    s.foot('Gillis & Roth, BMC Bioinformatics 2020 (PyClone-VI variational inference for subclonal reconstruction).')
    return s.save(dict(
        pyclone_vi_ref='Gillis & Roth, BMC Bioinformatics 2020',
        inference_engine='Variational Inference (VI)',
        multi_region_guards='Illusion of Clonal Dominance',
    ))


FIGURES = [
    mutect2_contam,
    ffpe_orientation,
    pon_and_tumor_only,
    ascat_purple,
    vaf_to_ccf,
    pyclone_vi,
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
