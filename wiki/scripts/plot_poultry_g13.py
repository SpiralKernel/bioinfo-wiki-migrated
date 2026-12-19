#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 13 Subdomain 01."""

from argparse import ArgumentParser
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, SVG as StructSVG, axes, center, pair,
)

OUT = ROOT / '13-蛋鸡遗传育种与生信实战/assets'


class PoultrySVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def macro_micro_recomb():
    s = PoultrySVG('13-01-chicken-macro-micro-recombination.svg',
                   '鸡 2n=78 核型分级：宏染色体与微/点染色体重组率及 LD 尺度剪刀差',
                   '蛋鸡基因组约 1.05 Gb 分装于 38 对常染色体 + ZW；chr11–38 微染色体具备高 GC 50–65% 与 5–15+ cM/Mb 重组率', 920)
    pair(s, 678,
         ('鸡三大染色体阶梯物理 vs 遗传尺度差异', 'chr1 (~196 Mb) vs 微染色体 (<20 Mb) 却必做 ≥1 次交叉'),
         ('生信滑窗与芯片质控分层设定准则', '严禁把哺乳动物统一 50 kb 滑窗和 HWE 硬塞给微染色体'))

    smart_table(s, (78, 224, 466, 756), 270, 68,
                ('染色体阶梯', '物理尺寸与 GC 特征', '平均重组率与 LD 衰减规律'),
                [('宏染色体 chr1–5', '50–196 Mb；GC ~40%', '1–3 cM/Mb；LD 可延上百 kb'),
                 ('中染色体 chr6–10', '20–40 Mb；GC ~42–46%', '3–6 cM/Mb；过渡型 LD 衰减'),
                 ('微/点 chr11–38', '<20 Mb；GC 50–65%+', '5–15+ cM/Mb；几 kb 急速衰减')],
                color=BLUE, highlights=(0, 2), font_size=15)

    smart_card(s, 78, 560, 678, 122, MINT, '为什么微染色体体积极小却必须经历至少 1 次交叉互换？',
               ('减数分裂染色体正确分离的物理张力门槛决定每条染色体至少发生 1 次交叉；物理越短，单位 Mb 重组倍数越大！',), TEAL)
    smart_card(s, 78, 696, 678, 118, PALE, '高基因密度宝库',
               ('微染色体仅占总基因组约三成体积，却密集承载了大量高 GC 看家基因、免疫簇及微效产蛋调控位点。',), INK)

    smart_card(s, 842, 266, 678, 174, ROSE, '陷阱 1：拿宏染色体 50 kb 固定间距去裁剪微染色体 SNP',
               ('微染色体本来就重组极快，若按统一长物理窗跑 LD prune（如 r²>0.2）或滑窗扫描选择，',
                '微染色体会被剃成稀疏荒漠，直接漏检真正紧邻的产蛋/壳质因果高峰！'), CORAL)
    smart_card(s, 842, 458, 678, 174, SKY, '纠正策略：按遗传图距（cM）配置芯片密度与滑窗宽度',
               ('设计蛋鸡育种芯片时务必在微染色体分配更高物理 SNP 密度（点/Mb 显著高于 chr1）；',
                'GWAS/选择信号按 macro/inter/micro 分三档设画窗与覆盖质控基线。'), BLUE)
    smart_card(s, 842, 650, 678, 164, SAND, '测序 GC 偏倚检查注意',
               ('全基因组覆盖质控须拆开三档画图，绝不把 60% GC 点染色体的轻微扩增波动误删为缺失 CNV。',), GOLD_INK)

    s.foot('家鸡核型 2n=78 (~1.05 Gb, 38 常染色体 + ZW)；微染色体重组梯度见国际鸡基因组物理遗传图谱共识。')
    return s.save(dict(
        genome_gb=1.05, diploid_2n=78, autosome_pairs=38,
        macro_recomb_cm_mb=[1, 3], micro_recomb_cm_mb=[5, 15], micro_gc_pct=[50, 65],
    ))


def grcg7w_ggswu1():
    s = PoultrySVG('13-01-grcg7w-and-ggswu1-t2t-dots.svg',
                   '蛋鸡参考基因组演进：GRCg7w 白来航参考与 GGswu1 T2T 找回 6 条点染色体',
                   'GRCg7w 贴合白壳蛋鸡父系；Huang 等 (PNAS 2023) 胡须鸡 GGswu1 补全 6 条失踪微/点染色体并揭开失踪基因之谜', 920)
    pair(s, 678,
         ('从 GRCg6a 到 GRCg7w / GRCg7b 双亲分相基准', '白来航父本 GRCg7w 极适合蛋鸡比对，但原生缺 chrW！'),
         ('GGswu1 胡须鸡 T2T 突破（PNAS 2023）', '补齐 chr16 等 6 条点染色体，证伪鸟类基因大面积丢失'))

    smart_table(s, (78, 224, 486, 756), 270, 64,
                ('参考版本', '来源品系与核心特性', '蛋鸡分析选型与注意事项'),
                [('GRCg6a (2018)', '红原鸡母本旧组装多碎片缺口', '微染色体大量丢失；老 QTL 需 Liftoff 迁'),
                 ('GRCg7b (2021)', '肉鸡母本（bGalGal1 主参考）', '含完整 ZW 序列；NCBI/Ensembl 主线基准'),
                 ('GRCg7w (2021)', '白来航蛋鸡父系（ZZ 雄株）', '极贴合蛋鸡插入结构，但须补配 W 再测母鸡'),
                 ('GGswu1 (2023)', '中国胡须鸡近完整 T2T 组装', '新补全 6 条点染色体与密集端粒着丝粒')],
                color=TEAL, highlights=(2, 3), font_size=15)

    smart_card(s, 78, 608, 678, 206, ROSE, '致命选库失误：直接拿原生 GRCg7w 跑母鸡（ZW）测序或 RNA-seq',
               ('由于 GRCg7w 源自白来航父本分相单倍体，其官方 FASTA 原生没有 chrW 序列！',
                '若直接比对含母鸡样本，W 上同源读段（如 HINTW/ATP5A1W）会被强吸至 chrZ 伪造假杂合与假表达。'), CORAL)

    smart_card(s, 842, 266, 678, 174, MINT, '科学悬案破案：所谓的“鸟类失踪基因（Avian missing genes）”去哪了？',
               ('早年拿人类对比 GRCg6a 总觉得鸡神秘丢失了几百个必需看家基因；',
                'GGswu1 用超长 HiFi + ONT 一次性把 6 条长期缺席的高 GC 点染色体拼出后，大量基因重现天日！'), TEAL)
    smart_card(s, 842, 458, 678, 174, SKY, '微点染色体高频扩增序列真相',
               ('新解锁的点染色体不仅含看家必需蛋白基因，更分布着成串扩增的嗅觉受体簇、精巢偏向簇及 chr16 MHC 关键免疫区。',), BLUE)
    smart_card(s, 842, 650, 678, 164, SAND, '老文献坐标转移规范',
               ('把 Galgal5/GRCg6a 的产蛋与蛋品质 QTL 搬到 GRCg7b/w 时，对准序列注释用 Liftoff 重投，严防坐标链向错位。',), GOLD_INK)

    s.foot('Reference: GRCg7b (GCA_016699485.1), GRCg7w (GCA_016700215.2); Huang et al., PNAS 2023 (GGswu1)。')
    return s.save(dict(
        assemblies=['GRCg6a', 'GRCg7b', 'GRCg7w', 'GGswu1'],
        ggswu1_recovered_dot_chromosomes=6,
        grcg7w_missing_chrW=True,
    ))


def zw_incomplete_dosage():
    s = PoultrySVG('13-02-avian-zw-incomplete-dosage.svg',
                   '鸟类 ZZ/ZW 性染色体：缺乏全局 Z 失活导致的不完全斑块式剂量补偿',
                   '与人鼠 X 失活完全不同，公鸡双 Z 均活跃令 M:F ≈ 1.2–1.5×；仅于 MHM 区与局部敏感基因存在基因级补偿', 920)
    pair(s, 678,
         ('M:F 整体转录比（1.2–1.5×）vs 雌鸡 Z:A 失衡（0.5–0.7）', '全染色体不均等补偿是蛋鸡转录与 GWAS 独有底色'),
         ('局部补偿机制与 W 染色体演化残存功能簇', 'chrZp 上 MHM 非编码调控与 W 回文 HINTW 家族'))

    smart_card(s, 78, 266, 678, 286, SKY, '核心基因表达倍数对比（常染色体 vs 鸡 chrZ vs 人 chrX）', (), BLUE)
    xp, yp = axes(s, 190, 348, 450, 114, (), [0.0, 1.0, 1.5], 3.4, 1.8, '', '中位转录比 (M:F)', xmin=0)
    s.rect(xp(0.7) - 36, yp(1.0), 72, yp(0) - yp(1.0), TEAL, r=4)
    center(s, xp(0.7), yp(1.0) - 10, '1.0×', 15, TEAL, 700)
    center(s, xp(0.7), yp(0) + 22, '常染色体', 15, INK, 700)
    s.rect(xp(1.7) - 36, yp(1.0), 72, yp(0) - yp(1.0), BLUE, r=4)
    center(s, xp(1.7), yp(1.0) - 10, '1.0× (X失活)', 15, BLUE, 700)
    center(s, xp(1.7), yp(0) + 22, '哺乳类 X', 15, INK, 700)
    s.rect(xp(2.7) - 36, yp(1.38), 72, yp(0) - yp(1.38), CORAL, r=4)
    center(s, xp(2.7), yp(1.38) - 10, '1.2–1.5×', 15, CORAL, 700)
    center(s, xp(2.7), yp(0) + 22, '鸡 chrZ', 15, INK, 700)

    smart_card(s, 78, 568, 678, 120, SAND, '雌鸡单条 Z 相对于常染色体的全局比例（Z:A ♀）',
               ('母鸡（ZW）Z 染色体平均表达水平仅约为常染色体的 0.5–0.7 倍，并未发生全染色体翻倍补偿！',), GOLD_INK)
    smart_card(s, 78, 702, 678, 112, PALE, '蛋白质组缓冲效应',
               ('部分关键剂量敏感基因会在翻译速率与蛋白降解端进行额外微调，因此蛋白雌雄差通常略小于 mRNA。',), MUTED)

    smart_card(s, 842, 266, 678, 174, MINT, '斑块式补偿核心地标：MHM（雄性高甲基化区，chrZp）',
               ('在 ZZ 公鸡中 MHM 区高度甲基化沉默；在 ZW 母鸡中低甲基化活跃转录 lncRNA，',
                '诱导周边邻近一小簇基因实现局部 1:1 剂量均衡。'), TEAL)
    smart_card(s, 842, 458, 678, 174, SKY, '鸡 W 染色体并非绝对空壳：回文基因家族 HINTW 与性腺开关',
               ('W 浓缩残余 <10 Mb 骨架中扩增保留了多拷贝 HINTW，并与 Z 连锁呈剂量效应的雄性核心睾丸开关',
                'DMRT1、卵巢通道 FOXL2 共筑鸟类性别决定的精密网络。'), BLUE)
    smart_card(s, 842, 650, 678, 164, ROSE, '蛋鸡伴性遗传独有天然红利',
               ('母鸡（ZW）对 chrZ 完全直显（无隐性杂合掩蔽），令慢羽 K、银羽 S 与受限排卵 VLDLR 等性状极其犀利！',), CORAL)

    s.foot('M:F (Z) ~ 1.2–1.5x；Z:A (ZW) ~ 0.5–0.7；文献见 Ellegren / Mank / Itoh 鸟类性染色体剂量补偿经典研究。')
    return s.save(dict(
        male_karyotype='ZZ', female_karyotype='ZW',
        z_mf_ratio_range=[1.2, 1.5], female_za_ratio=[0.5, 0.7],
        landmarks=['MHM (chrZp)', 'HINTW (chrW)', 'DMRT1 (chrZ)'],
    ))


def chrz_haploid_vcf():
    s = PoultrySVG('13-02-chrz-haploid-vcf-and-sex-de.svg',
                   '鸡 chrZ 生信防坑流：母鸡 0.5× 半倍体 VCF 过滤、Sex Check 与混性别 DE',
                   '直接用二倍体默认 HWE 筛选母鸡 chrZ 会剃光全部变异；混性别差异表达不加性别协变量整条 Z 立刻全线假阳性', 920)
    pair(s, 678,
         ('DNA 层面：chrZ 半倍体倍性 Call 变与性别质控核对', '公鸡深度 1.0× 有正常杂合；母鸡 0.5× 近零杂合且高覆盖 W'),
         ('转录组 / GWAS / GRM 层面：隔离性别剂量混淆', '设 --chr-set 38 与 ~ sex + group 防Z基因霸屏假差异'))

    smart_table(s, (78, 238, 496, 756), 270, 68,
                ('核心环节', '误套哺乳类流程事故', '蛋鸡专有合规处理模板'),
                [('母鸡 chrZ SNP', '默认二倍体导致 HWE 剃光', '母鸡 non-PAR 用 -ploidy 1；仅用公鸡测 HWE'),
                 ('PLINK/GRM 阵', 'chrZ 未声明致方差矩阵失真', '加 --chr-set 38，母鸡 chrZ 编码 {0, 1}'),
                 ('混性别 RNA-seq', 'Top50 DE 基因被 chrZ 霸榜', '强制 ~ sex + phenotype 或仅分析纯母鸡'),
                 ('采样登记质检', '混入错标公母样品拉歪 GWAS', '算 chrZ/常染深度比（0.5 vs 1.0）秒剔错标')],
                color=BLUE, highlights=(0, 2), font_size=15)

    smart_card(s, 78, 608, 678, 206, ROSE, '为什么牧场蛋鸡采样千万要做第一步 Sex Check？',
               ('鸡只幼龄外貌极近且动辄万只采样，偶发公雏错录为母鸡若带入产蛋零表型或混入纯母鸡组，',
                '凭借 chrZ 实测深度（0.5× vs 1.0×）或芯片 chrZ 杂合率分布可在 5 分钟内精确清洗 100% 错录个体。'), CORAL)

    steps = [
        (268, 126, SKY, BLUE, 'Step 1：WGS 深度与芯片杂合率分离检验',
         ('计算每只鸡 chrZ 平均深度 / chr1–5 深度，连同 chrW 比对读段比例联合裁定基因型性别。',)),
        (412, 126, MINT, TEAL, 'Step 2：非伪常染色体区（non-PAR chrZ）拆倍体分型',
         ('GATK 对公鸡 -ploidy 2、母鸡 -ploidy 1 独立调用 gVCF，随后再统一跨性别联合分型合并。',)),
        (556, 126, SAND, GOLD_INK, 'Step 3：GWAS / GBLUP 构建独立 chrZ 关联分量',
         ('在产蛋等母鸡限性性状中把母鸡 chrZ 作单倍体剂量注入模型；公母共同性状（抗病/生长）须控性别主效。',)),
        (698, 116, PALE, MUTED, 'Step 4：防 W 读段吸附污染',
         ('比对索引绝对禁止只用单 Z 缺 W 的组装去帖母鸡测序文件，确保 W-特异性同源序列安全落盘。',)),
    ]
    for top, h, fill, ink, title, lines in steps:
        smart_card(s, 842, top, 678, h, fill, title, lines, ink)

    s.foot('PLINK 鸡常染色体标志：--chr-set 38；母鸡非 PAR chrZ 覆盖约 0.5×，实测杂合率趋近于 0。')
    return s.save(dict(
        plink_chr_set=38,
        female_chrz_depth_ratio=0.5, male_chrz_depth_ratio=1.0,
        safeguards=['Sex Check depth/het', '-ploidy 1 non-PAR female', '~ sex + group design'],
    ))


def chicken_domestication():
    s = PoultrySVG('13-03-chicken-domestication-spadiceus.svg',
                   '家鸡驯化谱系（863 基因组）：红原鸡起源与现代蛋鸡三大遗传脉络',
                   'Wang 等 (Cell Res 2020) 定锚云南–缅甸–泰北红原鸡 Gallus gallus spadiceus 为主驯化祖先，渗入灰原鸡 BCDO2 黄皮', 920)
    pair(s, 678,
         ('863 份全基因组揭示驯化单一起点与后续种间渗入', 'G. g. spadiceus 初次驯化 → 南亚/东南亚杂交吸收 BCDO2 等性状'),
         ('现代蛋鸡三大血统：白来航 vs 褐壳系 vs 中国地方鸡', '闭锁程度、LD 长度与产蛋性能分化决定芯片与 GWAS 策略'))

    smart_card(s, 78, 266, 678, 174, MINT, '野生祖先定锚：Gallus gallus spadiceus（Wang 等, Cell Res 2020）',
               ('全基因组系统发育证实家鸡最初驯化自分布于中国云南西南部、缅甸与泰国北部的红原鸡亚种 spadiceus；',
                '后随迁徙同周边红原鸡其他亚种及近缘野鸡发生连续混合渐渗。'), TEAL)
    smart_card(s, 78, 458, 678, 174, SKY, '跨物种渗入名场面：灰原鸡（G. sonneratii）贡献 BCDO2 黄皮肤',
               ('现代商业蛋鸡与黄羽鸡极具标志性的黄色皮肤/胫色并非红原鸡原生突变，而是源自野生灰原鸡的顺式',
                '调控变异：导致皮肤组织特异性下调 BCDO2 酶，令膳食类胡萝卜素显色沉积（Eriksson 2008）。'), BLUE)
    smart_card(s, 78, 650, 678, 164, PALE, '生信群遗警示',
               ('研究地方鸡“驯化选择信号（Sweeps）”时务必纳入多地域野生红原鸡 G. g. spadiceus 群体做对立参考基线！',), MUTED)

    smart_table(s, (842, 1018, 1254, 1520), 270, 74,
                ('蛋鸡血统分支', '典型代表品种', '遗传结构与生信核心特征'),
                [('地中海白壳系', '白来航 White Leghorn', '极强闭锁；极低 Ne；长 ROH；LD 高；无抱窝'),
                 ('重型褐壳纯系', '罗岛红 / 洛克品种', '较高体维；耐非笼养；常作褐/粉壳蛋配套系'),
                 ('中国地方蛋鸡', '仙居/东乡绿壳/乌骨', '多样性极高；LD 极快衰减；富含特殊质量变异')],
                color=BLUE, highlights=(0, 2), font_size=15)

    smart_card(s, 842, 588, 678, 226, SAND, '跨血统整合 GWAS 的常见谬误：忽略品种祖先混杂（Admixture）',
               ('若直接把白来航、褐壳品系与地方绿壳鸡直接混合做全基因组关联却未严控 PCA 前 5–10 维主成分或 GRM：',
                '所有区分白壳 vs 地方鸡的驯化固定差异（如黄皮 BCDO2、羽色位点）会全部冒充产蛋关联假峰！',), GOLD_INK)

    s.foot('Wang et al., Cell Res 2020 (863 基因组, G. g. spadiceus); Eriksson et al., PLoS Genet 2008 (BCDO2)。')
    return s.save(dict(
        wang_2020_genomes=863,
        primary_ancestor='Gallus gallus spadiceus',
        bcdo2_introgression_donor='Gallus sonneratii (Grey junglefowl)',
        layer_lineages=['White Leghorn', 'Brown-egg (RIR/Rock)', 'Chinese indigenous layers'],
    ))


def layer_chips_imputation():
    s = PoultrySVG('13-03-layer-snp-chips-imputation-ne.svg',
                   '蛋鸡分型与纯系质控：600K / 国产 55K 芯片、1× 低深度填补与纯系低 Ne 规则',
                   '商业纯系有效群体 Ne 常仅 40–100；1× lcWGS 配 GLIMPSE2/STITCH 可实现 >98% 填补精度并消除芯片确认偏倚', 920)
    pair(s, 678,
         ('蛋鸡分型平台选择：600K vs 55K vs 1× 低深度填补', '兼具百万级精细分辨率与规模化万只级育种成本压控'),
         ('商业闭锁蛋鸡纯系群（Ne=40–100）质控修正红线', '分长短片段监控 ROH 与放宽极严 HWE 避免误删强选育位点'))

    smart_table(s, (78, 226, 474, 756), 270, 68,
                ('基因分型策略', '核心代表与规格', '优势与蛋鸡工程避坑点'),
                [('高密度芯片', 'Affymetrix 600K (Kranis 2013)', '精细 GWAS 基准；对中国地方鸡有确认偏倚'),
                 ('国产定制芯片', '中芯一号 55K 等育种面板', '兼顾本土地方鸡与商业位点，性价高适配 GBLUP'),
                 ('1× 测序+填补', '0.5–1× WGS + STITCH/GLIMPSE2', '无偏倚得千万 SNP，纯系填补准确率常 >98%')],
                color=TEAL, highlights=(0, 2), font_size=15)

    smart_card(s, 78, 560, 678, 254, MINT, '商业蛋鸡“1× 低深度测序 + 面板填补”为什么格外精准（>98%）？',
               ('1. 商业纯系有效群体规模小（Ne ≈ 40–100），群体里活跃的长段共有单倍型种类极其有限；',
                '2. 若拥有该纯系主要老祖宗公鸡的 20× 高深度核心面板，用 GLIMPSE2 / Beagle5 仅需 0.5×–1× 读段就能',
                '   几乎无差错还原全套数百万位点！如无高深面板则可凭借大群样本运行 STITCH 自推单倍型填补。'), TEAL)

    smart_card(s, 842, 266, 678, 174, ROSE, '质控坑 1：把人类 HWE p < 1e-4 严规硬套在闭锁蛋鸡纯系上',
               ('商业蛋鸡经过数十代极强单向产蛋选育与漂变，真实高产或免疫位点自然略微偏离哈迪–温伯格平衡；',
                '强行设严阈值会误删选育目标核心区！商业纯系应放宽至 1e-6 至 1e-8（优先剥除母鸡 chrZ 后执行）。'), CORAL)
    smart_card(s, 842, 458, 678, 174, SAND, '质控坑 2：只报一个模糊 F_ROH 均值忽略长短片段拆分',
               ('来航纯系整体 ROH 动辄 15%–25%，真正威胁近期育种场活力的是 > 8–10 Mb 长段近期近交 ROH；',
                '分出 1–2 Mb（历史瓶颈）与 >8 Mb（近期亲配）是 OCS 配种预警的关键。'), GOLD_INK)
    smart_card(s, 842, 650, 678, 164, SKY, '填补后门控指标（DR2 / INFO ≥ 0.8）',
               ('任何低深度填补流入 GWAS/GBLUP 前须剔除 DR2 < 0.8 与跨性别错误混填的 chrZ 假位点。',), BLUE)

    s.foot('Affymetrix 600K 见 Kranis et al., BMC Genomics 2013; 低深度填补精准度依赖纯系真实单倍型库厚度。')
    return s.save(dict(
        platforms=['Affymetrix Axiom 600K', 'Chinese 55K', '1x lcWGS + GLIMPSE2/STITCH'],
        imputation_accuracy_pct=98,
        pureline_ne_range=[40, 100],
    ))


FIGURES = (
    macro_micro_recomb,
    grcg7w_ggswu1,
    zw_incomplete_dosage,
    chrz_haploid_vcf,
    chicken_domestication,
    layer_chips_imputation,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='poultry-g13-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
