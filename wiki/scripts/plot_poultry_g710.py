#!/usr/bin/env python3
"""Build eight editable teaching SVGs for Topic 13 Subdomains 03–04."""

from argparse import ArgumentParser
from pathlib import Path
import sys

sys.dont_write_bytecode = True

from plot_poultry_g13 import OUT, PoultrySVG
from plot_reading import (
    four_way_cross_rpc,
    chickengtex_and_hepatic_skew,
    nucleated_rbc_scrna,
    rooster_ssgblup,
    rfi_and_ocs,
)
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROSE,
    SAND, SKY, TEAL, axes, center, pair,
)


def ccps_boa_models():
    s = PoultrySVG('13-07-ccps-and-boa-crossbred-models.svg',
                   '跨纯杂评估双引擎：CCPS 联合模型与等位基因品系来源（BOA）分解',
                   'CCPS 用半同胞商业女儿直推纯系对商业表现育种值；BOA 凭长块单倍型定相精确标定父系 vs 母系血统源等位效应', 920)
    pair(s, 678,
         ('纯杂联合选择（CCPS）双性状矩阵模型', '用多性状协方差矩阵 Σ_PC ⊗ H 直接连接核群 P 与商业杂交群 C'),
         ('等位基因品系来源（BOA, Breed-of-Origin of Alleles）', '解决跨品系微染色体 LD 相位逆转导致混跑 GBLUP 效应抵消'))

    smart_card(s, 78, 266, 678, 198, SKY, '方案一：CCPS（Combined Crossbred & Purebred Selection）',
               ('• 数据采集设计：核心群每只候选纯系公鸡除了繁育纯系后代（测单笼精准记录 P）外，',
                '  同时取精人工授精合作系母鸡，下放到商业大鸡舍测半同胞杂交女儿群体表型（C：大笼产蛋与存活率）；',
                '• 模型直接估计 Cov(u_P, u_C) = σ_aPC ⊗ H，反算出“能最赚钱地改良商品代杂交表现的纯系育种值 û_C”！'), BLUE)
    smart_card(s, 78, 482, 678, 166, MINT, 'CCPS 工程门槛较低且见效最快',
               ('哪怕商业杂交测试鸡只做了系谱标记（无须全部买芯片分型），ssGBLUP 通过父系公鸡基因型照样能贯通信息流！',), TEAL)
    smart_card(s, 78, 666, 678, 148, PALE, '特别收益性状',
               ('在商业散养啄癖死亡率、后期 80–100 周破壳率这类 r_pc 偏低性状上效果极为显著。',), INK)

    smart_card(s, 842, 266, 678, 198, MINT, '方案二：BOA（Breed-of-Origin of Alleles）单倍型溯源矩阵',
               ('• 痛点：对四系或两系杂交母鸡基因型而言，简单写成 0 / 1 / 2 会把“父系 A 贡献的 A”和“母系 D 贡献的 A”混为一谈；',
                '• 解法：利用长区间定相与局部单倍型库比对（AlphaAssign / Beagle），将每个位点精准切分为父本源与母本源两路：',
                '  y_C = Xb + Z_P u_P + Z_M u_M + e，对应打造分系关系阵 G_BOA！'), TEAL)
    smart_card(s, 842, 482, 678, 166, SAND, '为什么 BOA 尤其适配蛋鸡？',
               ('白壳系与褐壳系、中国地方鸡间长期隔离且微染色体重组猛，普通 GBLUP 混训常常把正向和负向 LD 彼此抵消；',
                'BOA 允许同一位点在父系背景与母系背景拥有各自独立 SNP 效应权重！'), GOLD_INK)
    smart_card(s, 842, 666, 678, 148, ROSE, 'BOA 落地前提红线',
               ('必须持有纯净代表性的父母本纯系 SNP 基准单倍型库，并在商业鸡芯片上保证跨品系足够高的覆盖密度。',), CORAL)

    s.foot('CCPS 联合纯杂选择与 BOA 模型是现代跨品系商业蛋鸡和猪联合评估的主流框架。')
    return s.save(dict(
        models=['CCPS bivariate pure-cross', 'BOA phased origin GRM'],
        phasing_tools=['AlphaAssign', 'Beagle', 'FImpute'],
    ))


def chr16_mhc_and_alv():
    s = PoultrySVG('13-10-chr16-minimal-mhc-and-alv-nhe1.svg',
                   '蛋鸡抗病遗传双支柱：Chr16 极简 MHC-B (92 kb) 与 ALV-J 净化 / chNHE1 W38',
                   'Chr16 核心 MHC-B 仅 ~92 kb / 19 基因（为人 HLA 1/40）直接主宰马立克 B21/B19 抗性；ALV 生信鉴伪必盯 env 与 chNHE1 W38', 920)
    pair(s, 678,
         ('Chr16 极简必需 MHC-B (~92 kb, 19 基因) 与 MDV 抗性', '少冗余致单一主单倍型直接定生死：B21 抗病 vs B19 易感'),
         ('禽白血病（ALV）生信去伪与受体 chNHE1 W38 基因阻断', '禁凭保守 gag/pol 乱报阳；精准锁定亚群 env 与宿主 W38 缺失'))

    smart_card(s, 78, 266, 678, 174, SKY, '第 16 号微染色体进化奇迹：极简必需 MHC-B（Kaufman 1999）',
               ('人 HLA 绵延近 4 Mb 数百基因；鸡 MHC-B（BF-BL 区）却被极限压缩到仅约 92 kb、19 个基因（人 HLA 的 1/40）！',
                '缺乏庞大冗余基因库令鸡主要依赖单一占优Ⅰ类（BF2）与Ⅱ类（BLB2）分子对抗病原协同进化。'), BLUE)
    smart_card(s, 78, 458, 678, 174, MINT, '马立克病病毒（MDV）T 细胞肿瘤生死单倍型：B²¹ vs B¹⁹',
               ('经典攻毒与蛋鸡育种跟踪实证：B²¹ 单倍型展现极强广谱遗传抗病力与肿瘤免疫清除率；',
                '相反 B¹⁹（与 B¹³）呈现极度易感，暴露出极简 MHC 与病原高度一对一锁定效应！'), TEAL)
    smart_card(s, 78, 650, 678, 164, SAND, 'MHC-B 短读长分型坑',
               ('BF1/BF2 及 BLB1/BLB2 旁系高度近似叠加高 GC，普通芯片易丢失；须借助专门 90–120 位点 MHC 面板或长扩增子定相。',), GOLD_INK)

    smart_card(s, 842, 266, 678, 184, ROSE, '禽白血病（ALV）种源净化头号误判：拿 gag/pol 误报内源假阳性！',
               ('正常鸡染色体自带海量内源逆转录病毒片段（ev / EAV-HP），其保守 gag/pol 序列与致病性 ALV-J/A/B 极似！',
                '直接拿病毒全长跑 Kraken2/BLAST 会让 100% 健康鸡背锅！必须严格只比对高变包膜基因 env (gp85) 与外源 U3 LTR 断点！'), CORAL)
    smart_card(s, 842, 468, 678, 174, MINT, '从监测净化跃迁至基因本质抗性：chNHE1 W38 位点',
               ('ALV-J 入侵蛋鸡细胞的唯一必需表面受体是钠氢交换体 1（chNHE1）胞外第一环第 38 位色氨酸（W38）；',
                '通过 CRISPR 精准删除 W38（或筛选 TVA/TVB 抗性受体基因型）可赋予鸡只 100% 先天抵抗力！'), TEAL)
    smart_card(s, 842, 660, 678, 154, PALE, '原种鸡净化双保险',
               ('结合体细胞新插入位点（LTR 嵌入非固有染色体断口）追踪外源新发整合与垂传路径，彻底清零种蛋污染源。',), MUTED)

    s.foot('Kaufman et al., Nature 1999 (MHC-B ~92 kb, 19 genes); chNHE1 W38 为抗 ALV-J 精准分子育种靶点。')
    return s.save(dict(
        mhc_b=dict(chr='chr16', size_kb=92, genes=19, scale_vs_human_hla='1/40', resistant='B21', susceptible='B19'),
        alv_target=dict(receptor='chNHE1', residue='W38', subgroup='ALV-J', distinguish_by=['env gp85', 'U3 LTR', 'de_novo_LTR_breakpoints']),
    ))


def cecal_oviduct_salmonella():
    s = PoultrySVG('13-10-layer-cecal-oviduct-salmonella-axis.svg',
                   '蛋鸡“盲肠–输卵管–蛋壳”微生物组：钙吸收、有核宿主去污染与沙门氏菌防线',
                   '短链脂肪酸促老龄鸡高产钙吸收；输卵管鸟枪测序中高达 85–98% reads 为有核宿主 DNA，需全剔除并严防肠炎沙门氏菌', 920)
    pair(s, 678,
         ('盲肠微生物组与产蛋后期钙代谢 / 蛋壳硬度轴', '极短肠道靠成对盲肠产生 SCFA 降 pH 提高膳食钙利用'),
         ('低生物量输卵管–蛋品鸟枪法除污与沙门氏菌垂直拦截', '必含 chrW+MT 去核宿主 85–98% DNA 与空白控防 Kitome 假菌'))

    smart_card(s, 78, 266, 678, 174, MINT, '第一站：成对盲肠（Ceca）发酵与老龄蛋鸡壳质增益',
               ('蛋鸡小肠排空极快（2–4 小时），发酵主力退守成对盲肠；',
                '厚壁菌/拟杆菌生成丁酸、乙酸等短链脂肪酸（SCFA）酸化肠腔，提高 70–100 周龄高产母鸡的钙离子主动吸收！'), TEAL)
    smart_card(s, 78, 458, 678, 174, SKY, '第二站：输卵管–泄殖腔生态位与“生物量极低 + 高宿主背景”冲突',
               ('输卵管峡部/子宫粘膜菌群生物量比盲肠低数个数量级，而刮拭脱落上皮连带鸡有核红细胞',
                '让原始全基因组鸟枪法 reads 中高达 85%–98% 全是鸡本身 DNA！'), BLUE)
    smart_card(s, 78, 650, 678, 164, ROSE, '蛋品公共卫生死敌：肠炎沙门氏菌（S. Enteritidis）垂直定植',
               ('不同于壳表沾粪污染，S. Enteritidis 可直接长期定植于输卵管上皮进而垂直包裹入完好无损鲜蛋内部！',), CORAL)

    smart_card(s, 842, 266, 678, 184, SAND, '输卵管 / 蛋壳微生物组防伪四步流程',
               ('1. 湿实验采用微量微生物特异性宿主脱除试剂并必加无菌空气/缓冲液空白对照（Blank Control）；',
                '2. 干实验利用 Bowtie2/minimap2 对准完整鸡基因组（务必纳入 chrW + 线粒体 MT 与最新点染色体）双端彻底斩除宿主；',
                '3. 低丰度 16S/鸟枪跑 decontam 剥离试剂盒污染源“Kitome”，防伪造虚高菌属关联。'), GOLD_INK)
    smart_card(s, 842, 468, 678, 174, MINT, '联合宿主的微生物全基因组关联（MWAS）闭环',
               ('把盲肠丁酸合成通路丰度、输卵管定植抗性表型连同宿主抗病通路（SLC11A1 / TLR4）SNP 合并入模，',
                '筛选“既抗沙门氏菌定植又支撑后期硬壳钙稳态”的蛋鸡核心微生态组合！'), TEAL)
    smart_card(s, 842, 660, 678, 154, PALE, '环境变量必控项',
               ('日粮钙磷比、笼养 vs 地面垫料散养与采血/采拭日龄强影响菌群β多样性，不可遗漏协变量。',), MUTED)

    s.foot('输卵管等低生物量禽类样本宿主比例常达 85%–98%，漏除 chrW 或点染色体易诱发 Kraken2 跨界误标。')
    return s.save(dict(
        transit_hours=[2, 4],
        host_dna_pct=[85, 98],
        pathogen='Salmonella Enteritidis',
        gates=['Include chrW + MT in host index', 'Blank controls + decontam', 'SCFA caecal calcium axis'],
    ))


FIGURES = (
    four_way_cross_rpc,
    ccps_boa_models,
    rooster_ssgblup,
    rfi_and_ocs,
    chickengtex_and_hepatic_skew,
    nucleated_rbc_scrna,
    chr16_mhc_and_alv,
    cecal_oviduct_salmonella,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='poultry-g710-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
