#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 12 Chapters 05–06."""

from argparse import ArgumentParser
from pathlib import Path
import sys

sys.dont_write_bytecode = True

from plot_t2t_g12 import T2TSVG
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, axes, center, key, pair,
)

OUT = ROOT / '12-T2T基因组与图泛基因组/assets'


def giraffe_and_graphaligner():
    s = T2TSVG('12-05-vg-giraffe-and-graphaligner-mapping.svg',
               '泛基因组图比对引擎：短读长 vg giraffe vs 长读长 GraphAligner',
               'vg giraffe 借 GBWT 仅沿着出现过的真实单倍型路网延伸，彻底防死 2^N 假嵌合路径组合爆炸', 920)
    pair(s, 678,
         ('vg giraffe（Sirén 等, Science 2021）GBWT 提速奥秘', '在千条分相单倍型图上维持接近 BWA-MEM 的比对通量'),
         ('GraphAligner（Genome Biol 2020）与图出口转换', '长读长跨越巨型气泡并解析投影 vg surject 的坐标丢弃风险'))

    smart_card(s, 78, 266, 678, 174, ROSE, '为什么直接穷举图路网必定算力爆炸？',
               ('仅仅在 10 个相邻二等位变异气泡组成的区段内，理论上任意排列连边就有 2¹⁰ = 1,024 条组合；',
                '当拓展到全染色体上百万变异时，绝大多数“嵌合组合路线”在实际种群中根本不存在！'), CORAL)
    smart_card(s, 78, 458, 678, 184, MINT, 'vg giraffe 破局：GBWT 单倍型压缩索引 + Minimizer 种子',
               ('GBWT 把真实个体走过的单倍型路线锁成紧凑 BWT 索引；比对短读长仅沿实际单倍型延续，',
                '实现与传统线性 BWA-MEM 同等高吞吐，却全面清除了非参考大插入与 HLA 免疫区比对偏倚！'), TEAL)
    smart_card(s, 78, 660, 678, 154, SKY, '图比对下游衔接：vg pack + vg call',
               ('在图拓扑 GAM/GAF 上统计各节点覆盖深度打包并直接在气泡层面联合分型 SNP 与 SV。',), BLUE)

    smart_card(s, 842, 266, 678, 174, SKY, 'GraphAligner：专为 ONT / HiFi 超长读段打造的图锚定器',
               ('采用高速度 Minimizer 搜索结合位并行带状动态规划，支持穿越携带倒位循环（Cycle）的 PGGB 图，',
                '并统一写入紧凑标准文本格式 GAF（Graph Alignment Format）。'), BLUE)
    smart_card(s, 842, 458, 678, 178, SAND, '注意 vg surject 向线性参考 BAM 倒退投影陷阱',
               ('很多团队习惯比完图后再用 vg surject 压回传统 GRCh38 BAM 给老流程运行：',
                '注意原本清晰帖进图“大插入替代分支”的碱基在压扁回单线参考时会被强行截切或转为软剪切 S！'), GOLD_INK)
    smart_card(s, 842, 654, 678, 160, PALE, '硬件与图索引预处理要求',
               ('vg giraffe 需将原始 GFA 转换为紧凑单文件 .gbz 复合格式同时容纳拓扑与 GBWT 索引。',), INK)

    s.foot('Sirén et al., Science 2021 (vg giraffe); Rautiainen & Marschall, Genome Biol 2020 (GraphAligner)。')
    return s.save(dict(
        short_read_mapper='vg giraffe (GBWT)', long_read_mapper='GraphAligner (GAF)',
        combinatorial_example_10_bubbles=2 ** 10,
    ))


def pangenie_genotyping():
    s = T2TSVG('12-05-pangenie-kmer-sv-genotyping.svg',
               '免比对单倍型分型：PanGenie 以短读长 k-mer 精确解码复杂结构变异',
               'Ebler 等 (Nat Genet 2022) 彻底跳过重复区失效的比对步，用特异 k-mer + Li–Stephens HMM 复原基因型', 920)
    pair(s, 678,
         ('为何传统比对调用器在重复/TE区彻底失灵？', '150 bp 读段落入重复区 MAPQ = 0 而被 Manta/Delly 直接抛弃'),
         ('PanGenie 免比对两步推理法与适用红线', '三代分相图谱锚定面板 + 廉价 30× 短读长 k-mer 拷贝定量'))

    smart_card(s, 78, 266, 678, 174, ROSE, '传统比对流在串联重复 / 转座子边界的致命死穴',
               ('多态拷贝变化、VNTR 扩展与大型转座子插入边界往往与全基因组上百处相同片段撞脸：',
                '常规 BWA 比对落点不唯一（MAPQ = 0），下游短读 SV 检出器对这类变异检出灵敏度极低！'), CORAL)
    smart_card(s, 78, 458, 678, 178, MINT, 'PanGenie 逆向思维（Alignment-free k-mer Counting）',
               ('1. 面板准备：几十份高质量三代已分相组装先建图谱生成带分相信息的多态气泡 VCF；',
                '2. 受检样本只需跑极快的 k-mer 频数统计——即使在重复附近，气泡接头特异 31-mer 仍清晰可数！'), TEAL)
    smart_card(s, 78, 654, 678, 160, SKY, '借 Li–Stephens HMM 利用周边连锁单倍型强力纠偏',
               ('就算极少数分支 k-mer 恰好模棱两可，隐马尔可夫模型也能结合前后已知连锁 SNP 精准定型。',), BLUE)

    smart_card(s, 842, 266, 678, 184, MINT, '成本革命：赋能大样本队列“低成本精准分型大型 SV”',
               ('科研队伍无需为 1,000 例患者/育种系全部昂贵重测三代：',
                '只需前段 30–50 例做高精 T2T/三代组装构建核心泛基因组参考面板，其余 950 例跑廉价',
                '30× Illumina 短读长喂给 PanGenie，即可以超高精度同步恢复复杂大片段插入与基因型！'), TEAL)
    smart_card(s, 842, 468, 678, 174, ROSE, '核心界限红线：PanGenie 是分型器（Genotyper）非发现器！',
               ('它只负责统计与推断“上游三代泛基因组面板已经收录过的已知气泡等位基因”；',
                '对于面板里完全没见过的新生单株独有罕见变异，PanGenie 本质无法无中生有发现！'), CORAL)
    smart_card(s, 842, 660, 678, 154, PALE, '质控必查参数',
               ('输出基因型须依据 GQ（Genotype Quality）与内部自洽留一面板重测准确率筛选入模 GWAS。',), MUTED)

    s.foot('Ebler et al., Nature Genetics 2022 (54:518–525); 输入气泡 VCF 必须严格分相（Phased）。')
    return s.save(dict(
        tool='PanGenie', reference='Ebler et al., Nat Genet 2022',
        mechanism=['bubble_specific_kmer_counts', 'Li-Stephens_HMM'],
        limitation='cannot discover de novo variants absent from the phased assembly panel',
    ))


def heaps_and_false_pav():
    s = T2TSVG('12-05-heaps-law-and-false-pav-trap.svg',
               '泛基因增长 Heaps 定律曲线与“注释漏标伪装成的假 PAV 缺失”排查',
               '严防把各自独立运行 BRAKER/Augustus 的漏注释差异吹成基因丢失；必经 Liftoff + 原始深度二重验证', 920)
    pair(s, 678,
         ('Heaps 定律泛基因扩张曲线（开放 γ > 0 vs 闭合）', 'Δn ∝ N^(-α)，绘制必须配多轮顺序置换随机分布包络带'),
         ('泛基因 PAV 统计头号大坑：注释漏预测冒充遗传缺失', 'Liftoff 同源映射与原始测序深度交集双重排查铁律'))

    smart_card(s, 78, 266, 678, 286, SKY, 'Heaps 定律曲线：开放泛基因组（γ>0）vs 闭合趋饱', (), BLUE)
    xp, yp = axes(s, 178, 348, 460, 114, [10, 30, 50], [0, 30, 60], 55, 68, '纳入组装基因组样本数 N', '基因数量 (千)', xmin=0)
    # Draw representative open curve vs closed plateau curve cleanly
    open_pts = [(xp(n), yp(25 * (n ** 0.22))) for n in range(1, 51, 2)]
    closed_pts = [(xp(n), yp(25 + 10 * (1 - 0.85 ** n))) for n in range(1, 51, 2)]
    s.poly(open_pts, CORAL, 3.0)
    s.poly(closed_pts, TEAL, 3.0)
    key(s, 355, yp(18), '开放 (γ > 0)：持续扩张', CORAL)
    key(s, 355, yp(6), '闭合 (趋平)：核心趋于饱和', TEAL)

    smart_card(s, 78, 568, 678, 122, MINT, '泛基因结构三分法',
               ('Core（100% / ≥95% 样本共有） · Shell（中频可变） · Cloud（极稀有个体/株系特异）。',), TEAL)
    smart_card(s, 78, 704, 678, 110, PALE, '抽样置乱要求',
               ('必须随机置换样本加入次序几十至数百次汇报均值包络带，禁止按某种手工偏好排列作图。',), MUTED)

    smart_card(s, 842, 266, 678, 198, ROSE, '低级灾变案例：拿“软件从头漏注释”当作真实抗病基因丢失（PAV）',
               ('将 20 个品种各自独立运行 BRAKER/Augustus 后直丢进 OrthoFinder 比对蛋白集：',
                '表面竟报出“品种 B 丢失了 1,200 个核心基因”！实测排查却往往发现 30%–70% 是品种 B',
                '局部微组装或 RNA-seq 证据略微偏薄导致基因结构预测模型没把该外显子切出来而已！'), CORAL)
    smart_card(s, 842, 482, 678, 168, MINT, '第一道纠偏门：用 Liftoff / miniprot 反向重投射泛基因编码序列',
               ('把全套泛基因 CDS 重新强比对回品种 B 裸露 DNA 组装上：只要序列存在且 >90% 覆盖保持完整 ORF，',
                '即坐实属于“注释遗漏”而非“遗传丢失”，必须从缺失 PAV 中剔除恢复！'), TEAL)
    smart_card(s, 842, 666, 678, 148, SAND, '第二道纠偏门：回查未组装原始短/长读段深度',
               ('即便是品种 B 组装恰巧在此有裂口丢段，只要其原生 Illumina 深度能满盖该编码外显子，仍非真缺失！',), GOLD_INK)

    s.foot('Tettelin et al., 2008 (Heaps law); Shumate & Salzberg, Bioinformatics 2021 (Liftoff)。')
    return s.save(dict(
        heaps_models=dict(open='P(N) grows continuously (gamma > 0)', closed='saturates rapidly'),
        false_pav_rate_example_pct=[30, 70],
        verification_gates=['Liftoff_or_miniprot_realignment', 'raw_reads_depth_check'],
    ))


def liftover_pitfalls():
    s = T2TSVG('12-06-grch38-chm13-liftover-pitfalls.svg',
               '跨参考坐标迁移陷阱：GRCh38 ↔ CHM13 的 LiftOver 分裂与符号翻转',
               '简单 UCSC liftOver 面对重排与倒位会产生区间裂解丢弃；严禁未核验 REF/ALT 倒换直接照搬 GWAS BETA', 920)
    pair(s, 678,
         ('为何 UCSC liftOver 经常把关键结构/基因悄悄放进 unMapped？', '当 GRCh38 塌陷副本在 CHM13 展平为多份或倒位时区间断裂'),
         ('迁移 GWAS 汇总统计与注释的两大安全规范', '注释放行用 Liftoff；关联结果必核链向翻转与重算当地 LD'))

    smart_card(s, 78, 266, 678, 174, ROSE, '陷阱 1：结构纠偏引起的 Split in new / Duplicated in new 丢弃',
               ('老参考原本把一段倒位拼反、或将三拷贝片段塌陷成一拷贝；跨越这些复杂区的旧坐标 BED 块',
                '在转入 CHM13 后直接被 liftOver 报错打入 unMapped 垃圾箱——分析者容易误以为该基因丢了！'), CORAL)
    smart_card(s, 78, 458, 678, 174, MINT, '正解：迁移基因注释 GTF/GFF3 改用序列对齐器 Liftoff',
               ('放弃按坐标文件一刀切搬家，使用 Liftoff 直接提取转录体核酸全长以 minimap2 贴往新组装并复核',
                '全部剪接位点与起始终止密码子读码框是否依然闭合！'), TEAL)
    smart_card(s, 78, 650, 678, 164, PALE, '全基因组重排图转化工具备选：halLiftover',
               ('当拥有 Cactus 多基因组全序列比对图（.hal）时，halLiftover 对跨越复拷贝边界的映射精度远胜窄链文件。',), MUTED)

    smart_card(s, 842, 266, 678, 184, ROSE, '陷阱 2：盲目搬迁 GWAS Summary Stats 不检验 REF/ALT 翻转！',
               ('若目标 SNP 所处片段在 CHM13 纠偏中发生了“参考链反转”，或者 CHM13 携带了相反常见等位碱基',
                '（如 GRCh38 为 REF=A/ALT=G，而 CHM13 为 REF=G/ALT=A）：不重新校验对齐即照搬 BETA 符号会全盘颠倒 180°！'), CORAL)
    smart_card(s, 842, 468, 678, 166, SAND, '陷阱 3：精细定位（SuSiE）不可混用新旧参考 LD 矩阵',
               ('把转成 CHM13 坐标后的 Z-score 却配回原先用 GRCh38 算好的样本 LD 矩阵，遇到微调排序位点即引发收敛假峰！',), GOLD_INK)
    smart_card(s, 842, 652, 678, 162, SKY, '核心重点区间黄金处置：原生 FASTQ 重映射调用',
               ('针对锁定的重要精确定位候选区域，直接在 CHM13 或泛基因组图上用原始测序文件重走比对关联最彻底。',), BLUE)

    s.foot('参考 Nurk et al., Science 2022 (CHM13 修正数千处 GRCh38 虚假结构重排); Shumate & Salzberg 2021 (Liftoff)。')
    return s.save(dict(
        liftover_failure_modes=['Split in new', 'Duplicated in new', 'Strand flip', 'REF/ALT swap'],
        annotation_migration_tool='Liftoff',
        gwas_rules=['verify_REF_against_target_FASTA', 'flip_BETA_on_strand_or_allele_swap', 'recompute_matching_LD'],
    ))


def sv_eqtl_graph_gwas():
    s = T2TSVG('12-06-sv-eqtl-and-graph-gwas-heritability.svg',
               'SV-eQTL 与泛基因组图 GWAS：打捞常规 SNP 盲区的“缺失遗传力”',
               '多等位 CNV 与年轻转座子跟周边二态 SNP 呈低连锁不平衡；图路径与 PanGenie 让非 SNP 变异进入主关联模型', 920)
    pair(s, 678,
         ('为何常规双等位 SNP 芯片与短读测序抓不到多态 SV 效应？', 'Low LD Tagging：1 个两态 SNP 标签（0/1）代理不了 7 种拷贝数变化！'),
         ('两条现代泛基因组关联路线（SV-GWAS vs k-mer/路径 GWAS）', '在复杂抗病/适应性驯化及免疫高变区释放缺失遗传力'))

    smart_card(s, 78, 266, 678, 174, ROSE, '低连锁不平衡盲区（Low LD Tagging）：多等位 VNTR 与年轻 TE',
               ('• 如果一个启动子区可变重复拥有 2, 4, 7, 11 份多种不同拷贝数状态（多态级联定量效应），',
                '  旁边单个 0/1 二态 SNP 根本无法和它建立高 r² 线性标签代表关系，致使传统 SNP-GWAS 呈假阴性！'), CORAL)
    smart_card(s, 78, 458, 678, 174, SAND, '反复独立跳跃的转座子（TE）插入顺式改写',
               ('尤其在农作物驯化或快速环境适应群体里，近缘平行多次独立插入同一增强子的活跃转座子承载',
                '极强转录激活/抑制开关，在单线参考短读比对中几乎全面隐身！'), GOLD_INK)
    smart_card(s, 78, 650, 678, 164, PALE, '经典缺失遗传力（Missing Heritability）来源',
               ('结构变异单次贡献的表达或性状方差往往大幅领先附近连锁单核苷酸位点。',), MUTED)

    smart_card(s, 842, 266, 678, 184, MINT, '路线 A：PanGenie SV 群体分型 + 混合线性模型（SV-eQTL）',
               ('• 用三代泛基因组面板结合廉价队列短读通过 PanGenie 恢复高质量群体多态 DEL/INS/INV/CNV 基因型；',
                '• 并入 MatrixEQTL / GEMMA 等混合效应模型评估，常挖掘到解释度翻倍的顺式关键结构开关。'), TEAL)
    smart_card(s, 842, 468, 678, 174, SKY, '路线 B：无扁平失真——图分支路径存在矩阵 & k-mer GWAS',
               ('对极端高度纠缠难以写进标准二倍 VCF 的嵌套气泡，直接统计样本特有气泡单倍型轨迹或特征 k-mer',
                '携带表，连同群体亲缘矩阵（Kinship）共同检验关联，不丢一丝多态结构！'), BLUE)
    smart_card(s, 842, 660, 678, 154, SAND, '防伪关联控制铁律',
               ('必须像传统 GWAS 一样纳入群体 PCA/Kinship 矩阵校正分层，并对多等位模型采用严格多重校准检验。',), GOLD_INK)

    s.foot('Liao et al., Nature 2023; Ebler et al., Nat Genet 2022; 非 SNP 关联正在重塑人类复杂疾病与植物育种精确定位。')
    return s.save(dict(
        mechanisms=['low_LD_tagging_of_multiallelic_SVs', 'recent_TE_insertions'],
        approaches=['PanGenie_SV_GWAS_eQTL', 'graph_node_path_and_kmer_GWAS'],
    ))


def t2t_audit_pipeline():
    s = T2TSVG('12-06-t2t-pangenome-qc-audit-pipeline.svg',
               'T2T 超长组装至图泛基因组工程总审查闭环（Five-Gate Audit）',
               '五大质控铁门全链串联：端粒分相、QV 与塌陷检查、原生修饰防丢、无偏建图与 Liftoff/坐标对齐审校', 920)
    pair(s, 678,
         ('前端组装与单分子表观关口（Ch 01–03）', '从源头扼杀嵌合颠倒、短读过抛光假错及 MM/ML 标签丢失'),
         ('后端图谱建图与群体分型迁移关口（Ch 04–06）', '从出口截断假 PAV 缺失与跨版本错误连锁统计陷阱'))

    gates_left = [
        (268, SKY, BLUE, '关口 1：T2T 连续性与双向分相门',
         ('核实 Ns=0 + tidk 双侧规范端粒峰；同报 Switch 与 Hamming Error（皆 < 1% 防半臂翻盘）。',)),
        (426, MINT, TEAL, '关口 2：高精度共识与着丝粒结构防伪门',
         ('Merqury QV ≥ 50；Flagger Collapsed/Dup < 1%；StainedGlass 对称无裂；禁未过滤短读硬抛光。',)),
        (584, SAND, GOLD_INK, '关口 3：长读原生表观组防丢链门',
         ('保留 -T "*" 与 minimap2 -y 透传 MM/ML；分拆 5mC vs 5hmC；低丰度 6mA 必配 WGA 阴性基准。',)),
    ]
    for top, fill, ink, title, lines in gates_left:
        smart_card(s, 78, top, 678, 138, fill, title, lines, ink)
    smart_card(s, 78, 738, 678, 76, PALE, '底层数据交接准则',
               ('每阶段产出均锁死特定哈希摘要与版本号，禁止未校验直跳下一环节。',), MUTED)

    gates_right = [
        (268, SKY, BLUE, '关口 4：图泛基因组拓扑与无漏标假 PAV 门',
         ('按同源染色体分区建 Minigraph-Cactus / PGGB；所有报出的 PAV 缺失须经 Liftoff + 原始读段深度复核！',)),
        (426, ROSE, CORAL, '关口 5：跨参考迁移（GRCh38 ↔ CHM13）与关联检验门',
         ('LiftOver 必查分裂区；GWAS/eQTL 搬运必重对 REF 碱基、翻转 BETA 并重建本地同步 LD 矩阵。',)),
        (584, MINT, TEAL, '终极闭环衔接（跨专题整合）',
         ('精准 T2T 单倍型底座 + 图基因型 + 单分子表观足迹 → 接轨 GWAS/PRS（专题三）与选择扫描/演化（专题二/六）。',)),
    ]
    for top, fill, ink, title, lines in gates_right:
        smart_card(s, 842, top, 678, 138, fill, title, lines, ink)
    smart_card(s, 842, 738, 678, 76, SAND, '最终发布底线',
               ('公开原始长/短读、分相组装、图 GFA/GBZ、质控表与 Liftoff 验证报告实现 100% 透明复现。',), GOLD_INK)

    s.foot('专题十二《T2T 基因组与图泛基因组》全链路终章闭环完毕。')
    return s.save(dict(
        five_gates=['T2T_phasing_telomeres', 'Merqury_Flagger_StainedGlass', 'dorado_modkit_WGA',
                    'pangenome_Liftoff_PAV', 'liftover_REF_ALT_LD_audit'],
        min_qv=50, max_phasing_error_pct=1.0,
    ))


FIGURES = (
    giraffe_and_graphaligner,
    pangenie_genotyping,
    heaps_and_false_pav,
    liftover_pitfalls,
    sv_eqtl_graph_gwas,
    t2t_audit_pipeline,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='t2t-g56-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
