#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 19 Chapters 01–02."""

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


def hla_optitype():
    s = ImmunoSVG('19-01-hlapolymorphism-and-optitype-ilp.svg',
                  'HLA 6p21.3 极高多态与 OptiType（Szolek 2014）4-digit ILP 精准分型',
                  '6p21.3 区域逾三万种等位导致 GRCh38 单参考错丢大量读段；须达 4-digit 分辨率定出抗原结合槽序列，OptiType 靠 ILP 求解 Class I 最优组合', 920)
    pair(s, 678,
         ('标准参考比对盲区：GRCh38 只带一条样本代表单倍型', '极高多态 HLA 读段因超过错配容忍限被残忍丢弃进 Unmapped'),
         ('OptiType（Szolek 2014）：整数线性规划 ILP 全参求解', '4-digit (2-field) 精确确定肽结合凹槽关键氨基酸序列'))

    smart_card(s, 78, 266, 678, 286, SKY, 'HLA 命名分辨率金字塔：为何新抗原研究死卡 4-digit（双字段）？', (), BLUE)
    for y0, w, fill, col, lbl in [
        (334, 390, PALE, MUTED, 'HLA-A*02（2-digit：仅血清粗分，沟槽不明！）'),
        (402, 510, MINT, TEAL, 'HLA-A*02:01（4-digit：精准锁死抗原结合沟槽全部蛋白氨基酸！）'),
        (470, 610, SKY, BLUE, 'HLA-A*02:01:01:01（6/8-digit：同义突变与非编码内含子细化）'),
    ]:
        s.rect(108, y0, w, 46, fill, r=7, stroke=col, stroke_width=2)
        s.text(124, y0 + 28, lbl, 12, col if w < 300 else INK, weight=700)

    smart_card(s, 78, 572, 678, 224, ROSE, '仅差 1 颗氨基酸的灾难：A*02:01 vs A*02:07',
               ('• 如果因比对丢包或仅算到 2-digit 错猜成同组邻近亚型，两者肽结合凹槽 Pocket B/F',
                '  的疏水与电荷排斥截然相反，导致 Downstream NetMHCpan 预测出的全部多肽全盘跑偏！'), CORAL)

    smart_card(s, 842, 266, 678, 252, MINT, 'OptiType（Szolek et al., Bioinformatics 2014）ILP 算法流程',
               ('1. 将 WES / WGS / RNA-seq 读段全面比对至全体 HLA Class I 等位多参考大池；',
                '2. 构建“读段 r × 候选等位基因 a”二值命中矩阵（精确匹配多模与共有外显子）；',
                '3. 求解整数线性规划（ILP）：限定每个基因座（A/B/C）最多选 1–2 个等位，',
                '   最大化所能共同覆盖解释的唯一及共享读段总量！'), TEAL)

    smart_card(s, 842, 538, 678, 258, SAND, '拓展 Class II 与 RNA-seq 极速分型补充方案',
               ('• arcasHLA：专为大批量普通 RNA-seq 打造，EM 算法快速兼顾 Class I + II (DRB1/DQB1)；',
                '• HLA-HD / HLA*LA：全面支持 WES/WGS 的 I 类与 II 类高精解析及阻断假基因污染！'), GOLD_INK)

    s.foot('Szolek et al., Bioinformatics 2014 (OptiType ILP); 4-digit (2-field) HLA genotyping over 6p21.3.')
    return s.save(dict(
        optitype_ref='Szolek et al., Bioinformatics 2014',
        resolution='4-digit (2-field)',
        algorithm='Integer Linear Programming (ILP)',
        tools=['OptiType', 'arcasHLA', 'HLA-HD'],
    ))


def lohhla_escape():
    s = ImmunoSVG('19-01-lohhla-allele-specific-loss.svg',
                  '肿瘤免疫逃逸 LOHHLA（McGranahan, Cell 2017）：等位特异 HLA 拷贝丢失',
                  '常规 CNV 算法常忽略拷贝中性 HLA 杂合缺失 cnLOH；LOHHLA 对个体双亲等位独立回贴，揭示约 40% NSCLC 丢弃递呈新抗原的那一侧 HLA', 920)
    pair(s, 678,
         ('正常外周血双亲等位完整 vs 肿瘤体细胞 cnLOH 撕掉单臂', '总拷贝依然维持 2 拷贝（2+0），却已彻底删光递呈最强抗原的 A*02:01！'),
         ('LOHHLA（Cell 2017）个体化亲本比对破解免疫逃逸', '约 40% 非小细胞肺癌通过丢失单一 HLA 等位躲过 CD8+ T 细胞追杀'))

    smart_card(s, 78, 266, 678, 286, ROSE, '为什么普通 CNV 软件（FACETS / CNVkit）看漏了拷贝中性缺失 cnLOH？', (), CORAL)
    s.rect(108, 336, 270, 62, MINT, r=8, stroke=TEAL, stroke_width=2)
    center(s, 243, 362, '正常细胞 (总拷贝 = 2)', 13, TEAL, 700)
    center(s, 243, 384, '1× A*02:01  +  1× A*24:02', 12, INK)

    s.line(384, 367, 434, 367, CORAL, 2.5, arrow=True)
    s.rect(440, 336, 286, 62, ROSE, r=8, stroke=CORAL, stroke_width=2)
    center(s, 583, 362, '肿瘤 cnLOH (总拷贝依然 = 2!)', 13, CORAL, 700)
    center(s, 583, 384, '0× A*02:01 (丢失!) + 2× A*24:02', 12, CORAL, 700)
    s.text(108, 436, '• 在单参考 GRCh38 下总覆盖深度未下降，但肿瘤表面 A*02:01 已 100% 物理归零！', 13, INK)
    s.text(108, 476, '• 依赖 A*02:01 呈递的新抗原疫苗打进该病人体内相当于对着空气放空炮！', 13, CORAL, weight=700)

    smart_card(s, 78, 572, 678, 224, SKY, 'LOHHLA（McGranahan et al., Cell 2017）核心破案法',
               ('• 抛弃泛用单参考：拿患者正常血测出自己的 4-digit 双亲序列各自作为专属参考；',
                '• 在多态错配差异位点上统计肿瘤读段对亲本 A vs B 的覆盖比（BAF & LogR），',
                '  代入肿瘤纯度/倍性校正后判定单侧拷贝归零（亚克隆后期高频进化发生）！'), BLUE)

    smart_card(s, 842, 266, 678, 286, SAND, 'NSCLC 非小细胞肺癌真实队列 HLA Class I LOH 发生比例', (), GOLD_INK)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 30, 80], 2.5, 92, '肺癌 HLA 拷贝状态', '队列患者占比 %', xmin=0)
    for x0, val, fill, lbl in [(0.7, 40, CORAL, 'HLA LOH 缺失逃逸: ~40%'), (1.7, 60, TEAL, '完整保留双亲等位: ~60%')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 842, 572, 678, 224, MINT, '实操联动建议：免疫治疗反应耐药核心生物标志物之一',
               ('• 临床计算“有效可递呈 TMB / 有效克隆新抗原数”时，务必剔除因对应等位已被',
                '  LOHHLA 判失（以及 B2M 失活突变）而丧失物理呈递通道的全部候选表位！'), TEAL)

    s.foot('McGranahan et al., Cell 2017 (LOHHLA: allele-specific HLA Class I LOH in ~40% NSCLCs).')
    return s.save(dict(
        lohhla_ref='McGranahan et al., Cell 2017',
        nsclc_hla_loh_pct=40,
        cnloh_copy_state='0+2',
    ))


def hla_qc_pitfalls():
    s = ImmunoSVG('19-01-hla-typing-qc-pitfalls.svg',
                  '免疫分型与定相工程核查：莫单拿肿瘤 RNA 定种系型、长读长定相金标',
                  '肿瘤细胞常借表观启动子高甲基化或通路沉默压低某侧 HLA 转录，使肿瘤 RNA-seq 误报纯合；DNA 定种系型 + RNA 查表达 + 长读定相三结合', 920)
    pair(s, 678,
         ('高频陷阱：单看肿瘤 RNA-seq 把“沉默位点”错报纯合', 'DNA 种系分型仍以配对正常血 WES/WGS 为不可动摇准绳'),
         ('三代长读长（PacBio HiFi / ONT）彻底解决顺式相位模糊', '一条读段横跨全 HLA 基因实现 6–8 digit 零歧义物理定相'))

    smart_card(s, 78, 266, 678, 168, SKY, '1. 正常外周血 DNA（WES/WGS）→ 定死种系 4-digit 型别',
               ('• 不受肿瘤自身表观下调或单等位缺失干扰，精准算出完整 6 个 Class I/II 种系基因型，',
                '  是运行 LOHHLA 与后续一切新抗原肽匹配不可缺的基石底座！'), BLUE)
    smart_card(s, 78, 452, 678, 168, ROSE, '2. 肿瘤 RNA-seq（arcasHLA）→ 检验它到底有没有真正表达出来！',
               ('• 若正常血测得完整 HLA-B*44:02，但在肿瘤 RNA 里表达接近归零（发生表观甲基化沉默',
                '  或 IFN-γ 信号缺失），依然无法往肿瘤膜表面送出信号——必须用 RNA 核查是否转录激活！'), CORAL)
    smart_card(s, 78, 638, 678, 158, MINT, '3. 警惕微弱多克隆污染或低覆盖（<20×）导致的等位 dropout 假纯合',
               ('• 当 HLA 区域测序深度低于 15–20× 时，双等位随机抽样易把杂合丢包错报成假纯合！',), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, '短读长顺式/反式相位歧义（Phase Ambiguity）与长读破局',
               ('• HLA 关键变异分别散落在相距几百碱基之外的外显子 2 与外显子 3 上；',
                '• 150 bp 短读长偶尔无法跨越长内含子确定 Exon 2 某突变究竟连着 Exon 3 哪个型别，',
                '  产生多个“并列等价 4-digit 组合歧义”；而 PacBio HiFi / ONT 单读跨越全长 3–5 kb',
                '  直接零歧义锁定真正顺式完整等位单体！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, '临床/研究实战标准双模分工总结',
               ('• 正常血 DNA (OptiType / HLA-HD) 定全 4-digit 种系；',
                '• 肿瘤 DNA (LOHHLA) 判物理丢失；肿瘤 RNA (arcasHLA) 核是否保留活跃转录表达！'), MUTED)

    s.foot('Best practice: Normal DNA for germline typing + Tumor DNA for LOHHLA + Tumor RNA for allele expression.')
    return s.save(dict(
        min_depth_x=[15, 20],
        longread_advantage='Full cis-phasing across exon 2 & 3',
    ))


def mixcr_vdj_cdr3():
    s = ImmunoSVG('19-02-mixcr-vdj-cdr3-assembly.svg',
                  'MiXCR（Bolotin, Nat Methods 2015）：V(D)J 种系锚定、CDR3 组装与 UMI 去重',
                  'MiXCR 将免疫组库读段对齐至 IMGT V/D/J 种系库锁定 Cys104–Phe/Trp118 边界，并在拼接与 UMI 聚簇阶段合并微测序误差防止虚高稀有克隆数', 920)
    pair(s, 678,
         ('为什么标准参考基因组找不到体内正在扩增的 CDR3？', 'V(D)J 重排伴 TdT 随机插入 N/P 碱基制造出参考库无登记的全新序列'),
         ('MiXCR（Bolotin 2015）三步漏斗：对齐 + 纠错组装 + UMI 计数', '把测序随机错碱基聚回真主克隆，堵死虚假“高克隆多样性”漏洞'))

    smart_card(s, 78, 266, 678, 286, SKY, 'V(D)J 重排核心免疫接触结构与锚定定位框（Cys104 → Phe/Trp118）', (), BLUE)
    for x0, w, fill, col, t1, t2 in [
        (106, 155, SKY, BLUE, 'V 片段', '含 CDR1/2 + Cys104'),
        (268, 128, ROSE, CORAL, 'N1-D-N2 接合', 'TdT 随机插删超变'),
        (404, 155, MINT, TEAL, 'J 片段', 'Phe/Trp 118 锚点'),
        (566, 158, PALE, MUTED, 'C 恒定区', '定同型 IgG/TRBC'),
    ]:
        s.rect(x0, 344, w, 58, fill, r=6, stroke=col, stroke_width=2)
        center(s, x0 + w / 2, 369, t1, 12, col, 700)
        center(s, x0 + w / 2, 390, t2, 11, INK)
    s.rect(180, 424, 340, 44, SAND, r=6, stroke=GOLD_INK, stroke_width=2)
    center(s, 350, 451, '← 核心抗原识别环 CDR3 (104 Cys ~ 118 F/W) →', 12, GOLD_INK, 700)
    s.text(106, 508, '• 注意命名差异：AIRR 标准里 junction_aa 包含头尾 C 与 F/W，而 cdr3_aa 去除了这两颗锚残基！', 12, INK)

    smart_card(s, 78, 572, 678, 224, ROSE, '如果不做测序错误聚类（Error Correction）会有什么科研悲剧？',
               ('• 一条超级扩增占全血 30% 的大克隆哪怕经 PCR+测序仅带 0.2% 随机碱基错读，',
                '  也会分化出上千个“仅差 1 bp 的 1-read 伪孤儿克隆”，不仅虚抬 Richness 多样性，',
                '  还会误以为发现了围绕主克隆生长的新抗原微演化！'), CORAL)

    smart_card(s, 842, 266, 678, 252, MINT, 'MiXCR（Bolotin et al., Nat Methods 2015）标准工业流水线',
               ('1. align：极速 k-mer 种子精准锚定至 IMGT V/D/J/C 基准分段；',
                '2. assemblePartial / extend：拼齐双端未完整跨过整个 CDR3 的碎片；',
                '3. assemble：基于质量加权相似聚并把围绕主峰的低质量单错聚回真实克隆；',
                '4. refineTagsAndSort（含 UMI）：剔除多重 PCR 扩增偏斜保留真分子拷贝计数！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '为什么 5′ RACE 建库定量比多重 V 基因引物（Multiplex PCR）更无偏？',
               ('• 几十条不同的 V 基因家族引物天然扩增斜率迥异，不加 UMI 极易拉偏 V 基因分布；',
                '• 5′ RACE 只需对恒定区加单侧接头+5′ 模板切换结合 UMI 标签即可近乎无偏定量！'), MUTED)

    s.foot('Bolotin et al., Nat Methods 2015 (MiXCR); IMGT Cys104-Phe/Trp118 CDR3 anchors & UMI error correction.')
    return s.save(dict(
        mixcr_ref='Bolotin et al., Nat Methods 2015',
        cdr3_anchors=['Cys104', 'Phe/Trp118'],
        umi_dedup=True,
    ))


def trust4_bulk():
    s = ImmunoSVG('19-02-trust4-bulk-rnaseq-de-novo.svg',
                  'TRUST4（Song, Nat Methods 2021）：从普通 Bulk RNA-seq 无富集挖掘 TCR/BCR',
                  '针对已有的普通肿瘤 Bulk RNA-seq，TRUST4 提取免疫座与未映射读段并基于后缀树局部 de novo 组装全长 CDR3，擅长抓微环境优势扩增与浆细胞 BCR', 920)
    pair(s, 678,
         ('免费复用现成数千例 Bulk RNA-seq（如 TCGA）宝藏', '既不用重采样也没花靶向建库费，直接挖出微环境高扩增克隆'),
         ('TRUST4 能力实测与不可逾越的物理灵敏度天花板', '主扩增与浆细胞 BCR 极佳，但冷肿瘤极稀有克隆检出不及专项深测'))

    smart_card(s, 78, 266, 678, 252, SKY, 'TRUST4（Song et al., Nat Methods 2021）极速重构原理',
               ('1. 候选抽取：扫描普通 RNA-seq BAM 文件，同时抓出已落回 TRA/TRB/IGH/IGK/IGL',
                '   基因座的读段，以及带陌生 TdT 重排插入而掉进 Unmapped 的宝贵 CDR3 读段！',
                '2. 高效后缀图/树局部 de novo 拼接：无需全基因组组装即可在数分钟内从头拼出跨越',
                '   完整 V-D-J 接合点及上游可变区的全长受体序列。'), BLUE)

    smart_card(s, 78, 538, 678, 258, MINT, '为什么肿瘤微环境里能从 Bulk RNA-seq 轻松拼出完整 BCR？',
               ('• 因为分化的肿瘤浸润浆细胞（Plasma Cells）把高达 10%–30% 的转录本能量全砸去',
                '  疯产免疫球蛋白 IGH/IGK mRNA，信号亮度极高，TRUST4 不仅能轻松拿到主克隆',
                '  CDR3，还能完整拼全供下游做分子进化与超突变评估的全长 V 区！'), TEAL)

    smart_card(s, 842, 266, 678, 286, ROSE, '慎防误解：Bulk RNA-seq 检出克隆数高度耦合“T 细胞总浸润丰度”！', (), CORAL)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 45, 95], 2.5, 108, '肿瘤队列免疫表型类型', 'TRUST4 灵敏度/克隆数', xmin=0)
    for x0, val, fill, lbl in [(0.7, 74, BLUE, '热肿瘤 高TME+浆细胞'), (1.7, 12, CORAL, '冷肿瘤 极稀疏T细胞')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 842, 572, 678, 224, PALE, '比较统计铁律：务必对总免疫受体读段计数做归一化对比',
               ('• 样本 A 发现 200 个独立克隆而样本 B 仅 20 个——千万别直接写“A 的免疫多样性',
                '  更高”，十之八九仅仅因为 A 切片里的 T/B 淋巴细胞浸润总比例比 B 多 10 倍！',
                '• 正确做法是检查等量免疫读段抽样下的标准化 Shannon 熵与 Clonality 指数。'), MUTED)

    s.foot('Song et al., Nat Methods 2021 (TRUST4: de novo TCR/BCR reconstruction from bulk TME RNA-seq).')
    return s.save(dict(
        trust4_ref='Song et al., Nat Methods 2021',
        source_data='Bulk RNA-seq (TME)',
        captures_unmapped_cdr3=True,
    ))


def airr_standards():
    s = ImmunoSVG('19-02-airr-productive-clonality-diversity.svg',
                  'AIRR 社区标准规范与克隆扩增评估：踢除 Non-productive 与等深稀释 Rarefaction',
                  'AIRR rearrangement.tsv 统一字段交互；做功能扩增分析必先踢掉移码或含止码的 productive==FALSE 记录，算 Richness 前必行等深度 Rarefaction 校准', 920)
    pair(s, 678,
         ('净表第一步：只保留 productive == TRUE（无移码无止码）', '非生产性历史重排虽然保留在 DNA 里却永远不翻译免疫受体'),
         ('克隆多样 vs 集中扩增指标（Gini & Normalized Shannon）', '不先拉平测序深度就比 Richness 会把“测得更深”当成免疫更广！'))

    smart_card(s, 78, 266, 678, 252, SKY, 'AIRR 社区规范表（rearrangement.tsv）核心标准列',
               ('• sequence_id / cell_id（单细胞关联）；v_call / d_call / j_call（标准化基因命名）；',
                '• junction_aa（含 Cys104 与 Phe/Trp118）vs cdr3_aa（纯净中间环序列）；',
                '• productive（TRUE/FALSE 过滤核心列）；duplicate_count / consensus_count（分子数）。'), BLUE)

    smart_card(s, 78, 538, 678, 258, ROSE, '为什么要先滤除 Non-productive（productive == FALSE）？',
               ('• 人类 T/B 细胞两条同源等位基因相继尝试重排——如果第一条染色体失败产生了',
                '  移码（Out-of-frame）或途中意外终止密码子（Stop codon），细胞转去成功重排',
                '  第二条而存活；这条无用的“死基因”在测序依然会被读到（尤其 DNA 建库极大占比），',
                '  保留进功能克隆分析将严重干扰真实抗原驱动扩展的占比与多样性分母！'), CORAL)

    smart_card(s, 842, 266, 678, 286, MINT, '测序深度对 Richness 的欺骗效应与等深度稀释（Rarefaction）纠正', (), TEAL)
    xp, yp = axes(s, 952, 350, 290, 116, [0, 50, 100], [0, 50, 100], 110, 115, '有效免疫受体采样数 (×1000)', '独特克隆数', xmin=0)
    sa = [(0, 0), (15, 28), (40, 58), (70, 78), (100, 92)]
    sb = [(0, 0), (15, 32), (30, 50)]
    s.poly([(xp(x), yp(y)) for x, y in sa], BLUE, 3)
    s.poly([(xp(x), yp(y)) for x, y in sb], CORAL, 2.8)
    s.line(xp(30), yp(0), xp(30), yp(105), GOLD_INK, 2, dash='5 4')
    key(s, 1265, 382, '深测样本 A (10万条)', BLUE)
    key(s, 1265, 414, '浅测样本 B (3万条)', CORAL)

    smart_card(s, 842, 572, 678, 224, SAND, '克隆极化扩增指数：Clonality = 1 − Pielou Evenness（值域 0–1）',
               ('• Shannon 熵衡量均等分散度（值越高越均匀）；而 1 − H/ln(N) 定义为克隆性：',
                '• 接近 0：千百万细胞极度百花齐放；接近 1（配合 Gini 系数）：极少数抗原特异',
                '  克隆呈爆炸式单克隆垄断扩增（免疫治疗应答与疫苗成功的核心正面特征）！'), GOLD_INK)

    s.foot('Vander Heiden et al., Front Immunol 2018 (AIRR Community Standards); Rarefaction controls depth bias.')
    return s.save(dict(
        airr_file='rearrangement.tsv',
        filter_col='productive == TRUE',
        metrics=['Clonality (1 - Normalized Shannon)', 'Gini', 'Chao1'],
    ))


FIGURES = [
    hla_optitype,
    lohhla_escape,
    hla_qc_pitfalls,
    mixcr_vdj_cdr3,
    trust4_bulk,
    airr_standards,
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
