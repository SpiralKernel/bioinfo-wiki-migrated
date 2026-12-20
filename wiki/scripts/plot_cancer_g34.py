#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 21 Chapters 03–04."""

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


def cosmic_96():
    s = CancerSVG('21-03-cosmic-96-trinucleotide-sbs-framework.svg',
                  'COSMIC v3（Alexandrov, Nature 2020）：SBS-96 三联体、DBS-78 与 ID-83',
                  'COSMIC将单碱基突变按嘧啶归并及左右相邻上下文分为96频道SBS，另有78类连续双碱基DBS和83类微同源与均聚物插删ID频道', 920)
    pair(s, 678,
         ('COSMIC 96 三联体编码：把随机点变成可追溯“指纹码”', '6 类主替换 (C>A/G/T, T>A/C/G) × 左 4 碱基 × 右 4 碱基 = 96 通道'),
         ('不可漏掉 DBS-78 与 ID-83 互补联破病因谜题', 'UV CC>TT (DBS1)、顺铂 DBS5 与微同源大缺失 BRCAness (ID6) 全靠它们'))

    smart_card(s, 78, 266, 678, 286, SKY, 'COSMIC v3 三大互补突变目录结构（Alexandrov et al., Nature 2020）', (), BLUE)
    for y0, fill, col, title, desc in [
        (332, SKY, BLUE, '1. SBS-96（Single Base Substitutions）', '嘧啶中心 6 类 × 5′/3′ 上下文 16 组 = 96 频道（带链偏倚扩至 192/288）'),
        (402, SAND, GOLD_INK, '2. DBS-78（Doublet Base Substitutions）', '紧邻连续双核苷酸同步改变共 78 种组合；精确诊断 UV CC>TT 与顺铂损伤'),
        (472, MINT, TEAL, '3. ID-83（Small Indels & Microhomology）', '区均聚滑动 [T]n (dMMR ID1/2) vs MMEJ 微同源长缺失 (HRD BRCAness ID6)'),
    ]:
        s.rect(108, y0, 616, 54, fill, r=7, stroke=col, stroke_width=2)
        s.text(124, y0 + 23, title, 12, col, weight=700)
        s.text(124, y0 + 44, desc, 11, INK)

    smart_card(s, 78, 572, 678, 224, MINT, '为什么必需按“嘧啶中心（C / T）”折叠互逆互补链？',
               ('• 一枚 `G>A` 突变其实恰好等价于在互补反链上的 `C>T` 突变；若不分主链折叠归并，就会平白分裂出双倍冗余且依赖参考方向人为的虚假 192 维度，丢失物理反应统一性！',), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, '全外显子 WES vs 全基因组 WGS 计数矩阵归一矫正 (Opportunities)',
               ('• 人类基因组外显子编码区的 `GC` 比例（尤其 `CpG` 密度）显著高于非编码内含子；',
                '• 当把在全外显子面板提取到的 `SBS-96` 计数值跟基于 WGS 算好的 COSMIC 标准',
                '  谱对齐比较时，必须除以两者对应三核苷酸频次机会比例做 **Trinucleotide Normalization**！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, '警惕混杂测序伪影（COSMIC Sequencing Artifacts）',
               ('• COSMIC 数据库专门列出了已知属于纯生信/制样假阳特征的清单（例如 `SBS27, 43, 45..60`），在解析结果出现时须优先按测序污染剔除汇报！',), MUTED)

    s.foot('Alexandrov et al., Nature 2020 (PCAWG / COSMIC v3 96 SBS, 78 DBS, 83 ID framework).')
    return s.save(dict(
        cosmic_ref='Alexandrov et al., Nature 2020',
        sbs_channels=96,
        dbs_channels=78,
        id_channels=83,
    ))


def sigprofiler_nmf():
    s = CancerSVG('21-03-sigprofiler-nmf-denovo-vs-refitting.svg',
                  'SigProfilerExtractor（Islam 2022）：de novo NMF vs 小样本 Refitting 过拟合陷阱',
                  '大队列WGS靠NMF拆解V≈W×H；在仅30-80个突变的单样本盲目对全部60+个COSMIC谱做NNLS Refitting会制造大量紫外线/烟草等虚假暴露', 920)
    pair(s, 678,
         ('大队列无偏发现：SigProfilerExtractor de novo NMF', '联合 Silhouette 稳定性与 Frobenius 残差挑最优 K，精准抽提本队列机制'),
         ('临床单样高危陷阱：无正则全库 Refitting 塞进伪病因！', '拿 40 个突变强拟合 60+ 特征库常给室内白血病凑出烟草与晒伤！'))

    smart_card(s, 78, 266, 678, 286, ROSE, '仅 50 个突变的样本做“无约束全库拟合” vs “癌种白名单稀疏校准”对比', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0, 7, 15], 2.5, 16.8, 'Refitting 正则化策略比较', '误塞进的无关假特征个数', xmin=0)
    for x0, val, fill, lbl in [(0.7, 11, CORAL, '全COSMIC 60+盲拟: ~11个假因!'), (1.7, 2, TEAL, '先验白名单+稀疏剪枝: ~2个真因')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, 'SigProfilerExtractor（Islam et al., Cell Genomics 2022）核心算法',
               ('1. 将队列样本 96 通道矩阵 $V$ 执行多随机种子泊松重抽样稳定 `NMF` 拆解为 $W \\times H$；',
                '2. 在稳定性（Silhouette ≥ 0.80）与重建余弦相似度之间选择最优因子个数 $K$；',
                '3. 按器官组织谱匹配拆解已知参考组合（Decomposition），识别新发现机制特征！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '单病人/小样本合法开展特征分配（Refitting）四条铁律',
               ('• ① 使用 **`SigProfilerAssignment`** 并只喂入当前癌种权威目录曾确认存在的先验子集；',
                '• ② 对边际解释增量不足 `0.01–0.02` 余弦贡献的微弱杂碎分量做正则稀疏回剪；',
                '• ③ 严格设置贡献阈值（`Exposure > 5%–10%`）及总突变量入门门槛（至少数十至上百突变）；',
                '• ④ 始终公开重构余弦相似度（Cosine Similarity），不达 `≥ 0.85` 勿强行贴病因标签！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, 'Panel 靶向测序（仅 1–2 Mb）通常只够查超突变与基础特征',
               ('• 只有十几颗突变的常规 Panel 毫无意义强拆 SBS 比例——除非该病人处于 `> 20 mut/Mb` 的错配失灵 `dMMR`、紫外线或 `POLE` 超突变态！',), MUTED)

    s.foot('Islam et al., Cell Genomics 2022 (SigProfilerExtractor); SigProfilerAssignment sparse tissue priors.')
    return s.save(dict(
        sigprofiler_ref='Islam et al., Cell Genomics 2022',
        decomposition='V = W x H (NMF)',
        min_cosine_refit=0.85,
    ))


def endo_vs_exo_sigs():
    s = CancerSVG('21-03-endogenous-apobec-mmr-vs-exogenous-uv.svg',
                  '常见内源与外源致癌印迹解码：分子钟、APOBEC 雨暴、dMMR 与 BRCAness',
                  'SBS1 CpG脱氨与SBS5呈年龄时钟累积；APOBEC偏TpCpW伴Kataegis雨暴；SBS3+ID6直指PARP敏感BRCAness；dMMR/POLE推动免疫应答超突变', 920)
    pair(s, 678,
         ('内源修复缺陷与酶风暴：直接指向精准靶向与免疫指征', 'SBS3 + ID6 微同源缺失指示 PARP 药；SBS6/15/26+ID1/2 指示 PD-1 受益'),
         ('外界毒物暴露精准分子物证：UV、烟草与马兜铃酸', 'UV 双嘧啶 CC>TT (SBS7+DBS1)、吸烟 C>A (SBS4) 与极特异马兜铃酸 SBS22'))

    smart_card(s, 78, 266, 678, 286, SKY, '四大核心肿瘤特征生物学定位（机制 ↔ 上下文 ↔ 临床用处）', (), BLUE)
    for y0, fill, col, title, desc in [
        (332, PALE, MUTED, 'SBS1 / SBS5（细胞分裂年龄钟）', 'SBS1 专打 NpCpG→NpTpG；忠实映射细胞绝对分裂累年'),
        (398, SAND, GOLD_INK, 'SBS2 / SBS13（APOBEC3A/3B）', '专砸 TpCpW (A/T)；在复制叉及 SV 附近引爆密集群 Kataegis'),
        (464, MINT, TEAL, 'SBS3 + ID6（HRD BRCAness）', '全平坦替换 + 长微同源 MMEJ 缺失 ID6；指导 PARP 抑制剂核心指征!'),
    ]:
        s.rect(108, y0, 616, 52, fill, r=7, stroke=col, stroke_width=2)
        s.text(124, y0 + 22, title, 12, col, weight=700)
        s.text(124, y0 + 42, desc, 11, INK)

    smart_card(s, 78, 572, 678, 224, ROSE, '超突变引擎对决：POLE 外切酶失活（SBS10）vs 错配修复 dMMR（ID1/2）',
               ('• **`POLE` 校对结构域热点突变（`P286R / V411L`, `SBS10a/b`）**：全外显子突变量轻易轰破 `100–400 mut/Mb`；',
                '• **`dMMR / MSI-H`（`SBS6/15/21/26/44` 配均聚滑移 `ID1/ID2`）**：不仅飙高 SNV，更喷出成千个强免疫移码新抗原！'), CORAL)

    smart_card(s, 842, 266, 678, 252, SAND, '外源环境化学物理暴露在原发灶不明癌症（CUP）中的溯源妙用',
               ('• 临床上经常遇上已浑身转移但找不到原发脏器的不明癌症患者：',
                '• 若体细胞谱检出强烈 **UV `SBS7 + DBS1 (CC>TT)`** → 指向隐匿黑色素瘤/皮肤鳞癌转移；',
                '• 若呈强 **`SBS4` (`C>A`)** → 吸烟肺癌概率骤增；强烈 **`SBS22` (`T>A`)** → 马兜铃酸泌尿上皮溯源！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, MINT, '演化先后排序妙招：分 Clonal 主干 vs Subclonal 分支分开算特征！',
               ('• 把患者全基因组按 `PyClone-VI` 拆成主克隆（早期）与亚克隆（晚期）各自跑特征：常见早期仅含衰老与吸烟 `SBS4`，而停药/化疗后长出的晚期分支骤然跳出耐药铂类特征 `DBS5 / SBS31`！',), TEAL)

    s.foot('Alexandrov et al., Nature 2020 (COSMIC signatures for BRCAness, APOBEC Kataegis, POLE, dMMR, and CUP origin).')
    return s.save(dict(
        clock_sigs=['SBS1', 'SBS5'],
        apobec_motif='TpCpW',
        brcaness_sigs=['SBS3', 'ID6'],
        pole_tmb_gt_mut_mb=100,
    ))


def chromothripsis_shatterseek():
    s = CancerSVG('21-04-chromothripsis-shatterseek-cn-oscillation.svg',
                  '染色体碎裂 Chromothripsis（ShatterSeek, Cortes-Ciriano 2020）四大统计判据',
                  '染色体进微核瞬间炸碎再盲目重粘留下一特征指纹：局部拷数仅在2个离散整态间反复交替振荡≥7-10段，SV簇聚且四连接方向各约25%均分', 920)
    pair(s, 678,
         ('多步缓慢积累：拷数呈杂乱多层台阶 (1, 3, 4, 6)', '断端方向往往存在演化偏斜，不具备一次性破碎特征'),
         ('单次瞬间碎裂 Chromothripsis：严格双态跳跃心电图', '仅 CN=1 与 CN=2 两离散整数态间频繁振荡，且四类 SV 方向均分 25%'))

    smart_card(s, 78, 266, 678, 286, ROSE, '染色体碎裂沿着 12q 臂画出的经典“两态高频上下往返振荡（CN 1 ↔ 2）”', (), CORAL)
    xp, yp = axes(s, 178, 350, 245, 116, [0, 30, 60], [0, 2, 4], 65, 4.5, '染色体碎裂区域物理跨度 (Mb)', '局部整数拷贝数 CN', xmin=0)
    osc = [(2, 2), (10, 2), (10, 1), (16, 1), (16, 2), (22, 2), (22, 1), (28, 1), (28, 2), (34, 2), (34, 1), (42, 1), (42, 2), (55, 2)]
    s.poly([(xp(x), yp(y)) for x, y in osc], CORAL, 2.8)
    key(s, 455, 382, '严格仅在两态跳!', CORAL)
    key(s, 455, 418, '丢片=CN1,留=CN2', BLUE)

    smart_card(s, 78, 572, 678, 224, SKY, 'ShatterSeek（Cortés-Ciriano et al., Nat Genet 2020）四大硬核判定尺度',
               ('1. 结构重排断点在染色体局部极显著空间簇聚（Clustering of breakpoints）；',
                '2. 相邻节段严格在仅 **2 个拷贝态间高频来回振荡 ≥ 7–10 次**（交错保留杂合性与 LOH）；',
                '3. 粘回连边四种方向（`H2H / T2T / H2T / T2H`）经检验严格均衡各占 **~25%**（随机粘合铁证）！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '为什么传统肿瘤微阵或短读全外显子 WES 几乎看不到 Chromothripsis？',
               ('• 碎裂产生的大量断裂断点几乎全落在内含子及大片基因间非编码区（WES 完全无探针覆盖）；',
                '• 若只靠单点拷数图而不联结配对全基因组 **`SV` 连接边拓扑方向检验**，很难证明那几个跳跃格子来自一次瞬间碎裂还是无关随机删失！'), TEAL)

    smart_card(s, 842, 538, 678, 258, SAND, 'Chromothripsis 的惊人演化催化结果：催生闭合 ecDNA',
               ('• 很多微核里未被全拼回主染色体的游离碎裂片段干脆就地首尾吻合关成小圆环——直接诞生了高拷贝扩增的 `ecDNA` 原癌驱动炸弹！',), GOLD_INK)

    s.foot('Cortes-Ciriano et al., Nat Genetics 2020 (ShatterSeek criteria over 2,658 PCAWG whole cancer genomes).')
    return s.save(dict(
        shatterseek_ref='Cortes-Ciriano et al., Nat Genetics 2020',
        oscillating_states=2,
        min_oscillating_segments=[7, 10],
        sv_orientation_balance_pct=25,
    ))


def ecdna_amplicon():
    s = CancerSVG('21-04-ecdna-ampliconarchitect-oncogene-hubs.svg',
                  '染色体外环状 ecDNA 与 AmpliconArchitect（Deshpande 2019）拷贝感知断点图',
                  '无着丝粒的ecDNA顺应非孟德尔不均等随机分裂在几代内推高癌基因至>100-500份并劫持增强子；AmpliconArchitect依断点环路识别闭合ecDNA', 920)
    pair(s, 678,
         ('染色体着丝粒孟德尔均分 vs ecDNA 偏斜狂飙继承', '游离无着丝粒微环随细胞质不对称分配，在药压下迅速扩至 100–500 份'),
         ('AmpliconArchitect：拷贝图分辨 HSR vs 闭合环', '构建拷贝数感知断点图搜寻高流闭环路径，并借 HiFi / Hi-C 确证闭环'))

    smart_card(s, 78, 266, 678, 286, SAND, '有丝分裂偏斜动力学：为何 ecDNA 肿瘤对靶向治疗产生闪电级耐药？', (), GOLD_INK)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0, 90, 195], 2.5, 215, '肿瘤原癌基因（EGFR / MYC）细胞拷贝分布', '单癌细胞最高癌基因拷贝数', xmin=0)
    for x0, val, fill, lbl in [(0.7, 18, BLUE, '染色体整合 HSR (均一低变)'), (1.7, 150, CORAL, '游离 ecDNA (>100-500!极速耐药)')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, 'AmpliconArchitect（Deshpande et al., Nat Commun 2019）构图机制',
               ('1. 抓取拷贝数突然飙升 `CN > 4.5` 的扩增种子区段及全组跨端异常配对读段；',
                '2. 构建 **`Copy-Number-Aware Breakpoint Graph`**（同时约束流守恒与绝对深度权值）；',
                '3. 若能在高深区间内搜寻出头尾闭合的自循环流路径且跨接高可信 `split reads`，判定为 **Circular (`ecDNA`)**！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, 'ecDNA 除高拷贝数之外的第二个杀手锏：开放染色质与增强子劫持',
               ('• 游离环形微结构缺乏正常染色体高阶紧缩包装，致使全环高度核小体开放（`ATAC` 超高信号）；',
                '• 更常把原本毫不相干的超级增强子与癌基因拼到同一闭环里互相 **顺式劫持（Enhancer Hijacking）**，',
                '  甚至几颗独立 `ecDNA` 抱团形成转录中枢 Hub，使单拷贝基因转录产量同步翻几倍！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '单分子长读长（CoRAL）与 Hi-C 如何为短读断点图一锤定音？',
               ('• 对重排极其碎杂或含重复散落的短读环，引入 PacBio HiFi 长读长单一分子通读嵌合接缝，并用 Hi-C 查看整个核内广域反式接触分布加以确证！',), MUTED)

    s.foot('Deshpande et al., Nat Commun 2019 (AmpliconArchitect); Wu et al., Nature 2019 (ecDNA chromatin & hubs).')
    return s.save(dict(
        amplicon_ref='Deshpande et al., Nat Commun 2019',
        ecdna_copy_surge=[100, 500],
        graph_type='Copy-Number-Aware Breakpoint Graph',
    ))


def bfb_rearrangements():
    s = CancerSVG('21-04-sv-breakpoint-complex-rearrangement-bfb.svg',
                  '复杂结构变异拓扑区分：断裂–融合–桥（BFB）阶梯与 Fold-back 倒位',
                  '失端粒姐妹染色单体粘融拉断的BFB循环留出16→8→4→2几何级数阶梯，并充斥<20 kb自我掉头Fold-back倒位连接，须依赖WGS而非WES解析', 920)
    pair(s, 678,
         ('BFB 循环标志指纹：几何递减台阶 + 近距自我折返倒位', '姐妹单体粘断循环造成 16→8→4→2 梯阶与密集 <20 kb Fold-back 边'),
         ('WGS 强制刚需：全外显子 WES 对复杂重排几近失明', '九成结构断点摔入深内含子及间区，须配对 30–60× WGS 方能还原拓扑'))

    smart_card(s, 78, 266, 678, 286, SKY, 'BFB 循环在长臂边界处留出的“阶梯拷数落差（16 → 8 → 4 → 2）”示意图', (), BLUE)
    xp, yp = axes(s, 178, 350, 245, 116, [0, 20, 40], [0, 8, 18], 45, 19, '染色体近端粒位置方向 (Mb)', '绝对整数拷贝数', xmin=0)
    steps = [(2, 16), (10, 16), (10, 8), (18, 8), (18, 4), (27, 4), (27, 2), (42, 2)]
    s.poly([(xp(x), yp(y)) for x, y in steps], BLUE, 3)
    key(s, 455, 382, '阶梯跃迁 Fold-back', BLUE)
    key(s, 455, 418, '间隔常 <20 kb 掉头!', CORAL)

    smart_card(s, 78, 572, 678, 224, ROSE, '为什么端粒损耗常一步步把癌细胞推入 BFB → ecDNA 恶性演进？',
               ('• 每次分裂拉断双着丝粒桥都把末端邻近癌基因（如 `CCND1 / ERBB2`）反向加倍一轮；',
                '• 当剧烈不稳定的长级联桥体发生二次破碎断落环化后，整串增幅区域就常进化蜕变为极难压制的游离 `ecDNA`！'), CORAL)

    smart_card(s, 842, 266, 678, 252, MINT, '三大复杂扩增拓扑快速生信分类速查卡（AmpliconClassifier）',
               ('• **`Chromothripsis`**：严格 2 态振荡 + 4 向均等 25% + 交错保持杂合 LOH；',
                '• **`BFB`**：单侧楼梯级数递减 + 阶梯交界密集 **`< 20 kb Fold-back Inversions`**；',
                '• **`ecDNA`**：闭合多高流环形图谱 + 极高离散度（拷贝动辄飙超百份且常跨染色体融合）！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '结构重排分析硬件配置底线（WES 禁区提示）',
               ('• 研究体细胞复杂结构灾变、融合扩增与染色体碎裂时，必须做 **`≥ 30–60×` 配对 WGS**（切忌用 WES 强拼 SV 断点），且条件允许时联加三代长读长消除重复区暗角！',), MUTED)

    s.foot('Luebeck et al., Nat Genet 2023 (AmpliconClassifier); Zakov et al. (BFB Fold-back inversions <20 kb).')
    return s.save(dict(
        bfb_ladder=[16, 8, 4, 2],
        foldback_gap_kb=20,
        min_wgs_depth_x=[30, 60],
    ))


FIGURES = [
    cosmic_96,
    sigprofiler_nmf,
    endo_vs_exo_sigs,
    chromothripsis_shatterseek,
    ecdna_amplicon,
    bfb_rearrangements,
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
