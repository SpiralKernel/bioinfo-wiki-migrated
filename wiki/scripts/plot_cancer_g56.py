#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 21 Chapters 05–06."""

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


def tmb_calibration():
    s = CancerSVG('21-05-tmb-wes-vs-panel-ffpe-calibration.svg',
                  '肿瘤突变负荷（TMB ≥ 10 mut/Mb）：小 Panel 泊松方差与热点富集偏差陷阱',
                  'FDA批准TMB>=10 mut/Mb泛癌免疫指征；但靶向Panel覆盖<0.8-1.0 Mb方差极大，且塞满高频驱动热点与未滤FFPE/私有SNP会系统把低TMB病人伪推越线', 920)
    pair(s, 678,
         ('小靶向 Panel（< 0.8 Mb）直接算裸突变的双重虚高崩盘', '① 热点癌基因富集拉高分子；② 靶区过窄令泊松抽样方差在 6–15 间剧烈跳动'),
         ('临床级标准化 TMB（≥ 1.0–1.5 Mb）必须死守四关校准', '扣已知 COSMIC 热点偏差 + 严除 FFPE F1R2 + PoN/gnomAD 抑私有种系污染'))

    smart_card(s, 78, 266, 678, 286, ROSE, '同一肿瘤样本（真 WES TMB = 8 mut/Mb，实属阴性）在不同 Panel 的失真对比', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0, 12, 22], 2.5, 24, '测序靶区与口径方案', '测算表观 TMB (mut/Mb)', xmin=0)
    s.line(xp(1.2), yp(10), xp(2.5), yp(10), GOLD_INK, 1.8, dash='5 4')
    for x0, val, fill, lbl in [(0.7, 8.0, TEAL, '标准 WES (~34 Mb): 8.0 真实'), (1.7, 13.8, CORAL, '未校小Panel(含热点): 13.8 误超10!')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, '为什么小基因 Panel 算 TMB 必须“主动扣除已知高频驱动热点”？',
               ('• 一块 1.0 Mb 的商业癌症 Panel 上塞着全人类最容易在肿瘤中被正选择出的 400 颗明星驱动基因（如 TP53, KRAS, PIK3CA）；',
                '• 拿这种专门挑出来突变密集的区段当成全外显子无偏平均背景，算出的 TMB 天然就比 WES 虚高出一截，必须按规范剔除驱动热点并对标 WES 曲线标定！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '国际 Friends of Cancer Research / FDA TMB 标准化最低硬标准',
               ('1. 有效高质量编码区靶向长度至少 **`≥ 1.0–1.5 Mb`**（低于 0.5–0.8 Mb 泊松抽样不具备定量意义）；',
                '2. 明确统一是否纳入同义突变（某些主流 Panel 如 FoundationOneCDx 采用特定“包含部分同义突变但去热点+去胚系预测”之专用口径）；',
                '3. 若是 **`FFPE` 且缺配对正常血** 的孤本，极易将几颗未洗干净的 `C>T` 损伤和私有 SNP 计入分子假过 `10`！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '联动警告：高 TMB 但若发生 HLA LOH 或 B2M 失活怎么办？',
               ('• 计算 TMB-H 指征时不可忘记前章专题十九（免疫信息学）：哪怕高达 25 mut/Mb，如果肿瘤已双侧失去 `B2M` 抗原递呈，单抗疗效照样大打折扣！',), MUTED)

    s.foot('FDA KEYNOTE-158 (>= 10 mut/Mb); Merino et al. (Friends of Cancer Research TMB Harmonization >= 1.0-1.5 Mb).')
    return s.save(dict(
        fda_cutoff_mut_mb=10,
        min_panel_mb=[1.0, 1.5],
        key_confounders=['Driver hotspot bias', 'Small panel Poisson variance', 'FFPE/Tumor-Only germline'],
    ))


def msisensor_dmmr():
    s = CancerSVG('21-05-msisensor-dmmr-microsatellite-instability.svg',
                  '微卫星不稳定性（MSI-H / dMMR）：MSIsensor 卡方长度偏移检测',
                  'dMMR错配修复缺失使DNA重复序列滑移拉长缩短；MSIsensor对比配对正常与肿瘤10-25 bp微卫星位点直方图，卡方检出偏移百分比判定MSI-H', 920)
    pair(s, 678,
         ('稳定 MSS vs 错配失灵 MSI-H 微卫星直方图差异', '正常组织稳锁单峰长度；dMMR 癌组织重复链滑脱向两翼分散拉宽！'),
         ('MSIsensor（Niu 2014）位点筛选核心边界', '优选 10–25 bp 侧翼完整跨通位点，回避 >30 bp 短读极易发滑移噪的巨长串'))

    smart_card(s, 78, 266, 678, 286, SKY, '典型 `[A]16` 微卫星位点在正常血 vs dMMR 肿瘤中的读段重复长度直方图', (), BLUE)
    xp, yp = axes(s, 178, 350, 245, 116, [10, 14, 18], [0, 50, 100], 20, 112, '微卫星重复单元实测长度 (bp)', '读段占比 %', xmin=9)
    mss = [(13, 4), (15, 18), (16, 94), (17, 14), (18, 2)]
    msi = [(11, 22), (12, 46), (13, 58), (14, 48), (15, 34), (16, 38)]
    s.poly([(xp(x), yp(y)) for x, y in mss], BLUE, 3)
    s.poly([(xp(x), yp(y)) for x, y in msi], CORAL, 3)
    key(s, 455, 382, 'Normal/MSS (尖聚16)', BLUE)
    key(s, 455, 418, 'Tumor MSI-H (散滑移!)', CORAL)

    smart_card(s, 78, 572, 678, 224, MINT, 'MSIsensor（Niu et al., Bioinformatics 2014）统计判定逻辑',
               ('• 逐位点使用 Pearson 卡方检验比较 Tumor vs Normal 的长度向量分布，统计满足显著偏离的不稳定位点百分比；',
                '• 经典 WES 口径常取 **`> 3.5%`**, 大 Panel / MSIsensor-pro 多按校准基准设 **`≥ 10%–20%`** 为 **`MSI-H`**！'), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, 'Panel 设计中 MSIsensor-pro 无配对单样本校准前提条件',
               ('• 用 `MSIsensor-pro` 跑无配对正常对照的纯肿瘤单样时，必须拿同样建库工艺的 ≥ 20 例已知 MSS 正常样建好基准基线期望表；',
                '• 并且目标靶向 Panel 内部务必专门设计塞入足量 **`≥ 50–100` 个覆盖稳定的 `10–25 bp` 微卫星座**方具统计稳定性！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, ROSE, '短读长跨越超长单碱基均聚串（> 25–30 bp）伪影警报',
               ('• 普通 150 bp 测序遇到长达 > 30 bp 的纯 A 串时不仅 PCR 链自身高度打滑造假峰，而且两端侧翼序列常落到串联外面无法定量计数长度！',), CORAL)

    s.foot('Niu et al., Bioinformatics 2014 (MSIsensor chi-square length drift across paired tumor-normal loci).')
    return s.save(dict(
        msisensor_ref='Niu et al., Bioinformatics 2014',
        wes_cutoff_pct=3.5,
        panel_cutoff_pct=[10, 20],
        ideal_locus_len_bp=[10, 25],
    ))


def hrd_hrdetect():
    s = CancerSVG('21-05-hrd-loh-tai-lst-and-hrdetect-brcaness.svg',
                  '同源重组缺陷（HRD）：LOH + TAI + LST ≥ 42 疤痕 vs 全基因组 HRDetect',
                  '单查BRCA1/2突变会漏掉表观甲基化沉默型同源修复缺陷；LOH/TAI/LST之和>=42抓三大染色体大疤痕；Davies(2017) HRDetect联合SBS3与ID微同源精确抓BRCAness', 920)
    pair(s, 678,
         ('MyChoice 三大基因组疤痕加总 ≥ 42（无需有 BRCA 编码突变）', '捕获 BRCA1/RAD51C 启动子沉默引起的同源修复破坏，指导 PARP 抑制剂'),
         ('HRDetect（Davies 2017）与“回复突变”耐药陷阱', '融合 SBS3+ID微同源+重排达最高精，但顺铂后产生回复突变依然擦不掉旧疤痕！'))

    smart_card(s, 78, 266, 678, 286, SAND, '临床三大基因组结构疤痕（HRD Score = LOH + TAI + LST ≥ 42）精确几何界定', (), GOLD_INK)
    for y0, fill, col, title, desc in [
        (332, SKY, BLUE, '1. HRD-LOH（杂合缺失大区段）', '跨度 > 15 Mb 但短于整条染色体全长之单亲等位丢失区间数量'),
        (398, MINT, TEAL, '2. TAI（端粒等位基因不平衡）', '由着丝粒之外沿臂一直延申至端粒终点仍呈现不对称偏移区段数'),
        (464, ROSE, CORAL, '3. LST（大尺度状态转换）', '滤除 ≤ 3 Mb 小噪点后，两侧相邻区段皆 ≥ 10 Mb 且发生不同拷态断点跃迁数'),
    ]:
        s.rect(108, y0, 616, 52, fill, r=7, stroke=col, stroke_width=2)
        s.text(124, y0 + 22, title, 12, col, weight=700)
        s.text(124, y0 + 42, desc, 11, INK)

    smart_card(s, 78, 572, 678, 224, SKY, 'HRDetect（Davies et al., Nat Med 2017）全基因组六特征 LASSO 模型',
               ('• 强强融合 **`SBS3`、`SBS8`、`微同源介导缺失 ID 比例`、`RS3 / RS5` 重排特征与 `HRD-LOH`**；',
                '• 当概率跨过 `≥ 0.7` 阈值时几乎全数揪出连同外显子测序漏网的隐形 `BRCA1/2` 表观沉默缺陷！'), BLUE)

    smart_card(s, 842, 266, 678, 252, ROSE, '为什么商业靶向小 Panel 无法照搬运行原汁原味 HRDetect？',
               ('• `HRDetect` 权重最高的前几大核心引擎极度依赖 **全基因组成千例微同源小缺失 (`ID`) 与全染色体间重排特征 (`RS3/RS5`)**；',
                '• 一张仅测一两个 Mb 的捕获 Panel 既凑不出几个真微同源缺失，也几乎看不全内含子间重排断点！'), CORAL)

    smart_card(s, 842, 538, 678, 258, PALE, '历史伤疤不会自己愈合的耐药大坑：BRCA 回复突变（Reversion Mutation）',
               ('• 在经受铂类或 PARPi 长期洗礼后，癌细胞可新发生二次内部移码修复 `BRCA` 阅读框恢复功能；此时病人去年在 DNA 留下的 **`HRD ≥ 42`** 大疤痕纹丝不动依然阳性，临床却早已彻彻底底耐药失效！',), MUTED)

    s.foot('Davies et al., Nat Med 2017 (HRDetect >= 0.7); MyChoice HRD scar score = LOH + TAI + LST >= 42.')
    return s.save(dict(
        hrdetect_ref='Davies et al., Nat Med 2017',
        hrd_score_cutoff=42,
        hrdetect_prob_cutoff=0.7,
        scars=['HRD-LOH (>15 Mb)', 'TAI', 'LST (>=10 Mb)'],
    ))


def cfdna_fragmentomics():
    s = CancerSVG('21-06-cfdna-fragmentomics-167bp-vs-145bp.svg',
                  '血浆 cfDNA 片段组特征（167 bp vs ~145 bp）与克隆性造血 CHIP 防坑铁律',
                  '正常细胞核小体凋亡留167 bp峰而肿瘤ctDNA因去H1连接臂左移浓缩于~145 bp (135-150 bp)；高龄正常白细胞CHIP带TP53/DNMT3A极易混假须配Buffy Coat排雷', 920)
    pair(s, 678,
         ('片段长度物理签名：167 bp 核小体核心 vs ~145 bp ctDNA', '虚拟筛选 90–150 bp 片段窗口可无损成倍富集低丰度循环肿瘤 DNA'),
         ('老年人血液最大假阳性炸弹：克隆造血 CHIP (TP53/DNMT3A)', '必须同抽患者同管白细胞层 Buffy Coat 同步深测方排除血源伪影！'))

    smart_card(s, 78, 266, 678, 286, SKY, '血浆游离 DNA 双端插入片段长度（Insert Size）特征分布对比', (), BLUE)
    xp, yp = axes(s, 178, 350, 245, 116, [100, 145, 167, 200], [0, 50, 100], 210, 112, '血浆 cfDNA 插入长度 (bp)', '片段密度分布', xmin=90)
    wbc_cf = [(110, 4), (135, 14), (155, 42), (167, 96), (178, 38), (195, 8)]
    ct_cf = [(105, 14), (125, 48), (145, 86), (158, 42), (167, 22), (185, 6)]
    s.poly([(xp(x), yp(y)) for x, y in wbc_cf], MUTED, 2.8)
    s.poly([(xp(x), yp(y)) for x, y in ct_cf], CORAL, 3)
    key(s, 455, 382, 'ctDNA 左移 (~145bp)', CORAL)
    key(s, 455, 418, '正常凋亡主峰 (167bp)', MUTED)

    smart_card(s, 78, 572, 678, 224, MINT, '为何肿瘤释放的 ctDNA 比正常白细胞短了 ~20 bp 且呈 10 bp 振荡？',
               ('• 正常核小体核心（`~147 bp`）外紧锁 `~20 bp` H1 接头蛋白 = 经典的 `167 bp` 尖峰；',
                '• 肿瘤染色质疏松脱落 H1 连接臂被核酸酶从裸露大螺旋一侧顺 10 bp 螺距修剪至 **`~135–150 bp`**！'), TEAL)

    smart_card(s, 842, 266, 678, 252, ROSE, '致命误诊防范：克隆性造血 CHIP 假冒复发转移！',
               ('• 临床统计：在 `> 60–70` 岁健康人群中高达 10%–20% 存在外周正常白细胞携带良性扩增突变；',
                '• 除 **`DNMT3A / TET2 / ASXL1`** 外，竟然极高频出现跟所有实体瘤共享的 **`TP53 / KRAS`** 体细胞突变！',
                '• 不配对测 **同一离心管的底层白细胞层 (Buffy Coat `WBCs`)**，根本无法把血液自生假阳性剔出去！'), CORAL)

    smart_card(s, 842, 538, 678, 258, PALE, '组织与血浆联测时的采血管防细胞破裂规范',
               ('• 若普通 EDTA 采血管静置超 `4 小时` 未离心，大批活白细胞会在管内溶血放出海量基因组碎 DNA，瞬间将极罕见的 ctDNA 信号彻底稀释归零（必用 `Streck` 保存管或即时双离心）！',), MUTED)

    s.foot('Cristiano et al., Nature 2019 (DELFI ctDNA 135-150 bp vs 167 bp); Razavi et al., Nat Med 2019 (Matched WBCs eliminate CHIP).')
    return s.save(dict(
        wbc_peak_bp=167,
        ctdna_peak_range_bp=[135, 150],
        chip_genes=['DNMT3A', 'TET2', 'ASXL1', 'TP53'],
        required_control='Matched Buffy Coat WBCs',
    ))


def duplex_umi():
    s = CancerSVG('21-06-duplex-umi-error-suppression-ultralow-vaf.svg',
                  'Duplex UMI（Schmitt 2012）双链一致性纠错：测序背景误差压跌破 10⁻⁵–10⁻⁶',
                  '普通深测底噪~0.1%-0.5%埋掉术后MRD；单链SSCS清洗不了单链C>T或8-oxoG体外创伤；Duplex强制互补α与β正反两条原始模板链交叉验真降误差至<10^-5', 920)
    pair(s, 678,
         ('为何单链 UMI (SSCS) 在极低频 < 0.1% MRD 仍翻车？', '若建库前该条单链已遭 C>T 脱氨，扩出整族家族都对齐假突变！'),
         ('Duplex Consensus (DCS) 跨双螺旋两条链交叉锁死', '唯有原正反互补双链均检出同一改变方予以放行，把伪错压破 < 10⁻⁵–10⁻⁶'))

    smart_card(s, 78, 266, 678, 286, MINT, '三代纠错体系的物理错误率本底阶梯对比（Per-Base Error Rate Log10）', (), TEAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2], [0, 8.0], 2.5, 8.6, '测序共识去噪纠错层级', '抑制伪错数量级 (-log10 错误率)', xmin=0)
    for x0, val, fill, lbl in [(0.6, 2.7, CORAL, '常规测序: ~10⁻³ (0.2%)'), (1.35, 4.0, GOLD_INK, '单链 SSCS: ~10⁻⁴'), (2.05, 6.0, TEAL, '双链 Duplex: <10⁻⁵–10⁻⁶!')]:
        bx = xp(x0) - 24
        by = yp(val)
        s.rect(bx, by, 48, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, 'Duplex UMI（Schmitt et al., PNAS 2012）精巧非对称 Y 接头原理',
               ('• 一枚物理双链 DNA 两侧连结非对称随机标签 $(\\alpha, \\beta)$：顺正链测读携带头部 $\\alpha$ 与尾部 $\\beta$，',
                '  而其互补反链在 PCR 后读出恰好呈反转配对之 $(\\beta, \\alpha)$ 标记组合；',
                '• 要求两组 **独立正反方向链家族同时各自拥有 ≥ 2–3 条子代一致支持该变异**方算通过验证！'), BLUE)

    smart_card(s, 842, 266, 678, 252, SAND, '术后微残 MRD 追踪极速策略：Tumor-informed 个性化捕获面板',
               ('• 虽然全外显子跑 Duplex Sequencing 极贵（因每个双链家庭需消耗几万倍冗余测序开销），',
                '• 临床常预先拿病人切下来的原发瘤组织定出 **20–50 个主干高 `CCF` 体细胞突变**，',
                '• 量身定制超小面板做极限高深度 Duplex 追踪，得以稳定检测低至 **`0.01% (10⁻⁴) VAF`** 的微弱复发先兆！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, '谨防“Duplex Family 坍塌率”过低损耗灵敏度',
               ('• 若提取血浆游离总量仅 `5 ng` 而测序原始冗余没跟上，大部分分子仅测通了半边（只捡到正链没捡到互补反链，无法组成完整 Duplex），造成极多原始 DNA 模板白白弃置浪费！',), MUTED)

    s.foot('Schmitt et al., PNAS 2012 (Duplex Sequencing DCS < 1e-5 to 1e-6); Abbosh / Signatera Tumor-informed MRD.')
    return s.save(dict(
        duplex_ref='Schmitt et al., PNAS 2012',
        error_floor_dcs='< 1e-5 to 1e-6',
        ultralow_vaf_target_pct=0.01,
    ))


def ichorcna_mrd():
    s = CancerSVG('21-06-ichorcna-ulpwgs-tumor-fraction-monitoring.svg',
                  'ichorCNA（Adalsteinsson 2017）：0.1× 超低深浅测定量肿瘤组分 TFx 与 MRD 边界',
                  'ichorCNA无需肿瘤先验仅靠约0.1× ULP-WGS全基因组1 Mb分箱HMM模型估出SCNAs及血浆肿瘤组分TFx；精准边界TFx>=3%，早术后<0.5% MRD需换Duplex', 920)
    pair(s, 678,
         ('极低廉全景透视：仅 0.1× ULP-WGS 即看清全局 SCNA 与 TFx', '每百万 1 Mb 大分箱积累数十万 reads 抹平随机方差，免原发瘤先验直接出数'),
         ('不可强越之检测物理学界限：TFx ≥ 3% vs < 0.5% 早期 MRD', '中晚期药耐负荷追踪神器；根治术后微残必须切回 Duplex UMI 面板或联合片段组'))

    smart_card(s, 78, 266, 678, 286, SKY, 'ichorCNA（Nat Commun 2017）随血浆真实肿瘤占比变化的估算保真度边界', (), BLUE)
    xp, yp = axes(s, 178, 350, 245, 116, [0, 3, 10, 25], [0, 10, 28], 27, 30, '真实血浆肿瘤循环占比 TFx %', 'ichorCNA 测出 TFx %', xmin=0)
    ideal = [(0, 0), (25, 25)]
    est = [(0.5, 2.2), (3.0, 3.2), (8.0, 8.1), (15.0, 14.8), (24.0, 24.2)]
    s.poly([(xp(x), yp(y)) for x, y in ideal], MUTED, 1.5, stroke_dasharray='5 4')
    s.poly([(xp(x), yp(y)) for x, y in est], TEAL, 3)
    s.line(xp(3), yp(0), xp(3), yp(28), GOLD_INK, 2, dash='4 3')
    key(s, 455, 382, 'TFx >= 3% 高精贴合', TEAL)
    key(s, 455, 418, '< 3% 基线箱方差限', CORAL)

    smart_card(s, 78, 572, 678, 224, MINT, 'ichorCNA 算法两步核心拆解（Adalsteinsson et al., Nat Commun 2017）',
               ('1. 划出全基因组约 2,500 个 **`1 Mb`** 大窗计算覆盖计数并用 **`LOESS`** 洗掉 GC / Mappability 偏倚；',
                '2. 运行联合多状态隐马尔可夫模型（`HMM`）同时拟合血浆全局 **`Tumor Fraction (TFx)`** 与区段整型拷贝数态！'), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, '中晚期患者动态监控组合拳（ULP-WGS 筛选 → 深度 WES 分型）',
               ('• 当转移性前列腺癌/乳腺癌患者穿刺组织取不到或无法确定该不该花几万元送全外显子液检时：',
                '• 先花极其低廉的费用扫一次 **`0.1× ichorCNA`**，凡实测 **`TFx ≥ 5%–10%`** 的血浆即可直接拿去做深测外显子精准还原纯度倍性！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, ROSE, '慎防拿 0.1× 去强测早癌术后微小残留（< 0.5% TFx）导致假阴误判',
               ('• 对于极低负荷如 0.1% ctDNA 的术后复发早筛患者，大窗口拷贝变动完全淹没在 0.1× 随机背景杂音里；必须改由个性化 `Duplex UMI` 面板追捕点突变！',), CORAL)

    s.foot('Adalsteinsson et al., Nat Commun 2017 (ichorCNA 0.1x ULP-WGS HMM, reliable LOD ~ 3% tumor fraction).')
    return s.save(dict(
        ichorcna_ref='Adalsteinsson et al., Nat Commun 2017',
        ulp_wgs_depth_x=0.1,
        bin_size_mb=1,
        reliable_tfx_lod_pct=3,
    ))


FIGURES = [
    tmb_calibration,
    msisensor_dmmr,
    hrd_hrdetect,
    cfdna_fragmentomics,
    duplex_umi,
    ichorcna_mrd,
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
