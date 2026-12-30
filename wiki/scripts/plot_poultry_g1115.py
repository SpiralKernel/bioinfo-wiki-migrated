#!/usr/bin/env python3
"""Build ten editable teaching SVGs for Topic 13 Chapters 11–15."""

from argparse import ArgumentParser
from pathlib import Path
import sys

sys.dont_write_bytecode = True

from plot_poultry_g13 import OUT, PoultrySVG
from plot_reading import (
    recessive_lethal_depletion,
    ige_feather_pecking,
    heat_stress_thi,
    blupf90_hiblup_pipeline,
    optisel_and_qtldb,
)
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROSE,
    SAND, SKY, TEAL, axes, center, key, pair,
)


def pangenome_pav_liftoff():
    s = PoultrySVG('13-11-chicken-pangenome-pav-and-liftoff.svg',
                   '鸡图泛基因组与 PAV 深度防伪：捕获非参考变异及 Liftoff 排除微染色体漏注',
                   '单一 GRCg7w/b 丢失地方鸡与抗病插入；构造鸡图泛基因组后须用 Liftoff 重投射与测序深度防止微染色体漏注假缺失', 920)
    pair(s, 678,
         ('多品种鸡图泛基因组（PGGB / Minigraph-Cactus）', '接纳来航、褐壳及地方蛋鸡结构插入，配合 PanGenie 短读长分型'),
         ('高 GC 微染色体“注释漏切假 PAV 缺失”排查闭环', 'Liftoff / miniprot 同源对齐与原始 WGS 深度双重否定伪缺失'))

    smart_card(s, 78, 266, 678, 174, SKY, '为什么蛋鸡科研也需要跨出单一 GRCg7b/w 参考线？',
               ('商用来航纯系经历极端闭锁瓶颈丢失大量古老序列；中国地方绿壳、乌骨与散养耐逆蛋鸡携带着丰富非参考 SV 插入！',
                '图泛基因组把多组装差异纳为气泡路径（Bubble），让地方鸡与商业系同图共比。'), BLUE)
    smart_card(s, 78, 458, 678, 174, MINT, 'PanGenie 低成本推广到大规模蛋鸡群',
               ('一旦利用几份高质量三代组装搭建好分相图泛基因组气泡 VCF，后续上千只鸡直接拿常规 Illumina 短读长 k-mer',
                '就能高准确分型大插入 SV 与免疫多态区域！'), TEAL)
    smart_card(s, 78, 650, 678, 164, PALE, '分染色体建图铁律',
               ('宏、微染色体及 chr16 MHC 高多态区必须预先分染色体群建图，严禁全基因组盲目混缠成毛球（Hairball）。',), MUTED)

    smart_card(s, 842, 266, 678, 184, ROSE, '蛋鸡特有 PAV 灾难：微染色体高 GC 引发预测漏切伪装基因丢失！',
               ('鸡 chr11–38 微染色体 GC 高达 50%–65% 且外显子极短；对多个品种各自从头跑 BRAKER 注释后再跑 OrthoFinder，',
                '往往发现“某地方鸡丢了一大批微染色体基因”，其实只是局部测序覆盖薄或模型漏预测！'), CORAL)
    smart_card(s, 842, 468, 678, 174, MINT, '两步铁证剔除假 PAV（Liftoff + 原始深度互验）',
               ('1. 用 Liftoff / miniprot 把全泛基因 CDS 反向强制重比对至裸基因组，完整 ORF >90% 覆盖即还原为存在；',
                '2. 组装有缺口者再查原鸡未组装原始 FASTQ 是否高深度覆盖该外显子！'), TEAL)
    smart_card(s, 842, 660, 678, 154, SAND, 'Heaps 开放曲线验证注意',
               ('仅在经 Liftoff 净化后的真物理存在基因集上运行多轮随机置换绘制 Heaps 开放生长包络带！',), GOLD_INK)

    s.foot('鸡图泛基因组架构结合 Topic 12 Minigraph-Cactus / PanGenie / Liftoff 规范，严控微染色体高 GC 假缺失。')
    return s.save(dict(
        pipeline=['Minigraph-Cactus / PGGB', 'PanGenie k-mer genotyping', 'Liftoff CDS projection >90%'],
        micro_gc_trap_pct=[50, 65],
    ))


def alve_insertion_catalog():
    s = PoultrySVG('13-11-chicken-alve-insertion-catalog.svg',
                   '鸡内源禽白血病病毒（ALVE）多态图谱与跨界断点精确定位',
                   'ALVE 兼具品系指纹与慢羽/耐受等表型效应，禁止简单硬屏蔽全 N 丢弃；须抓取“染色体边界 + LTR”断点精准入库', 920)
    pair(s, 678,
         ('鸡基因组内 ALVE / EAV-HP 插入多态双面角色', '既是商业纯系重要遗传指纹（如 ev21），也干扰病毒检测'),
         ('短读长 / 长读长精准 Call 非参考 ALVE 插入准则', '禁止靠内部计数估多态，唯一真金标准是跨边界 Split-reads'))

    smart_table(s, (78, 224, 462, 756), 270, 68,
                ('内源病毒特征', '典型代表位点', '在蛋鸡育种与生信中的双重意义'),
                [('固定与分离并存', 'ALVE1 / ALVE3 / ev21', '部分纯系固定作指纹，某些编码残余干扰外源毒'),
                 ('直接调控宿主表型', 'SLCO1B3 EAV-HP (蓝壳)', '4.2 kb 插入激活邻近基因，形成显性高价值性状'),
                 ('RepeatMasker 坑', '把全部 LTR 打成 N 硬屏蔽', '错把多态功能位点当作无效垃圾抹零失去分析权')],
                color=BLUE, highlights=(1, 2), font_size=15)

    smart_card(s, 78, 560, 678, 254, SAND, '为什么绝对禁止拿“比对到 ALVE 内部序列的读段数”判断新插入？',
               ('每只正常鸡本身已拥有几十份序列几乎一模一样的内源 ALVE / EAV-HP 固有拷贝；',
                '内部比对覆盖度只能证明“鸡带内源成分”，根本分不清读段究竟来自哪一条染色体的哪个古老位点或新多态位点！'), GOLD_INK)

    smart_card(s, 842, 266, 678, 184, MINT, '非参考 ALVE 多态精准调用法（obsERVer / MELT / TEFLoN）',
               ('唯一确凿证据是同时跨越物理插入断口两端的读段信息：',
                '• Discordant Mate：配对双端一端唯一锚定单拷贝宿主坐标，另一端落进 ALVE LTR；',
                '• Split-read：单条长/短读段从宿主唯一侧翼直接跨切进 5′ 或 3′ LTR 边界！'), TEAL)
    smart_card(s, 842, 468, 678, 174, SKY, '完善参考面板前置：务必纳入完整 chrW 序列',
               ('鸡 chrW 异染色质是内源逆转录病毒极大聚集库；漏掉 chrW 的参考库会把 W 上海量内源读段逼往常染色体伪造假断点！',), BLUE)
    smart_card(s, 842, 660, 678, 154, PALE, '三代长读长一网打尽',
               ('若条件允许利用 HiFi / ONT 跨过完整 ~7.5 kb 全长病毒直入两侧唯一宿主旁侧序列，是定锚纯杂合终极答案。',), MUTED)

    s.foot('ALVE 多态定位依靠唯一宿主旁侧 + LTR 跨界断点（obsERVer 等专用工具）；分析母鸡样品切忌缺失 chrW。')
    return s.save(dict(
        elements=['ALVE', 'EAV-HP', 'ev21'],
        valid_evidence=['discordant_mate_host_LTR', 'split_read_breakpoint'],
        requires_chrW=True,
    ))


def sst_and_inovo_sexing():
    s = PoultrySVG('13-12-sst-fertility-and-inovo-sexing.svg',
                   '繁殖持续力（SST 储精腺）与禁杀公雏前沿：孵前蛋内性别鉴定技术矩阵',
                   '母鸡 UVJ 储精腺可令单次授精连续产出受精卵 10–14+ 天；面对禁扑杀法规已涌现第 9 天 E1S 生测与第 11–14 天高光谱两翼方案', 920)
    pair(s, 678,
         ('母鸡输卵管储精腺（SST）延长有效受精天数', '单次输精保活 10–14+ 天：靠 UVJ 局部免疫抑制与脂能稳态调控'),
         ('两代“孵前蛋内性别鉴定（In-ovo Sexing）”对比', '第 9 天尿囊液 E1S（痛觉前，广谱）vs 第 11–14 天高光谱（无损，限羽色）'))

    smart_card(s, 78, 266, 678, 184, MINT, '为什么蛋鸡种鸡场特别看重储精腺（SST）受精持续期？',
               ('母鸡子宫–阴道结合部（UVJ）管状储精腺能让单次人工授精精子静默保活长达 10–14+ 天并持续受精产蛋；',
                '该性状直接决定父母代种鸡场每周人工授精频次与劳力成本！UVJ 差异转录与 GWAS 显著富集 TGF-β 免疫耐受及脂转运基因。'), TEAL)
    smart_card(s, 78, 468, 678, 174, SKY, '公鸡精液质控表型与遗传相关',
               ('把精液量、精子密度及前向活力纳入父系纯系（A×B）选择指数，防止过度单向压低体重引发授精率崩溃。',), BLUE)
    smart_card(s, 78, 660, 678, 154, PALE, '法规变革背景',
               ('在德/法等国逐步禁止孵出后扑杀一日龄商品公雏大趋势下，“孵出前剔除雄胚蛋”正重构蛋鸡繁殖遗传接口。',), MUTED)

    smart_table(s, (842, 998, 1254, 1520), 270, 74,
                ('孵前鉴定路线', '操作原理与时间窗', '品种普适性与生信/成本评估'),
                [('生物标志法', '第9天抽微量尿囊液测雌酮硫酸盐 E1S', '早于痛觉发育且全品种通用，需微孔激光采样'),
                 ('高光谱成像', '第11–14天 400–1000 nm 无创光学透射', '完全不破壳无损伤，强依赖胚期羽色分化差异'),
                 ('早胚分子标记', '微量羊水/膜测 chrW (HINTW) 或转基因光标记', '高精准但受限于采样速度或跨国基因编辑法规')],
                color=BLUE, highlights=(0, 1), font_size=15)

    smart_card(s, 842, 608, 678, 206, SAND, '遗传育种与高光谱工程耦合新机会',
               ('为了让高光谱模型（PCA / LDA / 深度学习）在第 11 天即获得极高区分率，育种公司开始反过来利用',
                'chrZ 伴性黑/褐胚羽多态（扩充对比度）配合光学特征筛选高对比亲本品系！',), GOLD_INK)

    s.foot('SST 保活 10–14+ 天；第 9 天尿囊液 Estrone sulfate 见 Einspanier 等；高光谱一般窗口在第 11–14 胚龄。')
    return s.save(dict(
        sst_sperm_storage_days=[10, 14],
        in_ovo_routes=['Day 9 allantoic estrone sulfate (E1S)', 'Day 11-14 VIS/NIR hyperspectral (400-1000 nm)'],
    ))


def flhs_multiomics():
    s = PoultrySVG('13-15-layer-flhs-fatty-liver-multiomics.svg',
                   '高产代谢陷阱：脂肪肝出血综合征（FLHS）脂输出轴与组学偏斜双防线',
                   '蛋鸡每日 5–6 g 卵黄脂全靠肝从头合成；高能笼养压破 MTTP/APOB 外排引发破裂出血，测序必除 VTG 偏斜防颠倒因果', 920)
    pair(s, 678,
         ('蛋鸡脂肪肝出血综合征（FLHS）病理多组学轴', 'SREBP1/FASN 合成暴走 + MTTP/APOB 运输出口堵塞 + 盲肠胆汁酸失衡'),
         ('FLHS 肝转录组致命假象：健康对照高表达 VTG 反向扭曲病肝！', '不剥离极高表达卵黄基因计算 sizeFactor 会把正常炎性通路标成假反常'))

    smart_card(s, 78, 266, 678, 174, SKY, '特殊生理负担：日产 5–6 g 卵黄脂的单一肝脏',
               ('不像哺乳动物脂肪组织也参与大量合成，鸡体内绝大多数脂肪酸从头合成集中在肝脏完成；',
                '高产周期叠加持久高雌激素下，肝细胞每天必须向外泵出极其惊人的极低密度脂蛋白。'), BLUE)
    smart_card(s, 78, 458, 678, 174, ROSE, 'FLHS 破裂机制：脂质合成暴走（FASN）遇上外排限速（MTTP/APOB）',
               ('高能日粮限制活动进一步点燃 SREBP1 / FASN / SCD 脂肪堆积，当微粒体甘油三酯转运蛋白 MTTP 与 APOB 合成',
                '因内质网应激跟不上外排节奏时，脂滴撑破肝细胞引发致命腹腔内出血猝死！'), CORAL)
    smart_card(s, 78, 650, 678, 164, MINT, '盲肠胆汁酸–肝肠轴切入',
               ('肠道菌群失调降低次级胆汁酸激活核受体 FXR/TGR5，进一步削弱肝胆固醇排泄与抗氧化稳态。',), TEAL)

    smart_card(s, 842, 266, 678, 198, ROSE, 'FLHS 转录组最高频翻车现场：与第 09 篇反向发作的文库偏斜',
               ('正常健康产蛋对照肝里 VTG1/2/3 与 APOVLDLII 狂占文库一半 reads；',
                '而重度 FLHS 病肝往往伴随卵巢萎缩、雌激素降、VTG 断崖下跌！',
                '这导致普通 TPM 或未去极值的相对定量里，FLHS 病肝看似“上百个不相关的正常代谢酶全被高表达”——全系测序占比重分配假象！'), CORAL)
    smart_card(s, 842, 482, 678, 166, MINT, 'FLHS 差异分析强制纠偏流程',
               ('1. 运行 DESeq2 / edgeR 前从计数矩阵临时移除 VTG/APOVLDLII/APOB 等分泌巨头重新估计 sizeFactors；',
                '2. 或以细胞级外源 ERCC Spike-in 标定真实绝对变化，验证内质网应激标志真假上调。'), TEAL)
    smart_card(s, 842, 666, 678, 148, SAND, '遗传与营养选育联动',
               ('联合高通量血清甘油三酯、肝脂变评分（B 超/死后分级）做 GWAS 剔除极易发脂代谢堵车纯系。',), GOLD_INK)

    s.foot('蛋鸡卵黄日脂需求约 5–6 g/天全部源于肝脏；FLHS 组学分析务必与第 09 篇组分偏斜矫正联动处理。')
    return s.save(dict(
        daily_yolk_lipid_g=[5, 6],
        pathways=['SREBP1/FASN synthesis', 'MTTP/APOB export bottleneck', 'cecal bile acid FXR axis'],
        skew_fix='remove VTG/APOVLDLII when estimating sizeFactors or use ERCC',
    ))


def ibv_and_anp32a():
    s = PoultrySVG('13-15-ibv-false-layer-and-anp32a.svg',
                   '蛋鸡病毒防线前沿：IBV 假母鸡综合征与 ANP32A (N129I/D130N) 抗流感基因编辑边界',
                   '雏鸡早龄感染 IBV 摧毁输卵管制造无蛋“假母鸡”；CRISPR 编辑 ANP32A 阻断 9/10 低剂量流感但高剂量病毒劫持 ANP32B/E 逃逸', 920)
    pair(s, 678,
         ('传支 IBV 摧毁雏鸡苗勒管造出高耗料“假母鸡”', '表面鸡冠红润每日蹲窝，剖检却系输卵管闭锁囊肿零产蛋'),
         ('Idoko-Akoh 等 (Nat Commun 2023)：ANP32A 编辑与逃逸真相', 'N129I + D130N 挡住 9/10 低剂感染，高剂迫使病毒改用 ANP32B/E'))

    smart_card(s, 78, 266, 678, 184, SAND, '蛋鸡生产隐形大损：传染性支气管炎（IBV）“假母鸡综合征”',
               ('雏鸡出壳后 1–14 天内感染嗜生殖/肾型 IBV（如 QX 株），病毒严重毁损尚在分化的输卵管苗勒管上皮；',
                '母鸡成年后卵巢正常排卵、外观鸡冠鲜红、天天进窝，却因输卵管局部闭锁形成巨大积液囊肿彻底无法下蛋！'), GOLD_INK)
    smart_card(s, 78, 468, 678, 174, SKY, '生信记录清洗与黏膜抗性挖掘',
               ('评估核心群产蛋率必须挑出早龄疫情引起的零产蛋“假母鸡异常群”，避免拉歪纯种遗传力估算；',
                '抗性育种聚焦呼吸道及生殖道早期干扰素应答、IgA 及 Chr16 MHC-B 病毒清除效率。'), BLUE)
    smart_card(s, 78, 660, 678, 154, PALE, '成年期温和感染警示',
               ('开产期遭受温和 IBV 攻毒虽不致完全绝产，但可直接破坏壳腺上皮产出褶皱蛋与沙皮蛋！',), MUTED)

    smart_card(s, 842, 266, 678, 184, MINT, '抗禽流感宿主编辑突破：ANP32A (N129I + D130N)',
               ('甲型流感病毒聚合酶依赖鸡宿主核蛋白 ANP32A 辅佐复制（Idoko-Akoh 等, Nat Commun 2023）；',
                'CRISPR 精准替换 N129I 与 D130N 后，正常低剂量 H9N2 攻毒下 9/10 (90%) 编辑鸡完全未受感染且健康无异常！'), TEAL)
    smart_card(s, 842, 468, 678, 174, ROSE, '高剂量突破逃逸红线：单基因编辑绝非免死金牌',
               ('当承受极高病毒载量攻毒时发生突破感染：测序揭露病毒一面突变聚合酶 PB2/PA 适应，',
                '另一面直接转头征用鸡体内同族替补蛋白 ANP32B 与 ANP32E！'), CORAL)
    smart_card(s, 842, 660, 678, 154, SKY, '未来协同编辑战略结论',
               ('为彻底堵死高突变 RNA 病毒进化逃逸通道，未来抗流感设计必须迈向 ANP32A + ANP32B + ANP32E 多靶联合敲变。',), BLUE)

    s.foot('Idoko-Akoh et al., Nat Commun 2023 (ANP32A N129I/D130N: 9/10 protected low-dose, high-dose escape via ANP32B/E)。')
    return s.save(dict(
        anp32a_edits=['N129I', 'D130N'],
        reference='Idoko-Akoh et al., Nat Commun 2023',
        low_dose_protected=[9, 10],
        escape_paralogs=['ANP32B', 'ANP32E'],
        ibv_risk='false_layer_syndrome_1_14_days',
    ))


FIGURES = (
    pangenome_pav_liftoff,
    alve_insertion_catalog,
    recessive_lethal_depletion,
    sst_and_inovo_sexing,
    ige_feather_pecking,
    heat_stress_thi,
    blupf90_hiblup_pipeline,
    optisel_and_qtldb,
    flhs_multiomics,
    ibv_and_anp32a,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='poultry-g1115-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
