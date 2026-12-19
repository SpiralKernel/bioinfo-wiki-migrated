#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 13 Subdomain 02."""

from argparse import ArgumentParser
from pathlib import Path
import sys

sys.dont_write_bytecode = True

from plot_poultry_g13 import OUT, PoultrySVG
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROSE,
    SAND, SKY, TEAL, axes, center, key, pair,
)


def liver_ovary_vldlr():
    s = PoultrySVG('13-04-layer-liver-ovary-vldlr-axis.svg',
                   '蛋鸡生殖内分泌轴：雌激素驱动肝 VTG/APOVLDLII 与 chrZ VLDLR 卵黄摄取',
                   '鸡蛋全套卵黄依赖肝脏合成并经卵母细胞 Z 连锁受体 VLDLR 转运；ro 突变阻塞摄取引发极度高血脂与彻底停产', 920)
    pair(s, 678,
         ('正常产蛋周期“下丘脑–垂体–肝–卵巢”协同闭环', '雌二醇驱动肝合成卵黄蛋白 → 血液输送 → 卵泡高速积累'),
         ('经典 chrZ 连锁“受限排卵 ro”模型遗传证伪', 'VLDLR 点突变切断受体吞噬，揭示卵黄轴的绝对限速地位'))

    steps = [
        (268, 126, SKY, BLUE, '1. 光照触发 HPG 轴（GnRH → FSH / LH）',
         ('长光照刺激垂体启动分级卵泡 F6 → F1 依次发育；若催乳素 PRL 异常飙升则诱发抱窝停产。',)),
        (412, 126, MINT, TEAL, '2. 雌二醇（E2）狂暴驱动肝脏开启卵黄原料制造厂',
         ('高水平雌激素令蛋鸡肝细胞大量合成卵黄原蛋白 VTG1/2/3 与极低密度载脂蛋白 APOVLDLII / APOB。',)),
        (556, 126, BLUE, BLUE, '3. 卵母细胞膜 chrZ 受体 VLDLR 精准捕获沉积',
         ('血液输送的脂蛋白复合物被卵母细胞膜特异表达的 VLDLR 大规模受体介导内吞入黄色卵泡迅速膨大。',)),
        (700, 114, PALE, INK, '4. 输卵管膨大部加蛋清与子宫壳腺（20h）矿化产蛋',
         ('每天 24–26 小时准点循环一轮，撑起现代蛋鸡年产 310–320 枚鸡蛋的惊人生物产能。',)),
    ]
    for top, h, fill, ink, title, lines in steps:
        smart_card(s, 78, top, 678, h, fill, title, lines, ink)

    smart_card(s, 842, 266, 678, 198, ROSE, '天然“受限排卵（Restricted Ovulator, ro）”经典遗传实证',
               ('当母鸡（半倍体 ZW）唯一的一条 chrZ 上携带 VLDLR 受体失活突变时：',
                '1. 肝脏依然响应雌激素照常拼命造出天量卵黄蛋白和极低密度脂蛋白并排入血管；',
                '2. 但卵泡膜因缺少功能性 VLDLR 完全吸不进去半点卵黄，卵泡全面闭锁萎缩！'), CORAL)
    smart_card(s, 842, 482, 678, 166, SAND, '病理表型连锁雪崩',
               ('携带单拷贝 ro 突变的母鸡表现为：终身零产蛋、血浆呈牛奶般极度乳糜高血脂与严重动脉硬化。',), GOLD_INK)
    smart_card(s, 842, 666, 678, 148, MINT, '生信与 QTL 启示',
               ('产蛋 GWAS 往往不仅命中垂体生殖激素，更频频重现肝脂合成酶（PPAR/SREBP1）与跨膜载脂蛋白通路！',), TEAL)

    s.foot('VLDLR 位于鸡 chrZ；受限排卵 ro 模型阐明了肝脏产能在产蛋性状中的绝对中枢作用。')
    return s.save(dict(
        endocrine_axis=['Hypothalamus-Pituitary', 'Liver (VTG1/2/3, APOVLDLII)', 'Oocyte (chrZ VLDLR)'],
        mutant_model='Restricted Ovulator (ro) on chrZ VLDLR',
    ))


def legendre_rrm_100w():
    s = PoultrySVG('13-04-100week-legendre-rrm-curve.svg',
                   '迈向 100 周龄 500 枚蛋：Legendre 多项式随机回归模型（RRM）拆解持久力',
                   '单一总产蛋数掩盖 70–100 周后期衰退差异；2–3 阶 Legendre 多项式可分离基线高度 φ0 与衰老持久力斜率 φ1', 920)
    pair(s, 678,
         ('相同 EN500 总数背后两条截然相反的产蛋生命轨迹', '早产早衰型（红虚线） vs 稳健高持久力型（青实线）'),
         ('2–4 阶正交 Legendre 随机回归 RRM 建模规范', '把周龄归一化至 t ∈ [-1, 1] 并严禁给死淘个体补零'))

    smart_card(s, 78, 266, 678, 286, SKY, '20–100 周龄商业蛋鸡产蛋率（Hen-Day Rate）走势对比', (), BLUE)
    xp, yp = axes(s, 178, 348, 460, 114, [20, 40, 60, 80, 100], [0, 50, 100], 105, 108, '鸡群周龄 (Weeks)', '产蛋率 (%)', xmin=16)
    xs = [20, 26, 35, 50, 65, 80, 90, 100]
    fast_drop = [25, 96, 95, 89, 78, 63, 52, 42]
    persistent = [20, 94, 95, 93, 90, 86, 84, 81]
    s.poly([(xp(w), yp(y)) for w, y in zip(xs, persistent)], TEAL, 3.2)
    s.poly([(xp(w), yp(y)) for w, y in zip(xs, fast_drop)], CORAL, 2.8, stroke_dasharray='8 5')
    key(s, 238, yp(26), '持久型（100周仍 >80%）', TEAL)
    key(s, 238, yp(10), '早衰型（后期断崖跌破 50%）', CORAL)

    smart_card(s, 78, 568, 678, 120, MINT, '为什么单一总产蛋数 EN 指标在 100 周龄时代已失效？',
               ('在 60 周以前二者累加枚数几乎接近，但把镜头拉长到第 70–100 周，持久型母鸡能多产数十枚高质量好蛋！',), TEAL)
    smart_card(s, 78, 702, 678, 112, PALE, '标准目标',
               ('现代商业育种追求无强制换羽下 100 周龄累计入舍产蛋 500 枚以上且后期蛋壳稳健。',), MUTED)

    smart_card(s, 842, 266, 678, 184, SKY, 'Legendre 正交多项式随机回归核心拆分（2–3 阶最优）',
               ('将周龄标准化为 t ∈ [−1, 1]：',
                '• φ₀(t) 截距项遗传值：直接定量全产蛋周期均值高峰水平；',
                '• φ₁(t) 一阶斜率遗传值：直接度量后期衰老快慢（即核心“产蛋持久力 Persistency”）！'), BLUE)
    smart_card(s, 842, 468, 678, 166, SAND, '防边缘过拟合 Runge 振荡陷阱',
               ('切忌盲目塞入 5 阶以上高阶多项式：由于 95–100 周末段留存鸡少，高阶项会在最末端引发方差估计失真飙高！',), GOLD_INK)
    smart_card(s, 842, 652, 678, 162, ROSE, '死淘截尾母鸡数据清洗死律：绝对禁止后续周次填 0！',
               ('第 65 周因机械意外淘汰的母鸡，66–100 周必须记作缺失 NA 纳入 RRM；强行填 0 会把意外混成极差产蛋遗传！',), CORAL)

    s.foot('现代蛋鸡长产蛋目标：100 周龄（700 日龄）500+ 枚；RRM 一般使用 2–4 阶 Legendre 正交多项式。')
    return s.save(dict(
        target_weeks=100, target_days=700, target_eggs_gt=500,
        legendre_orders=[2, 4],
        components=['phi_0 level', 'phi_1 persistency slope'],
    ))


def blue_egg_and_fmo3():
    s = PoultrySVG('13-05-blue-egg-eavhp-and-fmo3-taint.svg',
                   '蛋壳色素与典型缺陷：蓝壳蛋 SLCO1B3 (EAV-HP) 与鱼腥味 FMO3 (T329S)',
                   'Chr1 上 ~4.2 kb EAV-HP 插入激活 SLCO1B3 促胆绿素沉积；Chr8 FMO3 T329S 隐性突变引发三甲胺蓄积臭味', 920)
    pair(s, 678,
         ('蓝/绿壳蛋因果结构：SLCO1B3 启动子 4.2 kb EAV-HP 插入', '普通 SNP 芯片看不见大插入断点，须借助长读长或断点引物'),
         ('褐壳蛋鱼腥味缺陷：FMO3 (T329S) 隐性错义精确剔除', '菜籽饼日粮阻塞 TMA → TMAO 氧化，芯片可单代清零'))

    smart_card(s, 78, 266, 678, 184, SKY, 'Chr1 蓝壳蛋位点（Oocyan）：4.2 kb 内源逆转录病毒插入',
               ('• 因果结构：在 SLCO1B3（有机阴离子转运体）5′ 上游插入一段 ~4.2 kb 的 EAV-HP 逆转录元件；',
                '• 分子开关：EAV-HP 自带 LTR 强增强子劫持 SLCO1B3 在母鸡子宫壳腺上皮高表达，',
                '  把大量胆绿素（Biliverdin）泵入形成纯正蓝壳（与褐壳原卟啉 IX 叠加即成绿壳蛋）。'), BLUE)
    smart_card(s, 78, 468, 678, 174, SAND, '生信关联定位大坑：为什么 GWAS 芯片只能打在“邻近区域”？',
               ('标准微阵列与常规 GATK 短读 SNP 无法把 4.2 kb 大片段插入直接当作一个 SNP 读出；',
                '锁定高峰 SNP 后必须调取配对末端软剪切断点（Split-reads）或用三代组装核实插入型。'), GOLD_INK)
    smart_card(s, 78, 660, 678, 154, PALE, '褐壳 vs 蓝壳遗传属性',
               ('蓝壳（O）属于典型常染色体显性（绿壳鸡杂合亦显蓝绿底）；而褐壳色深由 ALAS1/CPOX 等微效多基因叠加。',), MUTED)

    smart_card(s, 842, 266, 678, 184, ROSE, 'Chr8 褐壳鱼腥味缺陷：FMO3 (T329S) 常染色体隐性突变',
               ('• 生化受阻：日粮菜籽饼/高胆碱在肠道菌代谢产生有恶臭的三甲胺（TMA）；',
                '• 正常肝脏黄素单加氧酶 FMO3 将 TMA 氧化成无味 TMAO；',
                '• 纯合携带 FMO3 T329S（c.984A>T）母鸡酶彻底失活，TMA 渗入蛋黄散发浓重鱼腥味！'), CORAL)
    smart_card(s, 842, 468, 678, 174, MINT, '商业育种精准分子清除红利',
               ('正因为 T329S 是高度外显的单一错义点突变，只需在核心纯系选种前用 KASP 分子探针或',
                '定制芯片专设断点一次筛除所有纯合与携带杂合种鸡，即可彻底杜绝鱼腥蛋！'), TEAL)
    smart_card(s, 842, 660, 678, 154, PALE, '饮食与基因交互（G×Diet）教训',
               ('无菜籽饼玉米豆粕纯饲料下携带者往往看起来“正常”，一旦切换低成本高胆碱/杂粕配方立刻暴露缺陷！',), MUTED)

    s.foot('Oocyan 蓝壳见 Wang et al. / Wragg et al., 2013 (SLCO1B3 + 4.2 kb EAV-HP); FMO3 T329S 见 Honkatukia et al., 2005。')
    return s.save(dict(
        blue_egg=dict(chr='chr1', gene='SLCO1B3', insertion='EAV-HP', size_kb=4.2),
        fishy_taint=dict(chr='chr8', gene='FMO3', mutation='T329S', inheritance='autosomal recessive'),
    ))


def autosexing_k_s():
    s = PoultrySVG('13-05-feathering-k-and-silver-s-autosexing.svg',
                   '孵化场一日龄自别雌雄：chrZ 慢羽 K (176.3 kb) 与银羽 S (SLC45A2)',
                   '依托“父隐 × 母显”chrZ 伴性定向杂交，出壳当日实现 98–99.5%+ 秒级看羽分公母，省去人工翻肛成本与感染', 920)
    pair(s, 678,
         ('白壳系主力：慢羽 K 位点（176,324 bp PRLR/SPEF2 串联重复）', '快羽公 k+/k+ × 慢羽母 K/W → 公雏全慢羽、母雏全快羽'),
         ('褐壳红羽主力：银羽 S 位点（SLC45A2 色素转运体）', '金羽公 s+/s+ × 银羽母 S/W → 公雏全银白绒、母雏全红褐绒'))

    smart_card(s, 78, 266, 678, 184, SKY, '慢羽 K 分子本质（Elferink 等, 2008）：高达 176,324 bp 局部复制',
               ('• 精确结构：并不是单一 SNP，而是 chrZ 上一段长达 176,324 bp 的大规模串联重复（CNV），',
                '  引发邻接基因 PRLR（催乳素受体）与 SPEF2（精子鞭毛蛋白 2）发生部分编码融合复制；',
                '• 共整合标记：在绝大多数商用慢羽系内紧邻串联边界伴生内源逆转录病毒 ev21 整合。'), BLUE)
    smart_card(s, 78, 468, 678, 174, MINT, '正确伴性杂交方向（必须父隐配母显！方向不可颠倒）',
               ('祖代/父母代组配：快羽公鸡（k+/k+）× 慢羽母鸡（K/W）：',
                '• 雄雏 (K/k+) 得母本 Z 显性 K → 主翼羽短于覆主翼羽（慢羽）；',
                '• 雌雏 (k+/W) 单倍直显父本隐性 k+ → 主翼羽明显超出覆主翼羽（快羽）。'), TEAL)
    smart_card(s, 78, 660, 678, 154, ROSE, '生信高危警戒：严防慢羽 K 回复突变株（Revertants）',
               ('若核心系出现串联重复丢失退回快羽，会导致孵化场自别误差飙升！可用重测序 chrZ 2× 深度台阶验证。',), CORAL)

    smart_card(s, 842, 266, 678, 184, SAND, '褐壳红羽自别雌雄核心：银羽 S / 金羽 s+（SLC45A2）',
               ('• 因果基因：定位在 chrZ 的黑色素体跨膜转运蛋白 SLC45A2（AIM1）；',
                '• 组配公式：红褐金羽公（s+/s+）× 银白母（S/W）→ 出壳公雏全为白/银色（S/s+）、',
                '  母雏全为红/金棕色（s+/W），1 秒内肉眼精准拣出全部下蛋母雏（准确度 99%+）。'), GOLD_INK)
    smart_card(s, 842, 468, 678, 174, SKY, '为什么不拿芯片单点 SNP 代替 K 位点结构诊断？',
               ('K 是大结构串联重复且偶有单拷贝重排失活；仅看附近两枚伴随 SNP 易在少数重组单株上脱链误判，',
                '纯系入库审计务必采用跨越复制断点的特异接头 PCR 引物或直接检出局部 2× 测序深度。'), BLUE)
    smart_card(s, 842, 660, 678, 154, PALE, '历史串联注意 ev21',
               ('选择慢羽系纯系母本前须核对基因组内部是否携带完整活跃转录的 ev21（关联第 10 篇禽白血病抗性背景）。',), MUTED)

    s.foot('Elferink et al., BMC Genomics 2008 (K locus 176,324 bp PRLR/SPEF2); Gunnarsson et al., 2007 (SLC45A2 S locus)。')
    return s.save(dict(
        k_locus=dict(chr='chrZ', duplication_bp=176324, genes=['PRLR', 'SPEF2'], companion='ev21'),
        s_locus=dict(chr='chrZ', gene='SLC45A2', autosexing_accuracy_pct=99),
    ))


def eggshell_calcification():
    s = PoultrySVG('13-06-eggshell-calcification-oc116.svg',
                   '蛋壳生物矿化与壳质遗传：壳腺 20h 离子泵与核心基质蛋白 OC116 (MEPE)',
                   '蛋鸡每日用 18–20 小时转运 ~2 g 钙结晶方解石穹顶；2% 有机基质蛋白（OC116/OCX32）决定抗冲击强度', 920)
    pair(s, 678,
         ('子宫壳腺 20h 昼夜节律性离子转运系统', 'CALB1 / ATP2B1 泵钙 + CA2 / SLC4A1 供碳酸氢根，RNA-seq 必锁 PO 时间'),
         ('决定蛋壳抗破损强度的“钢筋模板”有机基质蛋白', 'chr4 核心 OC116 (MEPE) 与 OCX32/36 协同调控壳厚与暗斑蛋'))

    smart_card(s, 78, 266, 678, 174, SKY, '无机方解石供给：高节律子宫钙转运开关',
               ('母鸡在输卵管子宫段停留约 18–20 小时完成约 2 g 纯钙快速结晶；期间十二指肠钙吸收与',
                '子宫上皮钙结合蛋白 CALB1、钙泵 ATP2B1、碳酸酐酶 CA2 表达量按昼夜节律骤升十倍。'), BLUE)
    smart_card(s, 78, 458, 678, 174, MINT, '壳腺转录组头号大坑：切忌混杂排卵后时间点（PO, Post-Oviposition）！',
               ('同一只鸡 0h（排卵入峡部）vs 15h（快速钙化中期）壳腺基因差异往往高达数十倍，',
                '做壳质对比差异表达时，高破损组与正常组必须严控同一 PO 小时窗（如固定 16h–18h PO）！'), TEAL)
    smart_card(s, 78, 650, 678, 164, PALE, '壳色量化规范',
               ('严禁仅用主观“深/中/浅”肉眼打分；必配蛋壳色差仪定量测定 L*(明度)、a*(红绿) 与 b*(黄蓝) 连续值做 GWAS！',), MUTED)

    smart_table(s, (842, 1006, 1236, 1520), 270, 66,
                ('核心基质蛋白', '基因功能定位', '蛋壳生物力学与外观作用'),
                [('OC116 (MEPE)', 'chr4 磷酸糖蛋白直系', '主导栅栏层方解石定向生长，蛋壳强度经典强主效'),
                 ('OC17', '蛋壳基质 C 型凝集素', '控制乳头层起始成核位点密度，决定初始钙化基底'),
                 ('OCX32 / OCX36', '蛋壳外层及角质层蛋白', '调控终止钙化与壳表抗微生物屏障及末段均匀度')],
                color=TEAL, highlights=(0,), font_size=15)

    smart_card(s, 842, 588, 678, 226, SAND, '暗斑蛋（Eggshell Translucency）遗传与结构起因',
               ('当子宫液分泌和乳头层结晶步调轻微脱节时，蛋白基质内部留下微米级孔隙渗透蛋白水分呈现透光斑纹；',
                '非传染性疾病却严重打折蛋壳局部抗折与卖相，GWAS 显著指向基底外膜转运通道及微基质胶原基因多效群。',), GOLD_INK)

    s.foot('子宫矿化周期约 18–20 小时、输卵钙量约 2 g/枚；OC116 即禽类 MEPE 同源蛋白。')
    return s.save(dict(
        calcification_hours=[18, 20],
        daily_calcium_g=2.0,
        key_genes=['OC116 (MEPE)', 'OC17', 'OCX32', 'CALB1', 'ATP2B1', 'CA2'],
    ))


def egg_quality_keel_bone():
    s = PoultrySVG('13-06-egg-quality-and-keel-bone-tradeoff.svg',
                   '蛋品质多性状权衡：哈氏单位、蛋重负相关与龙骨骨钙代谢平衡',
                   '后期蛋重剧增往往通过几何体积稀释蛋壳厚度；长期透支髓质骨与皮质骨更会触发福利平养下高达半数的龙骨骨折', 920)
    pair(s, 678,
         ('哈氏单位（HU）计算模型与蛋重–蛋壳负遗传相关陷阱', '贮蛋日龄/温度剧烈干扰 HU；不控后期蛋重会稀释破壳强度'),
         ('100 周龄高产蛋鸡骨钙平衡底线：护住龙骨（Keel Bone）', '髓质骨掏空引发皮质骨脆断，协同 CT/BMD 实现骨–壳双保'))

    smart_card(s, 78, 266, 678, 184, SKY, '哈氏单位（Haugh Unit）公式与混杂红线',
               ('HU = 100 · log₁₀(H − 1.7 · W^0.37 + 7.57)   [H: 浓蛋白高度 mm, W: 蛋重 g]',
                '警觉陷阱：鲜蛋放冷库 vs 常温放置每多 2–3 天，浓蛋白迅速稀释崩塌！',
                '做遗传力与 GWAS 必将“贮藏小时数与鸡龄周次”纳入强固定效应，否则残差方差掩盖真多基因信号。'), BLUE)
    smart_card(s, 78, 468, 678, 174, ROSE, '几何魔咒：晚期蛋重（EW）与蛋壳厚度/强度的遗传负相关',
               ('后期蛋鸡体积几何扩张按半径 r³ 增长，但子宫钙腺分泌极限已锁死按面积 r² 摊薄；',
                '若多性状选择指数不压住 60–100 周龄过大蛋重上限，仅选蛋重必在几代后把蛋壳越选越薄！'), CORAL)
    smart_card(s, 78, 660, 678, 154, PALE, '协变量协同建模',
               ('分析产蛋后期蛋壳强度的遗传背景时，务必把同期蛋重 EW 作为协变量或多性状联合拟合剥离物理摊薄假象。',), MUTED)

    smart_card(s, 842, 266, 678, 184, SAND, '夜间禁食与“髓质骨 → 皮质骨”掏空危局',
               ('鸡蛋最关键的快速钙化在鸡舍熄灯夜间发生（肠道停食），蛋鸡只能临时拆解',
                '长骨内部专为产蛋预存的髓质骨（Medullary Bone）填补血钙缺口；若长年负钙平衡便开始腐蚀结构皮质骨！'), GOLD_INK)
    smart_card(s, 842, 468, 678, 174, ROSE, '动物福利转向散养（Cage-Free）下的严峻挑战：龙骨骨折',
               ('离开小笼进入栖架平养鸡舍后，高产脆骨母鸡在栖架起飞落地时频繁撞击，导致高达 30%–60% 鸡群罹患',
                '龙骨骨折/畸变（Keel Bone Fracture），剧痛直接打垮后期采食量与产蛋持久力。'), CORAL)
    smart_card(s, 842, 660, 678, 154, MINT, '现代协同选育正解：CT / X 光骨密度（BMD）+ 壳质联合指数',
               ('纳入胫骨/龙骨密度表型，筛选肠道日间储钙效率高、且不动摇皮质骨架构即可产出硬壳的高效基因型。',), TEAL)

    s.foot('HU = 100*log10(H - 1.7*W^0.37 + 7.57); 福利养殖下龙骨健康已与后期破壳率并列核心育种指数。')
    return s.save(dict(
        haugh_unit_formula='100 * log10(H - 1.7 * W^0.37 + 7.57)',
        daily_calcium_g=2.0,
        tradeoffs=['EW vs shell thickness', 'late egg output vs keel bone BMD'],
    ))


FIGURES = (
    liver_ovary_vldlr,
    legendre_rrm_100w,
    blue_egg_and_fmo3,
    autosexing_k_s,
    eggshell_calcification,
    egg_quality_keel_bone,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='poultry-g46-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
