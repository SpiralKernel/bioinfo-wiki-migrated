#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 16 Chapters 05–06."""

from argparse import ArgumentParser
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, SVG as StructSVG, axes, center, key, pair,
)

OUT = ROOT / '16-病毒基因组与流行病学实时追踪/assets'


class ViralSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def nextstrain_pipeline():
    s = ViralSVG('16-05-nextstrain-augur-treetime-clock.svg',
                 'Nextstrain（Hadfield 等 2018）：Augur 构树、TreeTime 日历定年与 Auspice 追踪',
                 'Nextstrain 集成 Augur 时空降采样与极大似然构树、TreeTime 将突变枝长标定成真实日历时间与 tMRCA，并经 Auspice 驱动实时传播地图看板', 920)
    pair(s, 678,
         ('Augur：去偏采样 + 替换率树 + 特征归因流水线', '平衡国家测序量差异防百万重复株淹没全局拓扑视角'),
         ('TreeTime（Sagulenko 2018）→ Auspice 实时交互', '日历时间标定祖先年月 tMRCA 及跨城飞线演化全景'))

    smart_card(s, 78, 266, 678, 168, SKY, '1. augur filter & augur tree：时空降采样与最大似然骨架树',
               ('• 按每省/每国×每月均衡限额降采样（Subsampling），防止测序大国海量重复株淹没全局；',
                '• 用 MAFFT 对齐 + IQ-TREE / FastTree 构建以每碱基替代数为枝长的初始 ML 进化树。'), BLUE)
    smart_card(s, 78, 452, 678, 168, MINT, '2. TreeTime（augur refine）：日历定年 tMRCA 与传播迁徙推断',
               ('• 读取采样日期（Collection Date）执行极大似然分子钟换算为真实日历时间轴；',
                '• 同步重构祖先氨基酸突变及跨城跨洲传播迁移轨迹（Ancestral Mugration Model）。'), TEAL)
    smart_card(s, 78, 638, 678, 158, SAND, '3. augur export → Auspice：全球实时交互监测仪表盘',
               ('• 打包时间树、地理传播飞线与突变热图渲染为前端交互视窗，秒级侦测优势变种！',), GOLD_INK)

    smart_card(s, 842, 266, 678, 252, SKY, '为什么必须用 augur filter 做时空分层降采样（Subsampling）？',
               ('• 某些高投入地区对 10% 病例测序、而周边省市只测 0.1%，不经降采样',
                '  直接按全库建树，不仅十万级分支拖垮算力，地理迁移模型还会被',
                '  误导成“所有全球传播都源自测序最多的那个国家”；',
                '• 按“每月 × 每省/每国限额均抽”+ 目标焦点抽样方可得出客观迁移路径！'), BLUE)

    smart_card(s, 842, 538, 678, 258, MINT, 'TreeTime vs 贝叶斯 BEAST 2 定位分工',
               ('• TreeTime（极大似然启发式）：数分钟内搞定几万条海量实时序列监视，是',
                '  全球新冠与季节性流感每天高频刷新动态树的核心底座；',
                '• BEAST 2（MCMC 全贝叶斯）：速度慢几个量级（适数十至数百代表株），',
                '  但在给出严格 95% HPD 不确定区间与精确 Re/Ne 动力学反演时无可替代！'), TEAL)

    s.foot('Hadfield et al., Bioinformatics 2018 (Nextstrain); Sagulenko et al., Virus Evol 2018 (TreeTime).')
    return s.save(dict(
        nextstrain_ref='Hadfield et al., Bioinformatics 2018',
        treetime_ref='Sagulenko et al., Virus Evol 2018',
        components=['Augur', 'TreeTime', 'Auspice'],
    ))


def root_to_tip():
    s = ViralSVG('16-05-root-to-tip-temporal-signal.svg',
                 '分子钟定年前必检关卡：Root-to-Tip 线性回归时间信号与离群点清洗',
                 '先做树根至末端遗传距离对采样日期的线性回归验证斜率与 R²；若无时间信号严禁估算 tMRCA，并务必剔除年份错录或超速 Clock Outliers', 920)
    pair(s, 678,
         ('健康时间信号（Strong Temporal Signal）：清晰正斜率', '斜率直接估算进化速率（如 ~0.8–1.1×10⁻³ subs/site/year）'),
         ('两大致命预警：无时间信号与离群错点（Outliers）', 'R² ≈ 0 不可估算 tMRCA；远远飞离直线多因日期写错或重组'))

    smart_card(s, 78, 266, 678, 286, SKY, 'Root-to-Tip 线性回归散点诊断（TempEst / TreeTime clock）', (), BLUE)
    xp, yp = axes(s, 188, 350, 430, 116, [2020, 2021, 2022, 2023], [0, 1, 2, 3], 2023.4, 3.4, '采样日期 (Sampling Year)', 'Root-to-Tip 遗传距离 (10⁻³)', xmin=2019.8)
    s.line(xp(2020.0), yp(0.25), xp(2023.1), yp(2.85), TEAL, 2.5)
    for tx, dy in [(2020.2, 0.42), (2020.6, 0.72), (2021.0, 1.05), (2021.5, 1.48), (2022.1, 2.02), (2022.8, 2.58)]:
        s.circle(xp(tx), yp(dy), 5.5, BLUE, stroke=INK, sw=1.2)
    s.circle(xp(2020.4), yp(2.38), 6.5, CORAL, stroke=INK, sw=1.5)
    s.text(xp(2020.4) + 14, yp(2.44), 'Clock Outlier (日期误标/超突!)', 11, CORAL, anchor='start', weight=700)
    center(s, xp(2022.4), yp(0.55), '斜率 k ≈ 0.8–1.1×10⁻³ /yr', 12, TEAL, 700)

    smart_card(s, 78, 572, 678, 224, PALE, '如果回归平躺甚至负斜率（R² ≈ 0），千万不要强行建钟！',
               ('• 典型场景：全部采样集中在短短 2 周爆发期，基因组来不及积累足够时钟突变；',
                '• 若视而不见硬交给软件推算，分子钟会依靠先验把原本未知的分化年月随机拉偏',
                '  数倍甚至胡乱报出比疫情真实早几年的虚假起源 tMRCA！'), MUTED)

    smart_card(s, 842, 266, 678, 252, ROSE, '远远飞出直线上下界（Clock Outliers）的三大成因',
               ('1. 元数据日期录入事故：把“2020年采样但2022年测序/上传”的 2022 当成了采样日',
                '   （特征：距离明明很短却站在最右侧年份上，严重拉平整条回归斜率）；',
                '2. 免疫抑制长期慢性感染宿主内的超速适应突变（站在回归线高空之上）；',
                '3. 序列混入重组嵌合或大段测序未剪除引物假突变。'), CORAL)

    smart_card(s, 842, 538, 678, 258, MINT, '实操自救清单：建钟前先清理后再运行树定年',
               ('• 运用 TreeTime --clock-filter 3–4 IQR 自动标出并剔除时钟离群样本；',
                '• 确认核查残留序列 R² 稳健显著后，再放进 TreeTime 或 BEAST 2 跑时间树与',
                '  tMRCA（最近共同祖先时间）及速率后验区间推断！'), TEAL)

    s.foot('Rambaut et al., Virus Evol 2016 (TempEst root-to-tip regression); TreeTime clock filter.')
    return s.save(dict(
        example_rate_subs_per_site_year=[0.0008, 0.0011],
        clock_outlier_iqr=[3, 4],
        insufficient_signal_r2=0.0,
    ))


def beast2_phylodynamics():
    s = ViralSVG('16-05-beast2-skyline-ne-and-re.svg',
                 'BEAST 2（Bouckaert 等 2014）贝叶斯动力学：天际线 Ne(t) vs 生死模型 Re(t)',
                 'BEAST 2 通过 MCMC 产出含 95% HPD 的流行动力学推断：溯祖 Bayesian Skyline 反映相对有效种群 Ne(t)，Birth-Death Skyline 输出 Re(t) 但敏感于采样率变化', 920)
    pair(s, 678,
         ('溯祖贝叶斯天际线（Bayesian Skyline / Skygrid）', '由分支聚并间隔反演相对有效感染规模 Ne(t) 与 95% HPD'),
         ('生死天际线模型（BDSKY）：直接估计再生数 Re(t)', '区分传播 λ 与恢复 δ 显式纳入采样比例 ψ 防虚假尖峰'))

    smart_card(s, 78, 266, 678, 286, SKY, 'Bayesian Skyline（95% HPD 带状轨迹）：追踪流行盛衰', (), BLUE)
    xp, yp = axes(s, 178, 350, 290, 116, [0, 3, 6, 9, 12], [0, 50, 100], 13, 110, '疫情爆发时间轴 (月)', '相对 Ne(t)', xmin=0)
    med = [(0.5, 8), (2, 16), (4, 48), (6, 86), (8, 72), (10, 34), (12, 18)]
    hi = [(0.5, 16), (2, 28), (4, 68), (6, 104), (8, 92), (10, 52), (12, 30)]
    lo = [(0.5, 3), (2, 7), (4, 28), (6, 62), (8, 48), (10, 18), (12, 8)]
    s.poly([(xp(x), yp(y)) for x, y in hi], TEAL, 1.5, stroke_dasharray='5 4')
    s.poly([(xp(x), yp(y)) for x, y in med], BLUE, 3)
    s.poly([(xp(x), yp(y)) for x, y in lo], TEAL, 1.5, stroke_dasharray='5 4')
    key(s, 498, 382, '后验中位数 Ne', BLUE)
    key(s, 498, 414, '95% HPD 置信带', TEAL)

    smart_card(s, 78, 572, 678, 224, PALE, '谨记：遗传学有效种群 Ne(t) ≠ 每天医院新增绝对确诊人数！',
               ('• 溯祖天际线估计的是与病毒世代时间、超级传播方差共同耦合后的有效基因池；',
                '• 若存在少数超级传播者造成高度偏斜后代分布，表面算出来的 Ne(t) 反而',
                '  会比真实累计感染总人数更小——应看重整体波峰转折与相对涨落趋势！'), MUTED)

    smart_card(s, 842, 266, 678, 168, SKY, '1. 溯祖 Skyline / Skygrid：非参数估计相对有效规模 Ne(t)',
               ('• 假设采样只是庞大疫池微小局部，不硬套指数形状自由拟合种群兴衰；',
                '• 注意其无采样率显式参数，严重时空偏抽样可能扭曲末端近期轨迹。'), BLUE)
    smart_card(s, 842, 452, 678, 168, ROSE, '2. 生死天际线 BDSKY：显式估计再生数 Re(t)（慎防采样率突变）',
               ('• 分离传播率 λ、退出率 δ 与采样率 ψ 直接输出有效再生数 Re(t)；',
                '• 警报：若中途测序量暴涨十倍却把 ψ 设死为常数，BDSKY 会假性把 Re 吹翻倍！'), CORAL)
    smart_card(s, 842, 638, 678, 158, MINT, '3. 宽松分子钟与 MCMC 收敛基准：ESS > 200',
               ('• 跨宿主/长枝常用对数正态宽松时钟；一切参数须经 Tracer 确认 ESS > 200！',), TEAL)

    s.foot('Bouckaert et al., PLoS Comput Biol 2014 (BEAST 2); Stadler et al. (BDSKY Re(t) & sampling proportion sensitivity).')
    return s.save(dict(
        beast2_ref='Bouckaert et al., PLoS Comput Biol 2014',
        hpd_pct=95,
        min_ess=200,
        outputs=['Ne(t)', 'Re(t)'],
    ))


def flu_reassortment():
    s = ViralSVG('16-06-influenza-8segment-reassortment.svg',
                 '分节段病毒甲型流感（8 段 RNA）重配机制与系统发育拓扑冲突',
                 '甲型流感携带 8 段独立负链 RNA，共感染宿主内宛如洗牌般打包重配形成表面抗原转换（Shift），致使 HA 树与 NA/PB2 树产生强烈 Tanglegram 拓扑冲突', 920)
    pair(s, 678,
         ('8 节段共打包洗牌：抗原转换（Antigenic Shift）', '人株内脏聚合酶 PB2/PB1 拼接禽株新衣壳 HA/NA'),
         ('逐段构建独立进化树比对拓扑冲突（Tanglegram）', '同一个毒株连线跨大簇斜穿跳转即实锤重配历史事件'))

    smart_card(s, 78, 266, 678, 286, SKY, '共感染宿主（如猪）内部重配：8 个 RNA 节段重组出新大流行株', (), BLUE)
    for k, seg in enumerate(['PB2', 'PB1', 'PA', 'HA', 'NP', 'NA', 'MP', 'NS']):
        x0 = 112 + k * 76
        is_avian = seg in ('HA', 'NA')
        s.rect(x0, 336, 66, 46, ROSE if is_avian else MINT, r=6, stroke=CORAL if is_avian else TEAL, stroke_width=2)
        center(s, x0 + 33, 364, seg, 13, CORAL if is_avian else TEAL, 700)
    s.text(112, 424, '• 绿框 (PB2/PB1/PA/NP/MP/NS)：来自宿主适应极佳的原有猪/人流感毒株骨架（含 PB2 E627K 等）', 13, TEAL)
    s.text(112, 462, '• 红框 (HA / NA)：重配自野生禽流感病毒的全新免疫逃逸表面抗原糖蛋白！', 13, CORAL)
    s.text(112, 502, '• 重配（Reassortment）瞬间跨过缓慢点突变积攒，一步造出人群毫无预存抗体的全新大流行毒株！', 13, INK)

    smart_card(s, 78, 572, 678, 224, SAND, '警惕功能共适应约束（Segment Co-adaptation）',
               ('• 虽然理论上 8 个节段可排列出 2⁸ = 256 种组合，但并非任意搭配均能存活；',
                '• 例如核心聚合酶复合物 PB1-PB2-PA 与某些特定 HA 间常存在跨段协调兼容性限制。'), GOLD_INK)

    smart_card(s, 842, 266, 678, 286, MINT, '系统发育冲突（Phylogenetic Incongruence）Tanglegram 揪出重配', (), TEAL)
    center(s, 975, 326, 'HA 基因独立进化树', 14, BLUE, 700)
    center(s, 1385, 326, 'PB2 基因独立进化树', 14, TEAL, 700)
    for y_l, y_r, col, lbl_l, lbl_r in [
        (366, 366, BLUE, '经典禽 H5 株', '禽 PB2 分支'),
        (416, 466, CORAL, '重配新毒株*', '→ 跳入人源 PB2 簇*'),
        (466, 416, TEAL, '季节性人 H1', '人源 PB2 簇'),
    ]:
        s.circle(1040, y_l, 7, col, stroke=INK, sw=1.5)
        s.circle(1315, y_r, 7, col, stroke=INK, sw=1.5)
        s.line(1048, y_l, 1307, y_r, col, 2.5 if col == CORAL else 1.8)
        s.text(875, y_l + 5, lbl_l, 12, col, weight=700)
        s.text(1332, y_r + 5, lbl_r, 12, col, weight=700)
    s.text(880, 520, '↑ 交叉红线斜跨簇界：HA 属禽族而 PB2 属人族，完美坐实历史重配事件！', 13, CORAL, weight=700)

    smart_card(s, 842, 572, 678, 224, PALE, '常规流感监控流水线标准姿势（Nextstrain Flu / TreeSort）',
               ('• 千万别用一段基因组代替全貌：日常监测分明单建 HA 树定抗原簇与 NA 树追踪耐药，',
                '  深入溯源必跑全 8 段独立树对照 PDDM 或 TreeSort 自动化重配边检测！'), MUTED)

    s.foot('Influenza A 8 segments (PB2, PB1, PA, HA, NP, NA, MP, NS); Antigenic shift & phylogenetic incongruence tanglegram.')
    return s.save(dict(
        segments=['PB2', 'PB1', 'PA', 'HA', 'NP', 'NA', 'MP', 'NS'],
        segment_count=8,
        reassortment_detection='Phylogenetic incongruence / Tanglegram',
    ))


def concatenation_bias():
    s = ViralSVG('16-06-concatenation-bias-vs-incongruence.svg',
                 '分节段病毒大忌：强行全基因组串联引起 Concatenation Bias 假发育树',
                 '在证实拓扑一致性前把流感 8 段强行首尾拼接建单树会产生 Concatenation Bias：既彻底掩盖真实重配史，又违背进化速率同质假设诱发长枝吸引伪簇', 920)
    pair(s, 678,
         ('致命误操作：8 段首尾直接串联拼超长对齐构树', '把两群完全冲突的进化史强扭折中，拼出并不存在的假分支'),
         ('正确科学规范：先独立各段构树 + 一致性检验', '唯有未检测到重配的纯同源垂直遗传集群方考虑联合分区模型'))

    smart_card(s, 78, 266, 678, 252, ROSE, 'Concatenation Bias 制造出的“自然界不存在的鬼分支”',
               ('• 设想某新重组病毒 HA 源自支系 X，其余 7 段内脏全部源自支系 Y；',
                '• 若把 8 段缝成一条 13.5 kb 超级串联矩阵送入单一进化树重构程序，算法必须',
                '  在支系 X 与 Y 之间找折中安放点——生生将其拉扯在两者分叉正中间，伪造出',
                '  貌似“高自展值（Bootstrap > 90）的古老独立演化中间新物种”假象！'), CORAL)

    smart_card(s, 78, 538, 678, 258, SAND, '第二重违规：速率异质性与长枝吸引（Model Violation）',
               ('• 表面抗原 HA/NA 受宿主免疫压力追杀，替代速率往往比保守内核心高数倍；',
                '• 不做分区（Partitioning）就强行共享一套替代速率与碱基频率模型，会导致',
                '  快速演化区的高突变噪点与跨节段冲突相互干扰，严重歪曲分支长与拓扑顺序。'), GOLD_INK)

    smart_table(s, (842, 1005, 1265, 1520), 270, 130,
                ('病毒分析决策', '错误串联流（Concatenation）', '严格分节段检验流（Correct）'),
                [('第一步操作', '直接写脚本首尾缝合 PB2+...+NS 为 1 行 FASTA', '8 个节段各自独立执行多序列比对（MAFFT）'),
                 ('重配检测能力', '彻底失明！全部跨节段拓扑冲突被一键压扁掩盖', '逐段建 IQ-TREE 对比 Tanglegram 清晰抓重配'),
                 ('联合构树前提', '不管三七二十一统一画单棵假全基因组树发表', '仅对拓扑无冲突亚群做分区联合分析或报告单段')],
                color=BLUE, highlights=(0, 2), font_size=14)

    s.foot('Avoid Concatenation Bias in segmented viruses: test segment-level phylogenetic congruence prior to combining alignments.')
    return s.save(dict(
        concatenation_bias_risks=['Masks reassortment', 'Rate heterogeneity violation', 'False hybrid branch'],
        require_per_segment_trees=True,
    ))


def freyja_wastewater():
    s = ViralSVG('16-06-freyja-wastewater-deconvolution.svg',
                 '污水基因组监测：Freyja（Karthikeyan 等, Nat 2022）突变条码凸优化解卷积',
                 '混合社区污水含多种流行株致常规共识失灵；Freyja 用全球谱系定义突变条码矩阵对深度加权等位频率解卷积，比临床报道提前 1–2 周捕获隐匿株', 920)
    pair(s, 678,
         ('为何常规共识序列看污水样本变成四不像伪杂种？', '下水道混集 BA.5 + XBB + JN.1，取半数赢家拼出不存在僵尸株'),
         ('Freyja（Nature 2022）：特征条码矩阵深度加权解卷积', '抛弃共识直接解优化方程，提前临床 1–2 周精准预警社区变种跃迁'))

    smart_card(s, 78, 266, 678, 286, SKY, 'Freyja 污水混样时间轴预警实效：比医院临床报告领先 1–2 周以上', (), BLUE)
    xp, yp = axes(s, 178, 350, 275, 116, [0, 14, 28, 42], [0, 50, 100], 45, 110, '疫情追踪天数 (Days)', '变种占比%', xmin=0)
    ww = [(2, 4), (10, 18), (18, 45), (26, 76), (34, 92), (42, 96)]
    clin = [(2, 0), (10, 1), (18, 6), (26, 22), (34, 58), (42, 86)]
    s.poly([(xp(x), yp(y)) for x, y in ww], TEAL, 3)
    s.poly([(xp(x), yp(y)) for x, y in clin], CORAL, 2.6, stroke_dasharray='6 4')
    key(s, 480, 382, 'Freyja 污水 (早 1–2 周)', TEAL)
    key(s, 480, 414, '临床病例追踪 (滞后)', CORAL)

    smart_card(s, 78, 572, 678, 224, ROSE, '为什么千万不能把污水 BAM 拿去做 ivar consensus 或 pangolin？',
               ('• 如果社区里恰好 40% 人带着 A 株、60% 人带着 B 株，污水每个位点都是',
                '  40/60 混频；一旦某段恰好因随机涨落偏高 10%，共识算法就在不同区域',
                '  把 A 和 B 硬拼进一条全世界根本不存在的“虚假新突变重组僵尸株”！'), CORAL)

    smart_card(s, 842, 266, 678, 252, MINT, 'Freyja（Karthikeyan 等, Nature 2022）数学解卷积内核',
               ('1. 提取矩阵 A：由 UShER 全球树抽提全人类已知各分支定义 SNP“特征条码阵”；',
                '2. 测得向量 y：统计污水样全基因组每个高覆位点的实测等位变异频率；',
                '3. 求解带非负与归一化约束（x ≥ 0, Σ x_j = 1）的测序深度加权凸优化：',
                '   min Σ w_i |(Ax)_i − y_i|，一键反演社区内共存各谱系的精准百分比！'), TEAL)

    smart_card(s, 842, 538, 678, 258, SAND, '真实部署闭环与边界限制',
               ('• 295 天圣地亚哥全城实战（Nature 2022）验证能准确追踪 Alpha/Delta/Omicron 替换；',
                '• 注意前提：极度依赖 UShER 条码库持续同步刷新（若出现条码库尚未收录的',
                '  全新未知分支，解卷积只能归算入最邻近老父分支），且须防止单扩展区脱落拉偏深度权重。'), GOLD_INK)

    s.foot('Karthikeyan et al., Nature 2022 (Freyja wastewater lineage deconvolution: min Σ w_i |(Ax)_i - y_i|).')
    return s.save(dict(
        freyja_ref='Karthikeyan et al., Nature 2022',
        study_days=295,
        early_warning_weeks=[1, 2],
        deconvolution_constraint='sum(x)=1, x>=0',
    ))


FIGURES = [
    nextstrain_pipeline,
    root_to_tip,
    beast2_phylodynamics,
    flu_reassortment,
    concatenation_bias,
    freyja_wastewater,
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
