#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 18 Chapters 01–02."""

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

OUT = ROOT / '18-系统生物学与代谢通量建模/assets'


class SysBioSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def carveme_reconstruction():
    s = SysBioSVG('18-01-gem-bottomup-vs-carveme-topdown.svg',
                  '基因组尺度代谢网络构建：传统自下而上 vs CarveMe 自上而下裁剪',
                  'Bottom-up 拼装常留代谢死胡同致预测生长为 0；CarveMe（Machado, NAR 2018）从守恒通用全库按 DIAMOND/HMMER 同源度自上而下裁剪即用模型', 920)
    pair(s, 678,
         ('Bottom-up 自下而上路线：拼凑完几乎肯定无法生长', '残缺注释导致大面积死胡同，被迫陷入盲盒 Gap-filling 修补'),
         ('CarveMe（Machado 2018）：Top-down 自上而下雕刻', '起点即已守恒且生物质贯通的通用模型，剪掉无同源证据多余枝'))

    smart_card(s, 78, 266, 678, 252, ROSE, '传统 Bottom-up 重建的修补泥潭',
               ('1. 基因功能注释 (KEGG/MetaCyc) → 逐反应手工/半自动拼装；',
                '2. 极易出现大量“只生不消或只消不生”的死胡同（Dead-end Metabolites）；',
                '3. 初稿模型跑 FBA 生物质生长率为 0，必须人工文献考证与黑盒填补，且极易',
                '   不慎塞入质量电荷不平或闭合能量套利伪环！'), CORAL)

    smart_card(s, 78, 538, 678, 258, SKY, '标准化命名底座：BiGG Models 统一编码契约',
               ('• 一切重建务必对齐 BiGG ID（如葡萄糖 glc__D_e、丙酮酸激酶 PYK）并挂钩',
                '  MetaNetX / KEGG / ChEBI / InChIKey，否则不同团队模型根本无法合并做',
                '  多菌群（Microbial Community）共培养通量仿真！'), BLUE)

    smart_card(s, 842, 266, 678, 286, MINT, 'CarveMe（Machado et al., Nucleic Acids Res 2018）裁剪拓扑', (), TEAL)
    for y0, w, fill, col, txt in [
        (332, 608, SAND, GOLD_INK, '严密质量守恒的超级通用全库（Universal Model, 保证平衡+可生长）'),
        (404, 480, SKY, BLUE, 'DIAMOND / HMMER 计算目标菌蛋白同源支持打分'),
        (476, 608, MINT, TEAL, 'MILP 保留生物质必经连通路径并剪除无基因支持冗余边 → Simulation-Ready！'),
    ]:
        s.rect(876, y0, w, 46, fill, r=7, stroke=col, stroke_width=2)
        center(s, 876 + w / 2, y0 + 28, txt, 12, col, 700)

    smart_card(s, 842, 572, 678, 224, PALE, 'CarveMe 工程价值边界：速度与人工精修',
               ('• 将过去需要数月人工梳理的单菌模型构建压缩到分钟级完成，支持批量建菌群库；',
                '• 但特种冷门次生代谢或哺乳动物精细多组织模型仍需结合实测营养摄取精调 BOF！'), MUTED)

    s.foot('Machado et al., Nucleic Acids Res 2018 (CarveMe); King et al. (BiGG Models namespace).')
    return s.save(dict(
        carveme_ref='Machado et al., Nucleic Acids Res 2018',
        approach='Top-down carving',
        namespace='BiGG Models',
    ))


def gpr_boolean_rules():
    s = SysBioSVG('18-01-gpr-boolean-and-or-rules.svg',
                  '基因–蛋白–反应 GPR 布尔逻辑：AND 多亚基复合物 vs OR 替代同工酶',
                  'GPR 规则用 AND 连接同一蛋白复合物必需亚基（敲任意 1 个即归零），用 OR 连接可互相替补的旁系同工酶（单敲存活、双敲死灭）', 920)
    pair(s, 678,
         ('AND 逻辑：多亚基酵素复合物（短板木桶原则）', '全部编码基因同时在场方能成酶；敲掉任一亚基反应立刻归零'),
         ('OR 逻辑：独立功能同工酶（冗余安全备份）', '只要尚存任一完整同工酶即可催化，常诱发隐匿单敲耐药表型'))

    smart_card(s, 78, 266, 678, 286, SKY, '多级嵌套布尔关联：(GeneA AND GeneB) OR GeneC 结构语义图', (), BLUE)
    s.rect(108, 344, 150, 44, ROSE, r=6, stroke=CORAL, stroke_width=2)
    center(s, 183, 371, 'GeneA (亚基 α)', 12, CORAL, 700)
    center(s, 284, 371, 'AND', 13, CORAL, 700)
    s.rect(310, 344, 150, 44, ROSE, r=6, stroke=CORAL, stroke_width=2)
    center(s, 385, 371, 'GeneB (亚基 β)', 12, CORAL, 700)

    center(s, 492, 412, 'OR', 14, TEAL, 700)
    s.rect(190, 434, 210, 44, MINT, r=6, stroke=TEAL, stroke_width=2)
    center(s, 295, 461, 'GeneC (独立同工酶)', 12, TEAL, 700)

    s.line(466, 366, 534, 404, INK, 2, arrow=True)
    s.line(406, 456, 534, 416, INK, 2, arrow=True)
    s.rect(540, 384, 184, 54, SKY, r=8, stroke=BLUE, stroke_width=2)
    center(s, 632, 416, '反应通量 v', 14, BLUE, 700)
    s.text(108, 514, '• 敲 GeneA + GeneC：复合物散架且唯一备份同工酶消失 → 反应彻底瘫痪！', 13, CORAL, weight=700)

    smart_card(s, 78, 572, 678, 224, MINT, '将转录组/蛋白组表达值投射到通量上限的木桶映射规则',
               ('• 当做组织特异性模型整合（如癌症 vs 正常肝表达谱）：',
                '  AND 节点取所有必需亚基表达的 最小值 min(A, B)（一短俱短）；',
                '  OR 节点取同工酶累加 sum(AB, C) 或最大值 max(AB, C) 估算总酶活！'), TEAL)

    smart_card(s, 842, 266, 678, 168, SAND, '布尔真理表 1：单敲与多敲后果快速推演',
               ('• 若 GPR = (A AND B) OR C：单敲 A → C 依然支撑 100% 存活；',
                '• 单敲 C → AB 复合物支撑 100% 存活；双敲 (A, C) → 反应通量 v ≡ 0！'), GOLD_INK)
    smart_card(s, 842, 452, 678, 168, ROSE, '为什么忽略 GPR 仅拿“基因列表直接贴 KEGG 富集”很危险？',
               ('• 一条反应可能由 10 个亚基共同组成；若只有 1 个催化大亚基变化而另 9 个',
                '  恒定高表达，或者 10 个同工酶里只死了一个，整个反应通量其实毫发无伤！'), CORAL)
    smart_card(s, 842, 638, 678, 158, PALE, 'SBML Level 3 fbc 标准写法',
               ('• 在 COBRApy 中以 reaction.gene_reaction_rule 严格存为可解析 AST 语法树。',), MUTED)

    s.foot('COBRA GPR boolean mapping: AND (enzyme complex subunits) vs OR (alternative isoenzymes).')
    return s.save(dict(
        operators=['AND', 'OR'],
        complex_expression='min',
        isoenzyme_expression='max / sum',
    ))


def memote_qc():
    s = SysBioSVG('18-01-memote-mass-charge-egc-qc.svg',
                  'MEMOTE（Lieven 等, Nat Biotechnol 2020）：原子守恒、电荷平衡与无效能量闭环',
                  'MEMOTE 测试套件严密核验 SBML Level 3 fbc 模型的反应原子/电荷守恒、化学计量一致性及关断外部进料仍产 ATP 的 EGC 永动机闭环', 920)
    pair(s, 678,
         ('物理守恒第一性原则：原子数与净电荷必分毫不差', '内部漏记一颗质子 H+ 或 H2O 即能被求解器利用刷出无限 ATP'),
         ('无效能量生成循环（EGC）自检与 MEMOTE 综合分', '断绝碳源却仍能空手产出 ATP 意味模型含有热力学致命闭环！'))

    smart_card(s, 78, 266, 678, 168, ROSE, '1. 质量与电荷守恒（test_reaction_mass_balance）',
               ('• 除 Exchange 跨边界摄取、Demand 与组装 Biomass 外，全部内部反应的',
                '  C/H/O/N/P/S 原子总数及总电荷数必须左右两边精确相等！'), CORAL)
    smart_card(s, 78, 452, 678, 168, SAND, '2. 无效能量循环（Energy Generating Cycles, EGC）抓捕',
               ('• 自检招式：关闭全部外部葡萄糖/谷氨酰胺/氧等进料边界后最大化 ATP 水解；',
                '• 若仍能凭空算出 v_ATP > 0，证明存在由可逆方向标错组成的永动机假闭环！'), GOLD_INK)
    smart_card(s, 78, 638, 678, 158, SKY, '3. 跨库注释深度与 SBML Level 3 fbc 合规性',
               ('• 检验 BiGG/KEGG/ChEBI/InChIKey 覆盖度与 CI/CD（GitHub Actions）自动评分报告。',), BLUE)

    smart_card(s, 842, 266, 678, 286, MINT, '断碳源测试：真模型（零产 ATP）vs 含 EGC 漏水坏模型', (), TEAL)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2], [0, 600, 1200], 2.5, 1380, '全断碳源与养分输入状态下检测', 'ATP 空转生成速率', xmin=0)
    for x0, val, fill, lbl in [(0.7, 0, TEAL, '合格守恒模型: 0 (通过)'), (1.7, 920, CORAL, '含 EGC 漏水环: +1000 报废!')]:
        bx = xp(x0) - 34
        by = yp(val)
        s.rect(bx, by, 68, max(yp(0) - by, 4), fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 842, 572, 678, 224, PALE, '为何早期大量发表过的 GEM 过不了 MEMOTE 的基本一致性检测？',
               ('• 过去把几百个跨库反应贴到一起时常默认全设成双向可逆 [-1000, +1000]，顺便',
                '  凑成一条正反向转氨+脱氨同时绕圈把 NADH 变 ATP 的永动机，彻底毁掉定量真实性！'), MUTED)

    s.foot('Lieven et al., Nat Biotechnol 2020 (MEMOTE: mass/charge balance, stoichiometric consistency & EGC check).')
    return s.save(dict(
        memote_ref='Lieven et al., Nat Biotechnol 2020',
        test_name='test_reaction_mass_balance',
        sbml_spec='SBML Level 3 fbc',
        detects_egc=True,
    ))


def fba_sv0_bof():
    s = SysBioSVG('18-02-stoichiometric-sv0-biomass-bof.svg',
                  '通量平衡分析基础：化学计量矩阵 S·v = 0 与生物质目标函数 BOF',
                  'COBRApy（Ebrahim 2013）靠稳态守恒 S·v = 0 与边界 lb ≤ v ≤ ub 筑成多面体解空间，并通过最大化生物质合成反应 BOF 预测细胞最大生长率', 920)
    pair(s, 678,
         ('为何不测 2,000 个酶 Km/kcat 也能解全网流率？', '细胞代谢物快速平衡使拟稳态 S·v = 0 在倍增时间尺度极准'),
         ('线性规划多面体最大化：max cᵀv (s.t. S·v=0, lb≤v≤ub)', '将全部前体按细胞实测组分组装成 BOF 伪反应作为进化目标'))

    smart_card(s, 78, 266, 678, 286, SKY, '高维稳态可行凸多面体（Solution Space）与目标向量推进', (), BLUE)
    s.poly([(160, 492), (240, 366), (490, 358), (620, 434), (540, 506), (160, 492)], BLUE, 2.5, fill=SKY)
    s.line(370, 444, 480, 364, CORAL, 3, arrow=True)
    s.circle(490, 358, 8, CORAL, stroke=INK, sw=1.8)
    center(s, 490, 338, '最优生长率顶点 Z* = max v_BOF', 12, CORAL, 700)
    center(s, 415, 534, '可行多面体内满足 S·v = 0 且 lb ≤ v ≤ ub（外部属不可行区）', 12, BLUE, 700)

    smart_card(s, 78, 572, 678, 224, MINT, 'S·v = 0 方程内部几何含义（m 行代谢物 × n 列反应）',
               ('• 因为反应数目通常远超代谢物种类（n > m，典型 2500 反应 × 1800 物质），',
                '  方程组高度欠定，形成高维连续多面体空间（零空间 Null Space + 上下界裁剪）；',
                '• 外部摄取上限 lb/ub（例葡萄糖 ≤ 10 mmol/gDW/h）决定生长极限天花板！'), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, '生物质目标函数 BOF（Biomass Objective Function）由什么拼成？',
               ('• 不是凭空想象！需按实验干重测定目标微生物真实的宏观化学组成配方：',
                '  ① 20 种氨基酸按蛋白比例；② 4 种脱氧/核糖核苷酸；③ 细胞壁肽聚糖与脂质；',
                '  ④ 关键维生素辅酶 + 聚合合成消耗的生长相关维持能量 GAM (ATP)；',
                '• 缺任意一种必需前体都会因化学计量卡壳令 v_BOF 立刻跌零！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, 'COBRApy（Ebrahim 等, BMC Syst Biol 2013）标准 Python 工程接口',
               ('• 全面取代旧版商用 MATLAB 工具箱，一行 model.optimize() 调度 GLPK/HiGHS/Gurobi；',
                '• 无缝集成 Pandas / SciPy / MEMOTE 实现全自动化百万次通量扰动！'), MUTED)

    s.foot('Ebrahim et al., BMC Syst Biol 2013 (COBRApy); Orth et al., Nat Biotechnol 2010 (FBA & BOF).')
    return s.save(dict(
        cobrapy_ref='Ebrahim et al., BMC Syst Biol 2013',
        steady_state_eq='S*v = 0',
        objective='BOF (Biomass Objective Function)',
    ))


def fba_vs_pfba():
    s = SysBioSVG('18-02-fba-multiple-optima-vs-pfba.svg',
                  '警惕 FBA 简并多解性陷阱（Alternative Optima）与简约通量 pFBA 解法',
                  '标准 FBA 最优解面往往是一块含无数平行分流的平坦平台，随求解器变数乱跳；pFBA 在维持最大生长率下二次优化 min Σ|v_i| 找最省酶单解', 920)
    pair(s, 678,
         ('标准 FBA 致命黑箱：同等最大生长下存在无数分流解', '换个求解器甚至换一行反应顺序，内部旁路流向可能翻个个儿'),
         ('pFBA（Parsimonious FBA）：二次优化总通量和最小', '基于“合成越多酶越耗核糖体/ATP”生物经济学原理收敛洁净代表解'))

    smart_card(s, 78, 266, 678, 286, ROSE, '几何直观：标准 FBA 最优是一整块平行边界“平台”（非唯一顶点）', (), CORAL)
    s.poly([(140, 496), (200, 384), (560, 384), (660, 466), (540, 518), (140, 496)], CORAL, 2.5, fill=ROSE)
    s.line(180, 384, 580, 384, TEAL, 4)
    center(s, 380, 332, '整个水平线段上任意一点生长率 v_BOF 完全一样达到最大 Z*！', 12, TEAL, 700)
    s.circle(230, 384, 8, BLUE, stroke=INK, sw=1.8)
    s.circle(530, 384, 8, GOLD_INK, stroke=INK, sw=1.8)
    center(s, 230, 364, 'pFBA 最优解 (总和最小)', 11, BLUE, 700)
    center(s, 530, 364, '默认随机撞点 (带冗余绕圈)', 11, GOLD_INK, 700)

    smart_card(s, 78, 572, 678, 224, SKY, '两步法数学形式化（cobra.flux_analysis.pfba）',
               ('• Step 1：先算得传统单目标最大生物质生长极限 Z* = max v_BOF；',
                '• Step 2：新增约束锁定 v_BOF ≥ γ·Z*（默认 γ=1.0），更换目标为',
                '  min Σ |v_i|（最小化全网络总反应通量绝对值和），吐出最紧凑无冗绕流！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '为什么细胞自身也倾向于 pFBA 的“简约原则”？',
               ('• 生物体内任何一条反应速率都背后需要核糖体投入昂贵的氨基酸与 ATP 翻译出',
                '  大量蛋白质酶体来支撑催化（Proteome Allocation Constraint）；',
                '• 毫无生理意义却白白加大总通量的无效并行支路在真实进化竞争中会被淘汰，',
                '  因而 pFBA 在大肠杆菌、酵母定量中心碳预测上吻合度远超随意取出的常规 FBA！'), TEAL)

    smart_card(s, 842, 538, 678, 258, SAND, '更前沿升级：整合酶分子量与催化周转率的 ecModel / GECKO',
               ('• pFBA 对所有反应施加了等权重的 L1 最小惩罚；若进一步引入实测单酶参数',
                '  k_cat（周转率）与分子量 MW 约束（Σ v_i · MW_i / k_cat,i ≤ P_total），即为',
                '  近年来最精准预测溢出代谢（Overflow Metabolism / 巴斯德或瓦博格效应）的酶约束模型！'), GOLD_INK)

    s.foot('Lewis et al., Mol Syst Biol 2010 (pFBA); Sánchez et al., Mol Syst Biol 2017 (GECKO enzyme constraints).')
    return s.save(dict(
        method='pFBA',
        pfba_objective='min sum(|v_i|)',
        advanced_model='GECKO / ecModel',
    ))


def fva_bottlenecks():
    s = SysBioSVG('18-02-fva-flux-variability-bottlenecks.svg',
                  '通量变异性分析 FVA：界定 [v_min, v_max] 识别刚性瓶颈酶与闭合假环',
                  'FVA 在维持近最优生长率（如 fraction_of_optimum = 0.95）内测算每条反应最小最大值区间；窄正区间为必经瓶颈，±1000 飙飞提示闭环需开 loopless', 920)
    pair(s, 678,
         ('FVA 不挑一个解，而量出每一条反应的“活动自由度区间”', 'pFBA 给中位推荐线，FVA 告诉你谁根本动弹不得、谁可以自由替代'),
         ('三类 FVA 诊断指纹：必需硬瓶颈 vs 冗余旁路 vs 闭环报警', '发现 [-1000, +1000] 极端区间必须上 loopless_fva 去环！'))

    smart_card(s, 78, 266, 678, 286, SKY, '典型代谢反应在 γ = 95% 最优生长约束下的 FVA 区间图谱', (), BLUE)
    s.line(360, 326, 360, 514, INK, 1.8)
    center(s, 360, 536, '零通量线 v = 0', 11, INK, 700)
    for y0, x_l, x_r, fill, col, lbl in [
        (344, 488, 502, ROSE, CORAL, 'R1 刚性瓶颈: [14.8, 15.2] (极窄必需靶点!)'),
        (404, 360, 515, MINT, TEAL, 'R2 冗余旁路: [0, 18.0] (可被他路完全替掉)'),
        (464, 150, 580, SAND, GOLD_INK, 'R3 疑有闭环: [-1000, +1000] (快开 loopless!)'),
    ]:
        s.rect(x_l, y0, max(x_r - x_l, 10), 26, fill, r=4, stroke=col, stroke_width=2)
        s.text(106 if x_l > 200 else 106, y0 - 6, lbl, 11, col, weight=700)

    smart_card(s, 78, 572, 678, 224, MINT, 'COBRApy 工程调用与关键超参设定',
               ('• cobra.flux_analysis.flux_variability_analysis(model, fraction_of_optimum=0.95)',
                '• 为什么别设死 1.00 而常放宽到 0.90–0.99？真实实验有测量与生理微波动，',
                '  如果死卡绝对 1.00 尖点，某些实质仅慢 0.5% 就能绕开的旁路会被错判成“绝对刚性”！'), TEAL)

    smart_card(s, 842, 266, 678, 168, ROSE, '诊断分类 1：v_min > 0 且极窄 → 高确定性酶靶点',
               ('• 全网络怎么重新调配碳源都绕不开该反应；若想研发精准抗菌药或阻断肿瘤',
                '  特定合成流，此类刚性必需瓶颈优先级远高于可在旁路兜圈的高表达酶！'), CORAL)
    smart_card(s, 842, 452, 678, 168, SAND, '诊断分类 2：v_min = 0 而 v_max > 0 → 完全可替冗余支路',
               ('• 这也是为什么很多转录组看似高表达的基因单敲除后菌株完全死不了的根源，',
                '  往往得跟另一侧并行支路组合双敲才现杀伤力！'), GOLD_INK)
    smart_card(s, 842, 638, 678, 158, PALE, '诊断分类 3：[-1000, +1000] 触顶爆表 → 必加 loopless = True',
               ('• 内部纯循环反应顺/逆着转都满足 Sv=0；开启 loopless 约束强迫热力学消环。',), MUTED)

    s.foot('Mahadevan & Schilling, Metab Eng 2003 (FVA); Schellenberger et al. (Loopless FVA).')
    return s.save(dict(
        fraction_of_optimum_range=[0.90, 0.99],
        loopless_flag='loopless=True',
        unbounded_loop_bounds=[-1000, 1000],
    ))


FIGURES = [
    carveme_reconstruction,
    gpr_boolean_rules,
    memote_qc,
    fba_sv0_bof,
    fba_vs_pfba,
    fva_bottlenecks,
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
