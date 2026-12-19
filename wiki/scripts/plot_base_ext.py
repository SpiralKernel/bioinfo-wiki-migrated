#!/usr/bin/env python3
"""Build six additional teaching SVGs for the expanded Topic 00 (Public Foundation)."""

from argparse import ArgumentParser
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_spatial_g12 import audit, badge, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, SVG as StructSVG, axes, center, pair,
)

OUT = ROOT / '00-公共基座/assets'
WHITE = '#FFFFFF'


class BaseSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def bedtools_and_sort():
    s = BaseSVG('00-bedtools-intersect-and-sort-trap.svg',
                '命令行流式边界：bedtools 重叠率参数 f/F/r 与排序序一致性',
                'A=[0,1000) 与 B=[800,1200) 重叠 200 bp；-sorted 须三文件染色体序完全一致方可常数内存跑流', 920)
    pair(s, 678,
         ('区间重叠判定算例（A=1,000 bp, B=400 bp, 交集=200 bp）', '-f 按 A 占比（20%）；-F 按 B 占比（50%）；-f -r 要求双向同步达标'),
         ('LC_ALL=C 字符序 vs 核型序与 samtools 流管道', '三份文件染色体顺序微差即破坏 -sorted -g 流式合并'))

    smart_card(s, 78, 266, 678, 198, SKY, '几何交集拆解：[0, 1000) ∩ [800, 1200) = [800, 1000)', (), BLUE)
    # Schematic aligned interval bars cleanly separated from text
    s.rect(140, 342, 340, 26, BLUE, r=4)
    center(s, 140 + 170, 360, 'A = [0, 1000)  ·  1,000 bp', 15, WHITE, 700)
    s.rect(412, 384, 150, 26, TEAL, r=4)
    center(s, 412 + 75, 402, 'B = [800, 1200)', 14, WHITE, 700)
    s.rect(412, 420, 68, 24, CORAL, r=4)
    s.text(494, 437, '交集 = 200 bp（占 A 0.20；占 B 0.50）', 15, CORAL, weight=700)

    smart_table(s, (78, 212, 432, 560, 756), 482, 54,
                ('参数组合', '检验不等式', '算例结论', '适用生物学情景'),
                [('-f 0.5', '200/1000 = 0.20 ≥ 0.5?', '剔除 ❌', '查询大部分落在靶区'),
                 ('-F 0.5', '200/400 = 0.50 ≥ 0.5?', '保留 ✓', '查询须覆盖一半以上特征'),
                 ('-f 0.5 -r', 'A 与 B 双向同时 ≥ 0.5?', '剔除 ❌', 'CNV / SV 对等匹配')],
                highlights=(1,), font_size=15)

    smart_card(s, 78, 708, 678, 106, MINT, '-sorted -g genome.txt：峰值内存从 10–40 GB 降至 O(1)',
               ('不加 -sorted 时整个 -b 文件载入内存树；开启后双指针同步扫描仅占几十 MB！',), TEAL)

    smart_card(s, 842, 266, 678, 184, ROSE, '致命排序陷阱：字典序（LC_ALL=C）vs 物理核型序（sort -V）',
               ('• LC_ALL=C sort -k1,1：排为 chr1 → chr10 → chr11 → chr2（先 1 后 2）；',
                '• BAM/genome.txt 常见核型序：chr1 → chr2 → ... → chr10；',
                '若 a.bed、b.bed 与 -g genome.txt 三者序不一致，-sorted 立刻报错或漏交集！'), CORAL)
    smart_card(s, 842, 468, 678, 166, SAND, 'awk 与 grep 两大日常翻车保护',
               ('• awk -F"\\t" -v OFS="\\t"：防 GTF 第 9 列带空格属性列被默认空白炸碎；',
                '• 匹配染色体严禁写 grep "^chr1"，它会把 chr10..19 一并误捞出！'), GOLD_INK)
    smart_card(s, 842, 652, 678, 162, PALE, 'samtools / bcftools 管道中间层必须加 -u / -Ou',
               ('bcftools view -u ... | bcftools norm -Ou ... | bcftools view -Oz -o out.vcf.gz',
                '中间传递未压缩二进制流，避免无意义“压缩→立刻解压”消耗 60% 以上 CPU。'), INK)

    s.foot('全部算例以 0-based 半开 BED 区间精确核验；管道内部请始终锁定 LC_ALL=C 保持环境无关性。')
    return s.save(dict(
        interval_a=[0, 1000], interval_b=[800, 1200], overlap=[800, 1000],
        len_a=1000, len_b=400, overlap_bp=200,
        frac_a=0.20, frac_b=0.50,
        decisions=dict(f_05=False, F_05=True, f_05_reciprocal=False),
        streaming_complexity=dict(unsorted='O(|B|)', sorted='O(1)'),
    ))


def sparse_and_parquet():
    s = BaseSVG('00-sparse-matrix-csr-csc-and-chunking.svg',
                '高通量存储架构：稀疏矩阵 CSR/CSC 不对称与 HDF5/Zarr 分块陷阱',
                '十万细胞 × 两万基因在 5% 非零率下省 20× 内存；极长条分块会在取单基因时迫使全盘重读', 920)
    pair(s, 678,
         ('CSR 行压缩 vs CSC 列压缩与分块（Chunking）放大', '100,000 × 20,000 矩阵（5% 非零）：稠密 16 GB → 稀疏 800 MB'),
         ('行式文本 CSV/gzip vs 列式二进制 Parquet + DuckDB', 'Projection 与 Predicate 双下推告别爆内存 read_csv'))

    smart_table(s, (78, 186, 376, 566, 756), 270, 56,
                ('矩阵存储形态', '按细胞切片（行）', '按基因切片（列）', '常用归属 / 内存'),
                [('Dense float64', '直接偏移 O(1)', '直接偏移 O(1)', '占满 16 GB RAM'),
                 ('CSR 行压缩', 'O(nnz_row) 极快', 'O(nnz) 全扫极慢！', 'AnnData (~800 MB)'),
                 ('CSC 列压缩', 'O(nnz) 跨列慢', 'O(nnz_col) 极快', 'Seurat / 转基因图')],
                highlights=(1, 2), font_size=15)

    smart_card(s, 78, 514, 678, 154, ROSE, 'HDF5 / Zarr 灾难级长条分块：(1, 20000) I/O 放大',
               ('若每块存 1 颗细胞 × 20,000 基因，在读取仅 1 个基因时硬盘被迫遍历解压全部 100,000 个块——',
                '仅取 0.005% 的信息却生生读完 100% 磁盘总数据量！均衡正方分块 (1024, 1024) 兼顾双轴。'), CORAL)
    smart_card(s, 78, 684, 678, 130, MINT, '多进程并发写入首选 Zarr（OME-NGFF / TileDB）',
               ('HDF5 原生单文件互斥写锁易损坏文件头；Zarr 每块独立文件可高并发无锁安全落盘。',), TEAL)

    smart_card(s, 842, 266, 678, 182, SKY, 'Parquet 列投影下推（Projection Pushdown）原理',
               ('200 列宽表里各列在磁盘上独立连续压缩；查询仅选 ["snp_id", "beta", "p_value"] 时，',
                'DuckDB 与 Polars 直接跳过其余 197 列字节流不解码，速度与内存收益跨量级！'), BLUE)
    smart_card(s, 842, 466, 678, 174, MINT, '谓词下推（Predicate Pushdown）与静态 Schema 防错',
               ('• 行组页脚记录各列 min/max 极值，filter(pval < 5e-8) 整页跳过无关块；',
                '• 静态类型页脚永久保护 Sample_ID 前导零 "0012" 与 "MARCH1" 不被篡改。'), TEAL)
    smart_card(s, 842, 658, 678, 156, PALE, '常见工程选型速查法则',
               ('• 100+ MB 中间大矩阵与空间坐标层 → AnnData/Zarr（均衡 2D Chunk）；',
                '• 百万至亿行 GWAS/元数据表 → Parquet + Polars scan_parquet / DuckDB SQL。'), INK)

    s.foot('示例矩阵按 100,000 × 20,000、float64 (8B) 稠密 vs 5% 非零 CSR (float32+int32) ≈ 800 MB 计算。')
    return s.save(dict(
        matrix_dims=[100_000, 20_000], total_entries=2_000_000_000,
        dense_float64_gb=16.0, sparsity_nonzero_frac=0.05,
        sparse_csr_approx_mb=800.0, compression_ratio_fold=20.0,
        balanced_chunk_shape=[1024, 1024],
    ))


def survival_and_deff():
    s = BaseSVG('00-survival-censoring-and-mixed-deff.svg',
                '高阶统计防线：CLR 比例不变、不朽时间偏倚与混合效应设计效应',
                'CLR 保持 1:2 菌比值 ln(2)=0.6931 恒定；忽视 6 患者×100 细胞相关性会令自由度虚高超 20 倍', 920)
    pair(s, 678,
         ('单纯形 CLR 比例不变性与不朽时间偏倚（Immortal Time）', '静态分组把随访确诊前无死窗赠给治疗组制造 HR 假象'),
         ('嵌套层级与 Kish 设计效应：DEFF = 1 + (m − 1) · ICC', '6 名患者 × 100 颗细胞 (ICC=0.20) → 实际有效 N_eff ≈ 28.8'))

    smart_card(s, 78, 266, 678, 168, SKY, 'CLR 尺度不变算例：A:B 比例从 (20%:40%) 变 (10%:20%)',
               ('菌 C 暴涨导致菌 A、B 表面百分比同时腰斩，但在 CLR 对数中心空间：',
                'CLR(B) − CLR(A) = ln(0.40/0.20) = ln(0.20/0.10) = ln(2) ≈ 0.6931 严格不变！'), BLUE)
    smart_card(s, 78, 452, 678, 204, ROSE, '生存分析陷阱：90 天“不朽时间偏倚”与曲线交叉违例',
               ('• 若入组“靶向/二线治疗组”必须先活过 t₀ = 90 天检测期，拿静态分组从 t=0 起算等于',
                '  白送治疗组 90 天零死亡窗，可伪造出假 HR = 0.4！须改 Landmark (t₀ 起) 或时变 Cox；',
                '• 拟合 Cox 必运行 cox.zph() 核验 Schoenfeld 残差；KM 曲线交叉禁用单一 HR！'), CORAL)
    smart_card(s, 78, 674, 678, 140, MINT, '右删失（status=0）黄金规则',
               ('绝不可直接删掉失访样本或当作在末次随访日死亡，只能纳入对应时刻风险集估算概率。',), TEAL)

    smart_card(s, 842, 266, 678, 286, SAND, 'Kish DEFF = 1 + 99×0.20 = 20.8 ⇒ N_eff ≈ 28.8', (), GOLD_INK)
    xp, yp = axes(s, 956, 366, 440, 124, (), [0, 300, 600], 3, 660, '', '样本统计自由度', xmin=0)
    s.rect(xp(0.8) - 44, yp(600), 88, yp(0) - yp(600), CORAL, r=5)
    center(s, xp(0.8), yp(600) - 9, '600 (伪重复幻觉)', 15, CORAL, 700)
    center(s, xp(0.8), yp(0) + 23, '直接逐细胞检验', 15, INK, 700)
    s.rect(xp(2.2) - 44, yp(28.8), 88, yp(0) - yp(28.8), TEAL, r=5)
    center(s, xp(2.2), yp(28.8) - 9, 'N_eff ≈ 28.8', 16, TEAL, 700)
    center(s, xp(2.2), yp(0) + 23, 'ICC=0.20 实际自由度', 15, INK, 700)

    smart_card(s, 842, 570, 678, 124, SKY, '线性混合效应模型 LMM 规范写法（lme4）',
               ('lmer(expr ~ group + age + (1 | patient_id))：群体均值作固定效应，患者基线偏倚作随机截距。',), BLUE)
    smart_card(s, 842, 710, 678, 104, PALE, '患者数极少时（每组仅 2–4 人）优先 Pseudobulk',
               ('随机截距自由度渐近仍可能乐观，稳健做法仍是先聚合成患者均值或患者总计数再检验。',), MUTED)

    s.foot('CLR 算例与 DEFF 公式经 Python 精确核验；不朽时间偏倚需在队列设计阶段即对齐随访时间零点。')
    return s.save(dict(
        clr_example=dict(s1=[0.2, 0.4, 0.4], s2=[0.1, 0.2, 0.7], log_ratio_b_to_a=round(math.log(2), 4)),
        immortal_time_window_days=90,
        deff_example=dict(clusters=6, m_per_cluster=100, nominal_n=600, icc=0.20,
                          deff=20.8, effective_n=round(600 / 20.8, 1)),
    ))


def pca_umap_geometry():
    s = BaseSVG('00-pca-vs-umap-tsne-geometry-trap.svg',
                '高维降维几何：PCA 尺度霸权 vs UMAP / t-SNE 局部几何失真',
                '未标准化 PCA 易被高方差维度垄断 99.99%；严格践行“高维算邻居、二维只画图”铁律', 920)
    pair(s, 678,
         ('PCA 尺度不均吞噬算例（100.0 vs 0.01 方差）', '必须按 Z-score 均衡标准化并排查前 5 PC 是否与 QC/深度共线'),
         ('UMAP / t-SNE 几何失真与四大距离公式适用域', '禁止从二维投影间距、簇面积下定量结论或重跑 K-means'))

    smart_card(s, 78, 266, 678, 272, ROSE, '未缩放 PCA：PC1 被高方差特征(100.0 vs 0.01)吞噬 99.99%', (), CORAL)
    xp, yp = axes(s, 196, 366, 440, 120, (), [0, 50, 100], 3, 112, '', 'PC1 方差贡献 (%)', xmin=0)
    s.rect(xp(0.8) - 44, yp(99.99), 88, yp(0) - yp(99.99), CORAL, r=5)
    center(s, xp(0.8), yp(72), '99.99%', 16, WHITE, 700)
    center(s, xp(0.8), yp(0) + 22, '未缩放原始 PCA', 15, INK, 700)
    s.rect(xp(2.2) - 44, yp(50.0), 88, yp(0) - yp(50.0), TEAL, r=5)
    center(s, xp(2.2), yp(50) - 9, '50.0% 均衡占比', 15, TEAL, 700)
    center(s, xp(2.2), yp(0) + 22, 'Z-score 缩放后', 15, INK, 700)

    smart_card(s, 78, 556, 678, 124, SAND, 'PCA 第一件事：用 QC 指标关联排查技术主轴',
               ('计算 cor(PC1..5, total_UMI / mito% / missing_rate)，防把测序深度漂移误作生物亚型！',), GOLD_INK)
    smart_card(s, 78, 696, 678, 118, MINT, '正确工程顺序：高维算邻居（PC1..30），二维只作画布',
               ('聚类 Leiden、轨迹推断与 PERMANOVA 检验均须立足高维线性表示而非二维投影。',), TEAL)

    smart_table(s, (842, 1018, 1258, 1520), 270, 56,
                ('几何 / 距离', '真实数学本质与保真特性', '违禁越界推论行为'),
                [('t-SNE / UMAP', '局部邻域图保序压缩，全局崩塌', '拿簇间空白宽窄、团块面积下定量'),
                 ('Euclidean L₂', '对齐均值方差下直线距离', '直接输入未标准化高量纲差矩阵'),
                 ('Cosine', '仅测方向夹角，免疫尺度倍增', '误认为零表达差异等同生物学一致'),
                 ('Aitchison (CLR)', '唯一满足单纯形公理真实度量', '在含大比例真零值矩阵忘记稳健替代')],
                color=BLUE, highlights=(0, 3), font_size=15)

    smart_card(s, 842, 566, 678, 122, ROSE, '调参 Cherry-picking 与二维聚类红线',
               ('调变 perplexity (5→50) / n_neighbors 可任意拼拆簇；严禁在 2D UMAP 上再跑 K-means。',), CORAL)
    smart_card(s, 842, 704, 678, 110, PALE, '聚类稳健性必需：多分辨率扫描 + 子采样 ARI > 0.85',
               ('任意单一 Leiden 分辨率不足为凭，须展示跨分辨率谱系连贯图谱与抽样重复一致度。',), MUTED)

    s.foot('定量示例：100.0 / (100.0 + 0.01) = 99.990%；UMAP 见 McInnes et al. 2018，t-SNE 见 Maaten & Hinton 2008。')
    return s.save(dict(
        pca_scale_dominance=dict(var_f1=100.0, var_f2=0.01, unscaled_pc1_pct=round(100.0 / 100.01 * 100, 2),
                                 zscore_pc_pct_uncorrelated=50.0),
        clustering_stability_ari_threshold=0.85,
        forbidden_2d_practices=['cluster distance comparison on UMAP', 'clustering on 2D UMAP coordinates'],
    ))


def hpc_slurm_containers():
    s = BaseSVG('00-hpc-slurm-memory-io-and-containers.svg',
                '超算集群工程：Apptainer 容器隔离与 SLURM 线程超订 / Exit 137 诊病',
                'Docker 守护进程有 root 安全风险故超算首选 .sif；未锁 OMP 线程引发 16×16=256 核抢占雪崩', 920)
    pair(s, 678,
         ('Apptainer/Singularity（Rootless .sif）vs Docker', '为什么需 --containall 与将缓存移出 $HOME 至 /scratch'),
         ('SLURM -c vs -n、乘法线程超订（256 核雪崩）与退出码', '读懂 Exit 137 (OOM SIGKILL) 与保护 Lustre 元数据'))

    smart_table(s, (78, 224, 488, 756), 270, 58,
                ('核心属性', 'Docker（开发机/云原生）', 'Apptainer（HPC 超算标准）'),
                [('安全权限', '需 root 守护进程（集群禁用）', 'Rootless 延续普通 UID/GID 安全'),
                 ('镜像形态', '多层分层本地引擎缓存', '单个只读不可变 .sif 文件方便分发'),
                 ('隐形隐患', '忘挂卷致输出随容器退出销毁', '不加 --containall 会渗入 $HOME dirty 包')],
                highlights=(2,), font_size=15)

    smart_card(s, 78, 514, 678, 146, MINT, '黄金容器执行命令模板（隔离渗漏 + 挂载外部高速盘）',
               ('export APPTAINER_CACHEDIR=/scratch/$USER/.apptainer_cache',
                'apptainer exec --containall --bind /scratch/proj:/data img.sif tool ...'), TEAL)
    smart_card(s, 78, 676, 678, 138, ROSE, 'Lustre / GPFS 并行存储死穴：十万碎小文件雪崩',
               ('避免在 $HOME 跑 Conda 安装或解压千万零碎暂存文件；应把中间临时池迁至每节点本地盘 $TMPDIR。',), CORAL)

    smart_card(s, 842, 266, 678, 206, ROSE, '线程乘法超订灾变：16 进程 × 默认 16 BLAS = 256 线程拥堵！',
               ('申请 --cpus-per-task=16 (-c 16) 起 16 个 Python 子进程时，若不设线程上限：',
                '• NumPy / OpenBLAS 各自自动再拉 16 核 → 16 × 16 = 256 线程抢 16 颗物理核，算力暴跌；',
                '• 脚本开头锁死：export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1'), CORAL)
    smart_card(s, 842, 488, 678, 114, SAND, '--cpus-per-task (-c) vs --ntasks (-n) 致命混用',
               ('单节点多线程工具用 -c 8；误写 -n 8 并套 srun 会同启动 8 份一样脚本相互踩坏输出！',), GOLD_INK)

    smart_table(s, (842, 1020, 1218, 1520), 616, 48,
                ('sacct 状态 / 码', '系统物理根因', '排雷调优标准化操作'),
                [('Exit 137 (128+9)', 'OOM SIGKILL 强杀', '查 MaxRSS 并按峰值 +25% 扩 --mem'),
                 ('Exit 140 / TIME', '超越 --time 时限', '放宽壁钟或按染色体分拆任务并行'),
                 ('BrokenPipe', '上游流异常断流', '核查上游首条 stderr 与 $TMPDIR 空间')],
                color=BLUE, highlights=(0,), font_size=15)

    s.foot('通过 sacct -j <JOBID> --format=JobID,State,ExitCode,ReqMem,MaxRSS 客观核算硬件资源需求。')
    return s.save(dict(
        oversubscription_example=dict(workers=16, blas_threads=16, total_threads=256, physical_cores=16),
        exit_codes=dict(oom=137, signal=9, oom_formula='128 + 9', timeout=140),
        required_apptainer_flags=['--containall', '--bind'],
    ))


def git_nextflow_testing():
    s = BaseSVG('00-git-nextflow-and-pipeline-testing.svg',
                '生信工程化闭环：Git 代码边界、Nextflow 哈希缓存与黄金回归测试',
                '.gitignore 拦住测序大数据；Nextflow publishDir 默认软链清缓存必变死链；秒级断言守底线', 920)
    pair(s, 678,
         ('Git 代码/配置边界与微型测试固件', '彻底阻断 500 MB FASTQ/BAM 污染提交树历史'),
         ('Nextflow DSL2 通道缓存 -resume 与 publishDir 陷阱', '记住默认 mode: "symlink" 在删除 work/ 后全目录失效！'))

    smart_card(s, 78, 266, 678, 156, MINT, '✅ 必须入库追踪（纯文本代码、流程与环境锁表）',
               ('• .py / .R / .sh 脚本、main.nf / Snakefile、nextflow.config / config.yaml；',
                '• environment.yml / renv.lock 与 KB 级合成微型黄金测试数据（tests/fixtures/）。'), TEAL)
    smart_card(s, 78, 438, 678, 168, ROSE, '❌ .gitignore 严防死守禁止入库对象',
               ('*.fastq.gz / *.bam / *.vcf.gz / *.h5ad / *.rds / *.sif / work/ / .snakemake/ / .env；',
                '一旦提交大型二进制入 .git 历史，即使后来 git rm 也无法减负仓库克隆体积。'), CORAL)
    smart_card(s, 78, 622, 678, 192, SKY, '黄金固件回归测试（Golden Fixture Unit Tests）',
               ('每次调配或升级工具后花 < 1 秒运行确定性微算例 pytest / testthat：',
                '• 校验 0-based [9, 10) → 1-based [10, 10] 精确守恒；',
                '• 校验 CLR 对数比 ln(2) 不变性及端到端 -profile test 小跑通。'), BLUE)

    smart_card(s, 842, 266, 678, 174, SKY, 'Nextflow DSL2 通道驱动与 32 位任务哈希缓存',
               ('每个 Process 基于“输入指纹 + 执行脚本 + 参数”生成独立 work/xx/yyyyyy 沙盒；',
                '长流程崩溃修复后凭 -resume 瞬间毫秒跳过全部未变动已完成节点。'), BLUE)
    smart_card(s, 842, 456, 678, 196, ROSE, '高危陷阱：publishDir 默认 symlink 制造“死链空目录”',
               ('如果不写 mode: "copy"，结果文件夹中仅仅创建指向 work/ 缓存池的软链接；',
                '当超算 30 天临时盘清理策略清除 work/ 或手动瘦身删缓存时，成果文件全数作废变死链！',
                '长期归档输出务必明确配置：publishDir "${params.outdir}", mode: "copy"。'), CORAL)
    smart_card(s, 842, 668, 678, 146, PALE, '临床流水线自带审计参数',
               ('附带 -with-report、-with-trace 与 -with-timeline 一并归档逐样本 CPU/内存日志。',), INK)

    s.foot('工程规范适用所有专题脚本开发与大型人群多中心队列生产流水线。')
    return s.save(dict(
        gitignore_patterns=['*.fastq.gz', '*.bam', '*.vcf.gz', '*.h5ad', '*.sif', 'work/', '.env'],
        nextflow_publish_default='symlink',
        nextflow_safe_mode='copy',
        golden_unit_tests=dict(bed0=[9, 10], gff1=[10, 10]),
    ))


FIGURES = (
    bedtools_and_sort,
    sparse_and_parquet,
    survival_and_deff,
    pca_umap_geometry,
    hpc_slurm_containers,
    git_nextflow_testing,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='base-ext-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
