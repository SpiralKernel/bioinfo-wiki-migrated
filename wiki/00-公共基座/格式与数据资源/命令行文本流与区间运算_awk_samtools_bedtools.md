# 命令行高效文本流与区间运算：`grep/awk/jq`、`samtools/bcftools` 与 `bedtools`

> **本篇定位**：生信日常处理的原始数据（`FASTQ / SAM / VCF / GTF / BED`）动辄数十 GB，盲目用 Python `pandas` 或 R `read.table` 全量读入内存不仅慢如蜗牛，更容易瞬间触发 OOM 杀死进程。本篇沉淀以 UNIX 管道流为核心的四大底层利器：安全稳健的 `grep / awk / jq` 文本抽取、`LC_ALL=C sort` 字符序陷阱、`samtools / bcftools` 流式零压缩管道，以及 `bedtools` 区间重叠阈值 `-f / -F / -r` 与 `-sorted` 内存革命。
>
> **前置衔接**：关于 `0-based` 半开与 `1-based` 闭区间的坐标转化规则见[基因组坐标体系与注释解析](基因组坐标体系与注释解析.md)；`FLAG` 位运算与 `bgzip` 压缩机制见[高通量比对与变异格式全景](高通量比对与变异格式全景.md)。

---

## 一、`awk / grep / jq` 实战安全守则：别让默认空白分割毁掉注释列

1. **永远锁定 `awk` 的制表符分隔符**：
   默认状态下，`awk '{print $1, $9}'` 会按**任意连续空格或制表符**切分！一旦处理 `GTF/GFF3` 第 9 列属性字段（如 `gene_name "HLA-A"; transcript_biotype "protein_coding";` 中自带空格），不指定 `-F'\t'` 会直接把一列炸裂成十几列！
   ```bash
   # 严格指定输入/输出分隔符为制表符，只提取外显子长度并排除注释头行
   awk -F'\t' -v OFS='\t' '!/^#/ && $3=="exon" {print $1, $4-1, $5, $7}' genes.gtf
   ```
2. **`grep` 匹配染色体的前前缀碰撞**：
   `grep "^chr1"` 会同时把 **`chr1`、`chr10`、`chr11` … `chr19`** 全部捞出来！精确匹配必须在结尾加制表符（`$'\t'`）或在 `grep -Fw` / `awk '$1=="chr1"'` 中使用严格字符串相等判断。
3. **JSON/API 元数据解析用 `jq` 替代脆弱正则**：
   处理空间组学 `scalefactors_json.json`、ENCODE 元数据或 Workflow 审计日志时，用 `jq -r '.spot_diameter_fullres'` 直接抽取严格 JSON 字段，绝不对多行嵌套 JSON 使用脆弱的 `grep + sed`。

---

## 二、`sort` 本地化陷阱与 `bedtools` 区间交集精确算例

![bedtools 重叠率参数 f/F/r 与 LC_ALL=C 排序一致性流式原理](../assets/00-bedtools-intersect-and-sort-trap.svg)

### 1. `sort` 排序的两大血泪坑

- **Locale 区域设置陷阱（必须加 `LC_ALL=C`）**：在某些系统默认的 `en_US.UTF-8` 本地化规则下，文本排序会忽略标点符号或混排大小写，导致字典序结果既不同于二进制字节序、也不同于基因组浏览器期望序。跑 `sort` 务必显式声明 **`LC_ALL=C sort -k1,1 -k2,2n`**！
- **文本字典序（`chr1, chr10, chr2`）vs 物理核型序（`chr1, chr2, ..., chr10`）**：
  当使用 `bedtools intersect -sorted -g genome.txt` 流式运行加速时，**`a.bed`、`b.bed` 以及参考染色体大小表 `genome.txt` 的染色体先后顺序必须完全一致**！哪怕三者中有两个是按 `LC_ALL=C` 排（`chr10` 在 `chr2` 前）、另一个按自然版本/BAM 核型序 `sort -k1,1V` 排（`chr2` 在 `chr10` 前），`-sorted` 会立刻报错中断甚至静默错位漏掉交集！

### 2. `bedtools intersect` 的 `-f`、`-F` 与 `-r` 精确计算对比

假设查询区间 **`A = [0, 1000)`**（长度 **`1,000 bp`**），数据库注释区间 **`B = [800, 1200)`**（长度 **`400 bp`**），物理重叠段为 **`[800, 1000)`**（重叠长度 **`200 bp`**）：
- 重叠占 **`A`** 的比例：$200 / 1{,}000 = \mathbf{0.20\,(20\%)}$；
- 重叠占 **`B`** 的比例：$200 / 400 = \mathbf{0.50\,(50\%)}$。

| 命令参数组合 | 判定不等式 | 本算例判定结果 | 适用生物学场景 |
|---|---|---|---|
| `-f 0.5` | $\text{overlap}/|A| \ge 0.5$ | **不通过（剔除）**：`0.20 < 0.5` | 寻找大部分落在特定靶向区内的查询片段 |
| `-F 0.5` | $\text{overlap}/|B| \ge 0.5$ | **通过（保留）**：`0.50 >= 0.5` | 要求查询片段至少覆盖数据库元件（如外显子）一半以上 |
| `-f 0.5 -r` | **双向同时** $\ge 0.5$ | **不通过（剔除）**：$A$ 仅达 `0.20` | CNV / SV 事件等价匹配（Reciprocal overlap 常用 `-f 0.5 -r` 或 `-f 0.8 -r`） |

### 3. 内存爆炸与流式革命（`O(|B|)` vs `O(1)`）

常规不加 `-sorted` 运行 `bedtools intersect -a query.bed -b dbsnp_100M.bed` 时，程序会把整个 `b` 文件加载进红黑树常驻内存，百兆级 BED 就能轻易吃掉 **10–40 GB RAM**。一旦提前对齐排序序并开启 **`-sorted -g genome.sizes`**，`bedtools` 切换成双指针同步推进，**峰值内存骤降至常数级别 $O(1)$（通常不足几十 MB）**且速度提升数倍！

---

## 三、`samtools / bcftools` 零临时文件流式管道

对动辄 50 GB 的 BAM/VCF 文件切忌落盘中间未过滤文件：

```bash
# 1. 联合管道过滤：-u 输出未压缩中间 BCF/BAM，避免管道上下游重复解压再压缩浪费 CPU！
bcftools view -u -f PASS -i 'INFO/DP>=20' raw.vcf.gz \
  | bcftools norm -m -any -f ref.fa -Ou \
  | bcftools view -Oz -o clean_norm.vcf.gz -@ 4 \
  && tabix -p vcf clean_norm.vcf.gz

# 2. samtools 多核过滤提取高质量唯一比对正负对读段（排除次级 256 与未配对异常）
samtools view -@ 8 -b -q 30 -f 2 -F 2308 aligned.bam \
  | samtools sort -@ 4 -m 2G -o clean.sorted.bam - \
  && samtools index -@ 4 clean.sorted.bam
```

> [!TIP]
> **中间流必用 `-u` / `-Ou`**：UNIX 管道在内存中传递字节流，如果上一条命令默认输出 `bgzip` 高压缩格式、下一条命令立刻解压，会白白浪费 60–80% 的 CPU 时间；用 **`-u`**（`samtools`）或 **`-Ou`**（`bcftools`）传递未压缩二进制流，只在最后一步落盘时开启多线程压制。

---

## 延伸阅读（公共基座关键词卡）

* [命令行文本流 AWK 与 Sort 区域排序陷阱](../../关键词库/格式与质控/命令行文本流AWK与Sort区域排序陷阱.md)
* [区间交集 Bedtools 与染色体核型排序](../../关键词库/格式与质控/区间交集Bedtools与染色体核型排序.md)
* 前置回顾：[基因组坐标体系与注释解析](基因组坐标体系与注释解析.md) ｜ [高通量比对与变异格式全景](高通量比对与变异格式全景.md)
