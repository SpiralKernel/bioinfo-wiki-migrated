---
updated: "2026-12-30"
aliases: ["命令行高效文本流与区间运算：grep/awk/jq、samtools/bcftools 与 bedtools"]
---

# 在命令行筛表格、排序和比较区间

> 从注释表中取第九列，遇到一个含空格的基因名，后面的列就对不齐了。问题常出在程序把空格也当成了分隔符。处理大文件前，先拿几行带空格、空值和表头的记录试读，看看每一列被拆成了什么。

一条命令的输出可以直接送给下一条命令，这种连接叫管道。过滤时要知道一行代表什么，比较区间时还要核对坐标规则和排序顺序。

相关阅读　[基因组坐标与注释，为什么会差一个碱基？](基因组坐标体系与注释解析.md) · [读懂 SAM、BAM 和 VCF 的位置与标记](高通量比对与变异格式全景.md)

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

- **排序规则会随语言环境改变。** 想复现按字节的字典序，可以显式写 `LC_ALL=C sort -k1,1 -k2,2n`。第一列按字符排，第二列按数字排。这样 `chr10` 会在 `chr2` 前面。
- **文本字典序（`chr1, chr10, chr2`）vs 物理核型序（`chr1, chr2, ..., chr10`）**：
  使用 `bedtools intersect -sorted -g genome.txt` 时，两份区间文件里的染色体顺序要和 `genome.txt` 一致，同一条染色体内按起点递增。若参考表把 `chr2` 放在 `chr10` 前面，单纯按字典序排序就不符合这张表了。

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

`bedtools intersect -a query.bed -b dbsnp_100M.bed` 默认需要在内存里保存 B 文件的区间信息。B 很大时，可以把两份文件按一致的染色体顺序和起点排好，再用 `-sorted -g genome.sizes` 让程序沿坐标向前扫描。

这种方法通常能节省内存。长区间大量重叠时，同时需要保留的区间仍可能很多，不能保证内存固定，也不宜承诺一定快几倍。可查 [bedtools intersect 的排序说明](https://bedtools.readthedocs.io/en/latest/content/tools/intersect.html)。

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
