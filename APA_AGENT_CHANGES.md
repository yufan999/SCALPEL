# 本 fork 相对上游 SCALPEL 的改动

上游：<https://github.com/plasslab/SCALPEL>，基线提交 `3c31ffc`。本 fork（`yufan999/SCALPEL`）的 `main` 供 scAPA_Agent 的 `05_scalpel` 模块使用。以下只列相对 `3c31ffc` 的改动，可用 `git diff 3c31ffc main` 核对。

## 改动清单

| 文件 | 改动 |
|---|---|
| `workflows/reads_processing.nf` | Chromium 分支新增必填参数 `--dedup_mode`（`upstream` 或 `compound_cb_ub`）；samtools 的 sort / markdup（以及 `compound_cb_ub` 中的 view）使用 `task.cpus` 线程；`bam_splitting` 直接使用 CellRanger 的 `.bai`，不再每个任务重建索引；关键管道加 `pipefail` 和计数核对（见下） |
| `src/combined_cell_umi_tag.py`（新增） | 给每条 read 生成临时标签 `XU:Z:<CB>_<UB>`，并统计缺少 CB 或 UB 的 reads，统计 JSON 输出到 stderr，`--stats` 另写计数文件供调用方核对 |
| `workflows/fork_helpers.nf`（新增）、`workflows/*.nf` | 所有调用 `src/` 脚本的 process 带脚本内容的版本令牌，改脚本后 `-resume` 会重算（见「缓存」） |
| `main.nf`、`nextflow.config`、`workflows/*.nf`、`src/gtf_processing.R`、`src/mapping_filtering.R`、`src/ip_filtering.R` | 没有任何读段或结果的染色体默认报错，新增 `--allow_empty_chr` 显式允许（见「空染色体」） |
| `workflows/annotation_preprocessing.nf` | salmon 的 `-p` 由固定的 4 改为 `task.cpus` |
| `src/merge_DGE_PRED.R`、`src/APAtoseurat.R`、`workflows/isoform_quantification.nf` | DGE 改为稀疏矩阵，避免 `pivot_wider` 在大数据上整数溢出（见下）；`dge_generation` 的 `publishDir` 用 `saveAs` 把 `*_APADGE_discarded.tsv` 发布到 `<outputDir>/dge_discarded/`，其余输出仍在 `<outputDir>/` |
| `nextflow.config` | 新增 `ip_allow_empty_chr = ''` 和 `allow_empty_chr = ''`；资源设置与上游相同（`912dc57` 的本机设置已还原，见「资源与运行时限」） |
| `main.nf`、`workflows/reads_processing.nf`、`src/ip_filtering.R` | 内部引物（IP）参考出错时显式报错，不再静默跳过过滤；`ip_filtering` 新增第 7 个输出 `<chr>_ipf.stats.tsv`（见下） |
| `src/ip_filtering.R` | 正链转录本的 IP 片段从不剔除（被负链判断覆盖），已修正（见下） |
| `src/mapping_filtering.R`、`workflows/reads_processing.nf` | 三处从不生效的过滤改为生效；片段读段覆盖过滤 (c) 之前，reads 落在多个不相连位点的 UMI 只保留 read 最多的位点（见下） |
| `src/gtf_processing.R`、`workflows/annotation_preprocessing.nf` | isoform 合并：两条链都从外显子 1 开始比较，只合并窗口内每个外显子都一致的 isoform，并在各组自己的最后一个外显子处记录；合并组以成员级长表和组编号传递，不再反解析 `_` 连接的名字；组内部分成员无 bulk 定量时不再丢弃整组（见下） |

## 测试

- `Rscript tests/check_sparse_dge.R`：将稀疏 DGE 与上游 `3c31ffc` 的稠密脚本逐值对照，覆盖 EM-discarded、NaN/Inf、重复、空输入及 140000×16600 大矩阵。需要 Seurat、data.table、Matrix、argparse 等 R 包，且克隆中须有 `3c31ffc` 历史对象。
- `python3 tests/check_dedup_tagger.py`：用合成 BAM 检查 tagger 和 samtools markdup；PATH 中需要 samtools，bam2bed 可选。
- `Rscript tests/check_ip_filtering.R`：用合成 reads 检查 `ip_filtering.R`：空参考报错、显式放行、正负链正例剔除、阈值负例、格式错误报错、过滤前后没有 read 时报错或显式放行，以及统计文件。
- `NEXTFLOW=<nextflow> bash tests/check_ip_reference.sh`：检查 `main.nf` 对 tar.gz / gz / 列数不对 / 不存在的 `--ipdb` 直接报错，以及 `ip_splitting` 空分片报错与 `--ip_allow_empty_chr` 放行（驱动脚本 `tests/check_ip_splitting.nf`）。
- `Rscript tests/check_mapping_filtering.R [脚本路径]`：用合成 reads 检查 `mapping_filtering.R`：缺 UMI 的片段被删除；没有剩余 read 时报错、`--allow_empty` 放行；reads 落在两个不相连基因上的 UMI 保留 read 多的基因、平局删除；重叠基因中不能覆盖片段全部 read 的转录本被删除；stderr 计数。
- `Rscript tests/check_gtf_processing.R [脚本路径]`：用合成注释检查 `gtf_processing.R` 两条链的 isoform 合并：3' 外显子剪接位点不同不合并、3' 端相差不超过 `de_threshold` 合并、只有每个外显子都一致的 isoform 才合并、同簇有更长 isoform 时较短的一致 isoform 仍合并（含单外显子和窗口截断的情形）；转录本名含 `_` 时仍合并、同一基因两组的拼接名相同（`{TV1_TV2, TV3}` 与 `{TV1, TV2_TV3}`）或在两个 3' 端簇的同一外显子处结束时不串组，日志组数与 `*_collapsed_isoforms.txt` 行数一致；组内部分成员无定量、全部无定量；整条染色体无定量时报错或显式放行。
- `NEXTFLOW=<nextflow> bash tests/check_bam_splitting.sh [仓库根目录]`：用合成的 CellRanger 输出经 Nextflow 运行 `read_10x`、`bam_splitting`、`bedfile_conversion`（驱动脚本 `tests/check_bam_splitting.nf`）：不重建索引、缺 `.bai` 报错、空染色体报错与放行、BAM 损坏 / tagger 中途崩溃 / tagger 丢记录 / bam2bed 失败或截断时报错、Drop-seq 每个样本只建一次索引、改 `src/` 脚本后 `-resume` 重算。PATH 中需要 samtools、bam2bed、gawk、python 和带 Seurat 的 Rscript。
- `python3 tests/check_src_version.py`：静态检查每个调用 `src/` 脚本的 process 都带有该脚本的版本令牌。
- `Rscript tests/check_merge_and_writecells.R`：检查 `merge_and_writecells.R`：正常合并（每个条形码一个 `.cell`、行数守恒）；没有 `*_frag.reads`、目录里已有 `.cell`、gawk 以非零状态退出（含只有其中一个文件失败）、`.cell` 总行数与输入不符、输入有无条形码的行时都报错退出。需要 gawk 和带 argparse、dplyr、data.table 的 Rscript。

## 内部引物（IP）参考：显式报错

**问题（上游即存在）：**上游 README 给出的人类 IP 参考是 `hg38_ipriming_sites.bed.tar.gz`（Zenodo 15717592），但没有说明要先解包；`ip_splitting` 直接对 `--ipdb` 执行 `gawk '$1==chr'`，`main.nf` 也不解压。传入 tar.gz 时每条染色体分片都是 0 字节，`ip_filtering.R` 的 `nrow(ipdb)==0` 分支随即放行全部 reads，退出码 0，IP 过滤被静默跳过。上游 issue #25 确认该 tar.gz 与 `*.polyA.track` 是同一份数据（作者表示留待 nf-core 版本处理）。该 tar.gz 只有一个成员 `refdata-gex-GRCh38-2020-A.polyA.track`（六列、制表符分隔、34,386,681 行，chr1–22/X/Y/M 均有位点，chrM 112 个），解包即为上游预期的输入。

**改动：**

- `main.nf`：启动前检查 `--ipdb`，在不存在、为空、gzip 压缩（含 tar.gz）、tar 归档，或首行不是 6 列制表符 `<chr> <start> <end> <name> <score> <+/->` 时直接报错，并提示解包命令。
- `ip_splitting`：输入为 gzip 时报错；分片为 0 行时报错，除非该染色体列在 `--ip_allow_empty_chr`（逗号分隔，默认空）中，放行时向 stderr 写 WARNING。分片命令本身（`gawk`）未改。
- `ip_filtering.R`：参考为 0 行时 `stop()`，只有带 `--allow_empty_ipdb`（由 `--ip_allow_empty_chr` 决定）才走原来的放行分支；参考非空时检查 start/end 为数值、strand 为 `+`/`-`。新增 `--stats_out`、`--label`，写一行统计：`label status threshold ip_sites ip_sites_mapped fragments_removed_plus fragments_removed_minus reads_in reads_out`，`status` 为 `filtered` 或 `skipped_empty_ipdb_allowed`。过滤逻辑未改。
- 坐标不做转换：与上游一致，IP 的 start 原样用于 `GRanges`（`mapping_filtering.R` 对 reads 的 start 做了 `+1`，IP 没有）。

**等效性：**2026-12-13 用 Ovary `ovary1` 的 chr21 mapping 结果和解包参考的 chr21 分片（471,942 个位点）分别运行改动前后的 `ip_filtering.R`：`chr21.readid`、`chr21_unique.reads`、`chr21_mapped.ipdb` 逐字节相同，`chr21_ipf.reads` 的 RDS `identical()` 为 TRUE。统计为 1,236 个位点映射到转录本，剔除 52,661 个负链片段，reads 由 115,843 降到 94,835；同一输入在旧的空分片下保留 115,843 条。

**正链 IP 剔除（已修正，2026-12-15）：**上游判断待删片段的两句 `mutate(check=ifelse(...))` 中，第二句（负链）在条件不成立时返回 `F`，覆盖了第一句（正链）的结果，因此只有负链转录本会剔除 IP 片段，正链从不剔除（上面 chr21 的 `fragments_removed_plus` 为 0）。两句都用基因组坐标（`fg.start`/`fg.end` 为片段在该转录本上 reads 的最小/最大基因组坐标），判断本身对称且正确，只是写法覆盖。现改为第二句不成立时保留 `check`，两条链都会剔除；统计文件按链分列。**此后结果与上游不再等效。**

## mapping_filtering.R：三处从不生效的过滤（已修正，2026-12-15）

- **(a) 缺 CB/UMI 的片段**：上游 `separate(frag.id, into=c("bc","umi"))` 后按 `is.na(frag.id)` 过滤，`frag.id` 永远非空，所以这一步从不删除任何片段。现按 `bc`/`umi` 为空或缺失删除，并在 stderr 打印删除数。本项目使用 `compound_cb_ub` 并以 `-D CB:` 过滤，缺 CB/UB 的 reads 在拆分时已被丢弃，预期删除数为 0。
- **(c) 片段读段覆盖**：注释写明「每个片段映射到的转录本必须覆盖该片段的全部 read」，上游却写成 `filter(nb.readIDs_tot != nb.readIDs_tot)`（自己与自己比较，恒为 FALSE），从不删除。现改为 `nb.readIDs_counted != nb.readIDs_tot`，并在 stderr 打印删除的「片段-转录本」对数。
- **(c) 的统计范围**：上游按 `frag.id`（CB::UMI）在整条染色体上统计 read 数。一个 UMI 的 reads 落在多个互不相连的基因上时（两个基因共享该片段的某条 read 才算相连），每个基因的转录本都覆盖不全，整个片段被删除。HRR568828 chr21 中这样的片段有 292 个，其中 GATD3/GATD3B 139 个、U2AF1 与其重复拷贝 45 个、SIK1/SIK1B 41 个。按 10 nt UMI 和每个细胞的分子数估算，GATD3 与 GATD3B 随机共用 UMI 的期望只有 0.0003 次，所以这些主要是同一个分子的 reads 被比对到两个旁系同源拷贝，真正的 UMI 碰撞（如 SOD1+TFF3）只有少数。现在先把共享 read 的基因连成一个位点，跨多个位点的片段只保留 read 最多的位点，平局时删除整个片段，再在位点内做 (c)。若改为每个基因各自统计，这些旁系同源分子会在两个基因各计一次。这条规则只是与 Cell Ranger 的「UMI 计给 read 最多的基因」思路相近，并不等同：这里按去重并经过 (a)、(b) 之后不同的 readID 投票，不看 MAPQ，且每条染色体分开处理，跨染色体的旁系同源仍会各计一次；Cell Ranger 按原始 read 计数，且只用 MAPQ 255 的 read（后一点依据对 Cell Ranger 的了解，未核对 10x 文档）。提交 `ae177eb` 的说明里写的「as Cell Ranger does」同样不准确，提交信息不再改动，以本段为准。
- **spliced/unspliced 一致性**：上游 `!(ftrs %in% trs.todel)` 中的 `trs.todel` 是数据框，只有恰好一行时才可能匹配，因此这一步从不删除。现改用其 `ftrs` 列，并在 stderr 打印删除数。修正 (c) 之后，这一步能删除的对已经被 (c) 或剪接检查删除，预期为 0（chr21 实测为 0），保留它是为了与注释一致。
- 实测（HRR568828 chr21，与 `87d793b` 对比，输入相同）：(c) 删除 266/88,472 对（`87d793b` 为 1,227/89,249）；跨位点片段 292 个，保留 175 个、平局删除 117 个；「片段-转录本」对由 78,984 增至 79,164，只增不减；readID 由 50,469 增至 52,786。**此后结果与上游不再等效。**
- `reads_mapping_and_filtering` 的命令行增加 `--label <sample>:<chr>`。这同时改变了该 process 的脚本文本，使 Nextflow `-resume` 不会复用修正前的缓存（当时只改 R 脚本内容不会改变任务哈希，现已由版本令牌解决，见「缓存」）。

## gtf_processing.R：isoform 合并（已修正，2026-12-15）

`collapseIsoforms` 把 3' 端窗口（`dt_threshold`，默认 600 nt）内外显子结构相同、3' 端相差不超过 `de_threshold`（默认 30 nt）的 isoform 合并，只保留 bulk TPM 最高的一个；被合并的 isoform 从注释中删除，其 reads 计给保留的 isoform。上游有四处问题：

- **正链遍历顺序**：外显子按 `unique(curr$exon_number)` 遍历，顺序随基因组坐标。负链从外显子 1（3' 端）开始，正链却从最 5' 的外显子开始，第一步就记录了合并组，之后外显子 1 不一致时的 `break` 已来不及。现用 `sort()`，两条链都从外显子 1 开始。
- **边界对齐被覆盖**：非首个外显子先在 `current.2` 中对齐窗口截断处的边界，下一句却从 `current` 重新分组，对齐结果被丢弃。现从 `current.2` 分组。
- **没有逐外显子的一致性**：每个外显子都对整个簇重新分组，只要簇内任意两个 isoform 在该外显子一致就继续，最后只按最 5' 的外显子记录合并组，所以中间外显子不同（另一个剪接位点或另一个外显子）的 isoform 也会被合并。现用 `key` 记录每个 isoform 到目前为止所在的组，只有之前每个外显子都同组的 isoform 才继续比较。只修正第二点而不修正这一点时，新增的 28 个合并组全部属于这种结构不同的合并。
- **较短 isoform 的合并组不被记录**：上游只在簇内外显子最多的 isoform 的最后一个外显子处记录合并组，窗口内外显子较少、彼此完全一致的 isoform 只要同簇还有更长的 isoform 就永远不会合并（例如 chr1 的 TNFRSF4-203/209，同簇的 TNFRSF4-208 在窗口内有 5 个外显子；codex 预检发现）。现在每组在其成员共同的最后一个外显子处记录。成员最后一个外显子的 5' 边界不要求一致，与上游对簇内最后一个外显子的处理相同（窗口截断处或转录起点）。窗口截断处的边界对齐只在本外显子结束的 isoform 之间进行，否则被截断的外显子会被拉到继续延伸的 isoform 的边界，与本来一致的同伴分开；组标识改用每一步的分组编号，不再用 `_` 连接的转录本名（名字本身可能含 `_`；函数返回之后的部分见下面「组标识」）。这两点来自第二次 codex 预检，在本注释上结果与只修正前四处时相同。
- 实测（11-26 运行的 `merge_quants.txt` 与 25 条染色体的注释；「不一致」指窗口内除外显子 1 的 3' 端和各 isoform 最后一个外显子的 5' 端外，有外显子边界不同）：

  | 版本 | 正链合并组（不一致） | 负链合并组（不一致） | 被合并的 isoform |
  |---|---|---|---|
  | 上游 | 9,662（1,102） | 8,364（450） | 60,622 |
  | 只修正遍历顺序 | 9,117（557） | 8,364（450） | 59,501 |
  | 前三处 | 8,822（0） | 8,118（0） | 57,668 |
  | 四处（本版本） | 10,118（0） | 9,278（0） | 67,725 |

  前三处删掉的正是 1,007 个不一致组；第四处新增的组都是窗口内结构一致、上游因同簇有更长 isoform 而漏掉的。**此后结果与上游不再等效。**
- `isoform_selection_weighting` 的命令行增加 `--label <chr>`（stderr 打印合并组数），同时使 `-resume` 不复用修正前的缓存。

### 组标识：不再反解析 `_`（已修正，2026-12-23）

**问题：**`5a028fa` 只把 `collapseIsoforms` 内部传递的 `key` 换成了分组编号，函数仍只返回 `_` 连接的成员名（上游写法），主程序再按 `_` 拆回成员、按连接串分组。转录本名含 `_`（RefSeq `NM_…`、StringTie `MSTRG_…` 等）时拆出的片段对不上，合并静默丢失；同一基因的 `{A_B, C}` 与 `{A, B_C}` 连接后相同，成员会被并错组。

**改动（只有 `src/gtf_processing.R`）：**

- `collapseIsoforms` 返回成员级长表，每个成员一行：`group_id`、`transcript_name`、`collapsed`。`group_id` 为 `<3' 端簇>:<外显子>:<分组编号>`，在同一基因内唯一；必须带簇序号，因为不同簇在同一外显子处的分组编号会重复。
- 按 `(gene_name, transcript_name)` 直接 `left_join`（`relationship = "many-to-one"`，一个转录本出现在两组时报错退出）；选代表转录本和重算 `endR` 按 `(gene_name, group_id)` 分组，未合并的转录本各自成组（`none:<转录本名>`）。
- `collapsed` 仍是 `_` 连接的成员名，只用于展示和落盘，不再拆分，也不作分组依据。`<chr>_collapsed_isoforms.txt` 仍是无表头的两列（`gene_name`、`collapsed`），每组一行，连接名相同的两组是两行；`<chr>.exons` 的列不变。stderr 的组数按不重复的 `(gene_name, group_id)` 统计。
- 删除窗口截断处的单独对齐（`endR==distance_transcriptome-1` 的四处）及随之无用的参数 `distance_transcriptome`：窗口过滤只保留 `startR < dt_threshold` 的外显子，被截断的外显子必是该转录本在窗口内的最后一个，已由「在本外显子结束的 isoform 之间对齐」覆盖。删除前后分别做了下面的等效性比较。
- 组内 bulk TPM 并列最高时保留所有并列者，与上游相同，这次有意不改，已在代码中注明。HRR568828–HRR568835 联合运行（v44）的 19,393 个合并组中有 547 组并列，因此多保留 1,011 个转录本。

**测试：**`tests/check_gtf_processing.R` 新增 GT、GU（名字含 `_`，两条链）、GV（连接名相同的两组）和 GW（两个 3' 端簇在同一外显子处结束）。在 `5a028fa` 上 GT、GU、GV 相关的检查失败，GW 通过；GW 和 GV 用来防止 `group_id` 漏掉簇序号。

**等效性：**2026-12-23 用 `5a028fa` 运行（2026-12-16，8 个文库联合）的 25 个 `isoform_selection_weighting` 任务的输入（GENCODE v44 各染色体注释和 `merge_quants.txt`，参数 600 / 30）重跑本版本，与任务输出逐个比较：`<chr>.exons`、`<chr>.exons_unique`、`<chr>_collapsed_isoforms.txt` 在 25 条染色体上全部逐字节相同（19,393 个合并组）。

**缓存：**该提交（`0fc9f76`）只改 `src/gtf_processing.R`，单独使用时不会使 Nextflow 任务哈希失效；之后加入的版本令牌（见「缓存」）已解决这一点。

### 组内部分成员无 bulk 定量（已修正，2026-12-23）

**问题（上游即存在）：**选代表时用 `max(bulk_TPMperc)`。组内只要有一个成员不在 `merge_quants.txt` 中，最大值就是 `NA`，`filter(bulk_TPMperc == check)` 把整组删掉，已定量的成员也一起消失。例如 CCDC8 的 201 与 202 坐标相同，只有 202 有定量，结果整个基因不在 chr19 的 `.exons` 里。

**改动（`src/gtf_processing.R`）：**代表只在已定量的成员中选（`na.rm = TRUE`）；代表的 3' 端仍取全组（含无定量成员）最远的位置，与原来的规则相同。所有成员都没有定量的组仍整组丢弃，并在 stderr 打印被丢弃的组数和涉及的基因数。TPM 并列的处理不变。

**实测：**用上面同一批 25 个任务的输入，与 `0fc9f76` 的输出比较：19,393 个合并组中有 166 组含无定量成员，其中 150 组有已定量成员、16 组（16 个基因）全部没有。新输出恰好多出这 150 组的 155 个代表转录本（TPM 并列的组保留多个，共 307 行外显子），与由 `merge_quants.txt` 单独推算的预期集合逐个相同；原有各行一行未少、顺序未变，16 组仍被丢弃，`<chr>_collapsed_isoforms.txt` 逐字节相同。14 个基因重新出现在 `.exons` 中：ADO、AMY1B、CCDC8、ELOA3CP、ENSG00000287725、H1-10、HES3、LZTS3、OPRL1、OR51F2、SSX4B、TNKS2、TP53TG3F、UFSP1；另有 10 个基因因找回第二个 isoform 而不再列入 `.exons_unique`。**此后结果与 `0fc9f76` 不再相同。**

## 空染色体：显式报错（2026-12-23）

**问题（上游即存在）：**`bam_splitting` 和 `isoform_selection_weighting` 的输出是 `optional`，某条染色体没有 read 或没有任何已定量的转录本时只打印一句话，任务成功，该染色体（条形码后缀不匹配时是整个样本）从后续结果中消失。`mapping_filtering.R` 和 `ip_filtering.R` 没有剩余 read 时也会写出空表继续。

**改动：**以下情况默认报错退出，信息中给出样本、染色体和文件：

- `bam_splitting`：按条形码过滤和去重后没有 read（包括 BAM 中没有这条染色体；samtools 1.20 对此只警告并返回 0）；
- `isoform_selection_weighting`：该染色体的转录本都没有 bulk 定量；
- `reads_mapping_and_filtering`：过滤后没有 read；`ip_filtering`：过滤前或过滤后没有 read。

确实允许为空时，用 `--allow_empty_chr`（逗号分隔的染色体名，默认空）列出，例如 `--allow_empty_chr chrY`；放行时向 stderr 写 WARNING。它对所有样本生效，与只管 IP 参考的 `--ip_allow_empty_chr` 相互独立。11-26 的运行中 8 个文库的 25 条染色体都有 read，最少的 chrY 也有结果，所以该数据不需要这个参数。

## bam_splitting：使用 CellRanger 的索引（2026-12-23）

上游的每个 `bam_splitting` 任务都先对整份 BAM 执行 `samtools index`（8 个文库 × 25 条染色体 = 200 次，每次读完 40–65 GB），而 CellRanger 的 `.bai` 已经传到该 process 却没有使用。现在 `.bam` 和 `.bai` 都作为 `path` 输入，以符号链接放入任务目录的 `input_bam/`，用 `samtools view -X <bam> <bai> <chr>` 读取。`read_10x` 检查 CellRanger 目录中的两个文件，缺失或为空时报错，不会改为自己建索引。

Drop-seq 的 samplesheet 不提供索引，改由新的 process `dropseq_bam_index` 每个样本建一次。

**等效性：**区域查询的结果与使用哪份索引无关。用 HRR568828 的 CellRanger BAM（39.9 GB）和自带 `.bai` 执行新命令（`compound_cb_ub`），chrY 得到 7,448 条，`samtools view` 的 md5 与旧命令发布的 `chrY.bam` 相同；读取该染色体并排序用时 0.7 秒。

## 管道错误不再被忽略（2026-12-23）

Nextflow 以 `bash -ue` 运行任务，没有 `pipefail`，管道前段失败时后段会正常收尾，写出合法但被截断的文件，任务显示成功。

- `bam_splitting`（两个 Drop-seq 分支和 Chromium 分支）、`bedfile_conversion`：加 `set -o pipefail`。空 BAM 的判断由 `samtools view | head -1` 改为 `samtools view -c`，因为前者在 `pipefail` 下会因 SIGPIPE 失败。
- tagger（`compound_cb_ub`）：要求「写入标签数 + 跳过数 = 输入 BAM 记录数」且「写入标签数 = 输出 BAM 记录数」，否则报错。
- `bedfile_conversion`：`bam2bed` 内部读取 BAM 失败时仍返回 0（实测截断或损坏的 BAM 只输出 2,735/4,000 条且退出码为 0），`pipefail` 对它无效。`bam2bed --do-not-sort` 保持 read 顺序，因此另外检查 BED 的最后一条 read 就是 BAM 的最后一条。
- 没有改的管道：`ip_splitting` 中判断 gzip 的 `head -c 2 | od | tr`，它只读两个字节，读取失败时随后的 `gawk` 会对同一文件报错。其余 process 没有管道。没有全局设置 `process.shell`，以免影响未检查的脚本。

## cells_splitting：gawk 失败不再被忽略（2026-12-24）

`merge_and_writecells.R` 用 `gawk '{print >> $1".cell"}'` 把各染色体的 `*_frag.reads` 按条形码拆成 `<条形码>.cell`，原来对每次 `system()` 的返回值不做任何检查。写盘失败（磁盘满、gawk 被杀、PATH 中没有 gawk）时任务仍然成功，后面的 `em_algorithm` 只处理已经存在的 `.cell`，缺的细胞悄悄少了。实测原脚本在 gawk 返回 3 时退出码为 0。

现在以下情况都报错退出：没有 `*_frag.reads` 输入；目录里已有 `.cell`（合并是追加写，旧文件会让行重复）；任一次 gawk 的退出状态不为 0（报错信息列出失败的文件）；输入里有第一列为空的行（会写进隐藏文件 `.cell`，Nextflow 的输出模式 `*.cell` 收不到它）；`.cell` 文件的总行数与输入的总行数不一致。脚本先 `setwd` 到传入的目录，因为 gawk 写进当前目录；Nextflow 传入的就是 `.`，行为不变。

## 缓存：src/ 脚本的版本令牌（2026-12-23）

**问题：**Nextflow 的任务哈希不包含 `${baseDir}/src/*.R` 的内容，只改脚本时 `-resume` 会静默复用旧结果。

**实测（Nextflow 25.04.7，`-dump-hashes`，两次运行之间把脚本内容由 v1 改为 v2）：**

| 写法 | 改脚本后 |
|---|---|
| `bin/x.R`，按名字调用 | 哈希改变，重算 |
| `Rscript ${projectDir}/bin/x.R` | 哈希不变，复用旧结果 |
| `Rscript ${projectDir}/src/x.R`（原写法） | 哈希不变，复用旧结果 |
| 脚本文本中直接写 `${src_version(['x.R'])}` | 哈希不变，复用旧结果 |
| `script:` 内 `def v = src_version(...)`，文本中写 `${v}` | 哈希不变，复用旧结果 |
| 模块级变量 `SRC_X = src_version(['x.R'])`，文本中写 `${SRC_X}` | 哈希改变，重算 |
| `ext src: { src_version(['x.R']) }`，文本中写 `${task.ext.src}` | 哈希改变，重算 |
| 作为 `val` 输入 | 哈希改变，重算 |

原因：参与哈希的是 `script:` 块**未展开的源码**，加上其中引用的全局变量（以及 `task.ext.*`、`params.*`）的值；函数调用的返回值和局部变量不参与。

**做法：**`workflows/fork_helpers.nf` 的 `src_version()` 返回 `<脚本>=<md5>`，各 `.nf` 文件把它赋给不带 `def` 的模块级变量 `SRC_*`，process 脚本以注释行 `#src: ${SRC_*}` 引用。没有选 `bin/`：需要移动全部脚本并改变调用方式，而且按路径调用时无效。新增调用 `src/` 脚本的 process 时必须照此引用，`tests/check_src_version.py` 会检查。`scalpel_library.R` 由 `analysis_samples.R` 加载，两者在同一个令牌里。

同理，函数内部读取的 `params` 不进入哈希，所以 `--ip_allow_empty_chr` 和 `--allow_empty_chr` 改为在 `script:` 块里作为实参传给 `chr_listed()`，修改这两个参数后相关任务会重算。

本批修改使调用 `src/` 脚本的任务以及 `bam_splitting`、`bedfile_conversion` 的哈希一次性全部改变，这些任务需要重跑。

## bam_splitting 不做 MAPQ 过滤：依据与影响

`bam_splitting` 的 `samtools view` 没有 `-q 255`，与上游相同。Cell Ranger（STAR）给唯一比对的 read 标 MAPQ 255；多重比对的 read 只保留主比对，MAPQ 较低。这些 read 会进入去重、mapping、IP 过滤和 EM 定量。HRR568828 chr21 带 `CB` 的 3,221,410 条 read 中，MAPQ < 255 的有 229,945 条（7.1%），没有次要比对（只统计了一个文库的一条染色体）。

**决定（2026-12-23）：不加过滤。**依据：

- 这是上游的设计，不是程序错误；
- 与 scAPAtrap 的口径一致：其 `findUniqueMap` 只用 `-F 256` 去掉次要比对，也没有 `-q 255`；只在 SCALPEL 一侧过滤会拉大两个工具在旁系同源基因上的差异；
- 最终矩阵是 `tr_prob` × Cell Ranger 的基因 UMI 数，基因总量由 Cell Ranger 的计数决定，低 MAPQ 的 read 只影响基因内各 isoform 的比例；
- 跨位点的片段（chr21 有 292 个，其中 225 个落在近乎相同的基因拷贝上）已由多数位点规则处理。

**影响与未核实之处：**旁系同源或重复基因的 isoform 比例可能受多重比对 read 影响，解释这类基因时需注意。这 7.1% 中有多少通过后续过滤进入定量，以及 292 个跨位点片段自身的 MAPQ 分布，都没有核实。

## dedup_mode

- `upstream`：与上游相同的去重命令 `samtools markdup -r --barcode-tag CB --barcode-tag UB`。上游重复写了 `--barcode-tag`，实际只有 UB 生效，这里保留不改。
- `compound_cb_ub`：先用 `src/combined_cell_umi_tag.py` 写入 `XU=CB_UB`，再 `markdup --barcode-tag XU`，最后用 `-x XU` 删除临时标签，使不同细胞中相同 UB 不会被互相当作重复。缺少 CB 或 UB 的 reads 会被丢弃并计数。
- 没有默认值：未传或取值非法会直接报错。
- 只改了 Chromium 分支，Drop-seq 分支仍是上游写法（同样重复设置 `--barcode-tag`）。
- 2026-11-25 用 samtools 1.20 对比 HRR568828 的 chr21（464,015 条）和 chrM（6,073,212 条）：上游命令与 `upstream` 模式（`-@ 4`、`-@ 1` 各一次，再重跑一次）的 `samtools view` md5 和去掉 `@PG` 的 header md5 均相同，线程数 4 与 1 生成的 `.bai` 逐字节一致。`upstream` 与上游在 BAM 级逐条一致，线程参数不改变 `markdup` 保留的 reads。
- `compound_cb_ub` 与 `upstream` 有意不同：chr21 保留 463,777 条（`upstream` 为 464,015 条），chrM 保留 6,097,122 条（`upstream` 为 6,073,212 条）。

## 保持与上游一致的部分

Chromium 分支始终使用 `-D CB:${bc_path}` 过滤细胞。未传 `--barcodes` 时，`bc_path` 是 cellranger 的 filtered barcodes。fork 历史里曾有一次提交（`ec87a64`）在未传 `--barcodes` 时去掉该过滤，现已改回上游行为。

## 稀疏 DGE

- 原因：`merge_DGE_PRED.R` 用 `pivot_wider` 生成稠密表，当细胞数乘特征数超过 R 的整数上限时会溢出。
- `<sample>_APADGE.txt` 改为 **MatrixMarket 稀疏矩阵**（文件名未改，但内容不再是制表符表格），并新增三个输出：
  - `<sample>_APADGE_features.txt`：行名（`gene***transcript`）
  - `<sample>_APADGE_barcodes.txt`：列名
  - `<sample>_APADGE_discarded.tsv`：被 EM 丢弃的记录（`bc`、`gene_name`、`transcript_name`、`gene_count`），发布在 `<outputDir>/dge_discarded/` 下
- EM 丢弃的位置与上游不逐位等效：上游记为 `NA`（Seurat 计数矩阵中也是 `NA`），fork 记 0 并写入 `_discarded.tsv`。MatrixMarket 无法表示 `NA`，`Matrix::writeMM` 会将其写成 `1e308`；这是 fork 第一版稀疏化的缺陷，已在 `c230cad` 修复。`tr_prob * counts` 出现非有限值则报错退出。
- 与上游对比：2026-11-25 用 HRR568828、HRR568829 的同一份 `*.counts.txt` 与 `*_isoforms_quantified.txt` 分别运行上游稠密脚本和 fork 稀疏脚本，Seurat 计数矩阵维度（100018×1799、124814×2667）、行名列名及其顺序完全相同，稀疏结构相同，数值最大相对差为 2.2e-16。上游分别有 10 个、3 个 `NA`，位置与 `_discarded.tsv` 的 10 条、3 条逐一对应（原始 DGE 计数合计 5、4），fork 记 0。
- 影响：上游 `src/scalpel_library.R` 的 `Extract_aggTab` 先 `AggregateExpression` 再 `replace_na(., 0)`，一个 `NA` 细胞会让该文库该转录本的合计变 `NA` 再变 0，等于把整库计数清零；fork 记 0 不会。另外，下游若按上游方式保留 `NA`，Seurat 的 `CreateSeuratObject(min.features=…)` 会把含 `NA` 的细胞整个丢弃。
- `APAtoseurat.R` 直接读稀疏矩阵构建 Seurat 对象。
- 下游若按制表符表格读取 `_APADGE.txt` 会出错，需要改读 MatrixMarket。

## 资源与运行时限

`nextflow.config` 的资源段与上游 `3c31ffc` 相同：`params.cpus = 16`、`params.memory = 40.GB`，`big_rec` 3 核 / 4 h，`small_rec` 2 核 / 4 h、`maxRetries = 3`、退出码 137 时重试。`912dc57`（2026-02，本 fork 使用者的机器设置，不是上游作者的）曾改为 40 核、350 GB、`big_rec` 占满全部核、`small_rec` 40 核、2000 h、`maxRetries = 1`，2026-12-23 已还原；`errorStrategy` 两边相同，未被它改动。

上游的值对本项目的数据偏小（尤其是 4 h 时限），机器相关的设置应通过 `-c <file>` 给出；覆盖文件没有设置的项取 `nextflow.config` 的值，因此重试策略也应写在覆盖文件里。

## 在 scAPA_Agent 中的用法

scAPA_Agent 的 `modules/05_scalpel/05_1_SCALPEL_nextflow.sh` 以 `tools/SCALPEL/main.nf` 运行本仓库，用 `--dedup_mode` 传入去重模式，用 `-c config/05_scalpel/scalpel_resources.config` 覆盖资源。多文库联合运行（一张 samplesheet、单次 Nextflow 任务）在 Agent 一侧实现，不在本仓库。

使用本版本后，Agent 的 `SCALPEL_IPDB_FILE` 必须指向解包后的纯文本 track；仍指向 `hg38_ipriming_sites.bed.tar.gz` 时，`main.nf` 会在启动阶段报错退出。

scAPA_Agent 的 `make test` 不再包含这两个测试，需要时在 `tools/SCALPEL` 下按上面的命令运行。

### 关于 DIU_table.csv

scAPA_Agent 运行不传 `--clusters`，`differential_isoform_usage` 因此令 `Clusters = orig.ident`，以每个文库为一组，合并文库内所有细胞后做卡方检验，输出 `DIU_table.csv` 和 `iDGE_seurat.RDS`。这是文库之间的探索性输出，没有样本层面的重复，p 值受细胞数影响，不用于病例对照结论；即使传入分组文件，仍是合并细胞后的检验。

scAPA_Agent 的正式样本层面分析在其 `05_3`：按（细胞类型 × 样本）做 pseudobulk，按供体配对，对供体做符号翻转置换检验；3 对样本只有 8 种符号翻转，p 值下限为 0.25，因此是描述性分析（候选基因由 TVD、dIR 效应量阈值定义）。
