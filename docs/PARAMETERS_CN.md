# YAML参数参考

| YAML字段 | 作用 / 约束 |
| --- | --- |
| `species` | 本版只能使用`human`（GRCh38 / GENCODE v35） |
| `seed` | 随机种子，用于复现实验 |
| `total_orfs` | 抽样ORF总数，必须与`orf_counts`所有类别的和相等 |
| `orf_counts` | 8类ORF的抽样数量，不得超过当前候选库各类可用数 |
| `active_fraction` | 模拟活跃ORF比例；正式模式通过标签互换维持总量并消除同链混合状态冲突 |
| `coverage.active.high/medium/low` | 三档活跃信号预期RPF/codon强度 |
| `coverage.active_proportions` | 活跃ORF强度三档分配概率，合计约为1 |
| `coverage.inactive` | 非活跃ORF的基础RPF/codon强度，可能不为0 |
| `periodicity.active` | 活跃reads frame0/1/2概率，三者合计约为1 |
| `periodicity.inactive` | 非活跃reads frame0/1/2概率，三者合计约为1 |
| `pause.enabled` | 是否启用pause机制 |
| `pause.fraction` | 可用codon中pause位点的比例 |
| `pause.enrichment` | pause位点相对抽样权重，须不小于1；实测并非逐ORF精确一致 |
| `pause.apply_to` | `active`、`all`、`none` |
| `dropout_fraction` | 从可用P-site位点排除的codon比例，不意味着跨越该区间的reads完全消失 |
| `background_fraction` | 模拟背景reads比例 |
| `read_lengths` | RPF长度候选列表，整数18–45nt；列表中均匀抽样 |
| `psite_jitter` | 对P-site位置的[-1,0,+1]偏移概率 |
| `sequencing_error_rate` | 单碱基替换率，0≤x<1 |
| `output_format` | 必须为`fastq` |
| `generate_truth`, `generate_qc_report` | 均必须为`true` |

内嵌可用ORF数量：`canonical_CDS=47592; uORF=3083; uoORF=688; intORF=720; dORF=504; doORF=61; lncRNA=1917; processed_transcript=291`。这不是默认抽样量；修改YAML后必须先运行`validate`。
