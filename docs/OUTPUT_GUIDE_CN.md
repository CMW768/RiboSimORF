# 输出文件说明及评估注意事项

- `01_simulated.fastq.gz`：gzip压缩FASTQ，每条read四行；其质量字符串统一为Phred 40字符`I`，替换错误由配置控制。
- `02_ground_truth.tsv`：抽样ORF级真值，关键字段包括`orf_id`、`orf_type`、`chrom`、`strand`、`blocks_1based_closed`、`truth_state`、`coverage_group`、`simulated_reads`、`frame0_reads`、`frame1_reads`、`frame2_reads`。`truth_state`仅为模拟定义的真值。
- `03_simulation_report.html`：输入目标与实际观测模拟信号的QC报告，包含长度、周期性、pause、coverage、jitter、reads和限制说明。
- `internal/qc_metrics.json`：可编程读取的模拟统计。
- `internal/read_origin.tsv.gz`：每条read的源ORF、状态、P-site及偏移等**模拟出处**，不是STAR或其他mapper的结果。
- `internal/pause_sites.tsv.gz`：模拟pause codon及对应坐标。
- `internal/simulation_config_used.yaml`：本次实际使用的配置。
- 正式模式另留存所抽取ORF之间的重叠选择及标签修复证据，smoke-test不进行此步骤。

用于下游ORF识别算法评估时，首先限定**被抽样ORF集合**；未被抽取的ORF没有二分类真值。模拟frame0占比不代表比对后必然得到相同frame0；外显子连接、偏移估计、反义链、多重比对及背景都会产生变化。
