# RiboSimORF v0.1.0rc1 — 中文使用说明

**状态：内部候选发布版。** 本软件已通过10,000条ORF逐字节回归和独立Wheel 100条ORF端到端测试；**尚未完成内嵌参考数据的公开再分发许可审查。** 当前只支持人类GRCh38 / GENCODE v35，不支持mouse。

## 功能与输出

软件从固定人类候选库（54,856 ORFs；47,592 canonical、7,264 noncanonical）中按YAML配置抽样，模拟Ribo-seq reads，输出`01_simulated.fastq.gz`（序列reads）、`02_ground_truth.tsv`（**模拟器设定的**ORF级active/inactive标签）、`03_simulation_report.html`（QC报告）。`internal/`保存逐read来源、pause位点、配置和正式模式的重叠标签修复证据。软件不进行基因组比对、P-site校正或ORF调用。

## 安装（Linux、Conda、Python 3.10验证）

```bash
conda create -y -n ribosimorf-use python=3.10 numpy=1.26 pyyaml=6 pip
conda activate ribosimorf-use
python -m pip install --no-deps /path/to/ribosimorf-0.1.0rc1-py3-none-any.whl
python -m pip check
ribosimorf --help
ribosimorf validate
```

以上安装的是**本地Wheel**，并非PyPI在线软件。旧HPC编译器可能无法编译较新NumPy；通过Conda安装预编译NumPy更稳妥。若安装后找不到`ribosimorf`命令，检查Conda环境与`PYTHONPATH`，必要时在正确环境中`pip install --force-reinstall --no-deps`。

## 使用

```bash
ribosimorf validate
ribosimorf simulate --smoke-test --outdir smoke_001
ribosimorf simulate --outdir full_001
ribosimorf validate --config my_config.yaml
ribosimorf simulate --config my_config.yaml --outdir trial_001
```

`--smoke-test`最多抽取100条ORF，**不执行重叠标签修复**；正式模式自动执行验证抽样、完整抽样、同链外显子重叠标签修复和reads生成。输出目录不得已包含其他文件。

复制内嵌配置模板的命令：

```bash
python -c "from importlib import resources; from pathlib import Path; p=resources.files('ribosimorf').joinpath('config/simulation.example.yaml'); Path('my_config.yaml').write_text(p.read_text(encoding='utf-8'),encoding='utf-8')"
```

编辑`my_config.yaml`后先运行`ribosimorf validate --config my_config.yaml`。参数含义详见`docs/PARAMETERS_CN.md`。

## 解读注意事项

- Ground Truth只给**本轮抽中的ORF**赋予模拟真值，未抽中的候选不能直接作为inactive。
- 正式模式消除所选同链外显子重叠ORF之间的active/inactive混合标签，但不能排除同状态重叠、反义链重叠、多重比对和背景reads的混淆。
- 设定的frame比例、pause富集及覆盖度是模拟目标；下游比对/P-site处理后不必逐项完全相同。
- 本版固定候选库不是完整参考基因组；如使用自己的`--catalog`，需要与GRCh38/GENCODE v35及候选库字段格式保持一致。
- 在许可证和数据来源核实之前，保持**实验室内部测试用途**；不要把当前包含第三方整理数据的Wheel公开发布。
