# RiboSimORF v0.1.0rc1 — User guide

**Status: internal release candidate.** A 10,000-ORF regression reproduced the original FASTQ, Ground Truth and QC metrics byte-for-byte; a separately installed Wheel passed a 100-ORF end-to-end test. **Public redistribution rights for the bundled catalog have not been established.** Only human GRCh38 / GENCODE v35 is supported; mouse is not implemented.

RiboSimORF samples a fixed catalog of 54,856 human ORFs (47,592 canonical, 7,264 noncanonical), generates simulated Ribo-seq reads, and exports FASTQ, simulation-assigned ORF states and QC. It does **not** perform alignment, P-site calibration or ORF calling.

## Install from a local Wheel

```bash
conda create -y -n ribosimorf-use python=3.10 numpy=1.26 pyyaml=6 pip
conda activate ribosimorf-use
python -m pip install --no-deps /path/to/ribosimorf-0.1.0rc1-py3-none-any.whl
python -m pip check
ribosimorf validate
```

Use Conda's prebuilt NumPy for older HPC systems. This package has **not** been published on PyPI.

## Quick start

```bash
ribosimorf validate
ribosimorf simulate --smoke-test --outdir smoke_001
ribosimorf simulate --outdir full_001
ribosimorf simulate --config my_config.yaml --outdir trial_001
```

The `--smoke-test` option samples up to 100 ORFs and **does not resolve overlapping truth states**. Full runs perform an internal smoke check, stratified sampling, same-strand mixed-state exonic-overlap resolution, and read generation. Existing nonempty output directories are rejected.

Copy the packaged example YAML for editing:

```bash
python -c "from importlib import resources; from pathlib import Path; p=resources.files('ribosimorf').joinpath('config/simulation.example.yaml'); Path('my_config.yaml').write_text(p.read_text(encoding='utf-8'),encoding='utf-8')"
```

Main outputs: `01_simulated.fastq.gz` (reads), `02_ground_truth.tsv` (activity states assigned **by the simulator** to selected ORFs), `03_simulation_report.html` (QC), and `internal/` (read origins, pause sites, configuration and full-run overlap evidence).

**Unselected ORFs are not automatically inactive.** The overlap resolution does not eliminate same-label overlaps, antisense overlaps, ambiguous mapping or background signal. Simulated truth is not experimental translation evidence, and downstream mapper/caller recovery is not guaranteed.

Please complete the data-source attribution and redistribution-rights assessment in `docs/DATA_PROVENANCE_TEMPLATE.md` before public release.
