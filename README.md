# RiboSimORF (0.1.0rc1) — human GRCh38 edition

RiboSimORF generates simulated Ribo-seq **FASTQ**, per-ORF **Ground Truth**, and a simulation **QC HTML** report from a fixed reference ORF candidate catalog. It **does not** prescribe or run downstream mapping, P-site calibration, or ORF callers.

## Status and supported data

- Human GRCh38 / GENCODE v35, supplied with a fixed human catalog (47,592 canonical + 7,264 noncanonical ORFs).
- Mouse **not implemented in this release**.
- This is a **release candidate for private lab validation**, not yet a publicly licensed distribution. Review provenance, licenses, and permission to redistribute the literature-derived catalog before publication.
- The original, regression-tested simulation equations are kept unchanged as packaged legacy components.

## Prepare source checkout once (maintainer)

In the project directory that already contains `legacy/`, `config/`, `reference/human/`, and `src/ribosimorf/`:

```bash
bash scripts/prepare_package_data.sh
python -m pip install -e .
```

## Use

```bash
ribosimorf validate
ribosimorf validate --config my_config.yaml
ribosimorf simulate --smoke-test --outdir smoke_test
ribosimorf simulate --config my_config.yaml --outdir simulation_001
```

`ribosimorf` is installed as a command and can be executed from any directory. The example YAML and human ORF catalog ship with the installed package. `--catalog PATH` can override the human candidate catalog with an appropriate compatible catalog; source reference must remain GRCh38 / GENCODE v35 for this version. See `ribosimorf simulate --help`.

The output directory must not contain existing files. The full simulation automatically performs a 100-ORF internal consistency test, selects the full ORF cohort, resolves selected same-strand active/inactive overlaps conservatively, and generates reads. The `--smoke-test` option generates up to 100 ORFs and **does not apply** overlap-label resolution.

Main outputs:
- `01_simulated.fastq.gz` — sequence-level simulated reads.
- `02_ground_truth.tsv` — sampled ORFs, locations, activity labels and summary fields.
- `03_simulation_report.html` — parameter and generated-signal QC.

Advanced provenance (`internal/`) includes read-level truth, pause sites, label resolution and the exact config used. Treat unsampled ORFs as *unlabeled*, **not automatically inactive**. Note that same-label overlaps, antisense overlaps, and multi-mapping can complicate downstream calls.

The embedded fixed catalog is not a full reference genome and the installed package does not include STAR or other aligners.
