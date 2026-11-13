RiboSimORF phase 2: orchestration CLI draft

This package only adds source code in src/ribosimorf/. It does not overwrite legacy sources, catalogs, or previous simulations.

Prerequisites: Python>=3.9, PyYAML, NumPy; existing legacy/ scripts and reference/human/human_orf_catalog.tsv.gz.

In the package root (ORF1009/package_dev/RiboSimORF):
  export PYTHONPATH="$PWD/src"
  python -m ribosimorf.cli validate
  python -m ribosimorf.cli simulate --smoke-test --outdir "$PWD/dev_smoke_seed1"

After validation, full flow, in a Slurm batch job using enough resources:
  python -m ribosimorf.cli simulate --config config/simulation.example.yaml --outdir /new/result/folder

This is an integration bridge for regression testing, not a pip-installable public release yet.
It reuses original 14/15/16 legacy scripts without modifying model equations.
