#!/bin/bash
#SBATCH --job-name=RiboSimORF_Package
#SBATCH --partition=56c503g
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --account=Zhangqunjie_lab
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err

set -euo pipefail

source "${CONDA_SH:-$HOME/.miniconda/etc/profile.d/conda.sh}"
conda activate ribosimorf

PKG="${RIBOSIMORF_ROOT:-$(cd "$(dirname "$0")/.." && pwd)}"
export PYTHONPATH="$PKG/src"

# 统一入口：自动生成100条ORF测试数据
python -m ribosimorf.cli simulate \
  --smoke-test \
  --outdir "$PKG/dev_smoke_seed1"

# 检查三个主要输出
OUT="$PKG/dev_smoke_seed1"

test -s "$OUT/01_simulated.fastq.gz"
test -s "$OUT/02_ground_truth.tsv"
test -s "$OUT/03_simulation_report.html"

echo "===== SIMULATION RESULTS ====="
ls -lh "$OUT"

echo "===== QC SUMMARY ====="
python - "$OUT" <<'PY'
import json
import sys
from pathlib import Path

out = Path(sys.argv[1])
qc = json.loads((out / "internal/qc_metrics.json").read_text())

assert qc["selected_orfs"] == 100

print("ORFs:", qc["selected_orfs"])
print("Active:", qc["active_orfs"])
print("Inactive:", qc["selected_orfs"] - qc["active_orfs"])
print("Reads:", sum(qc["counts"].values()))
print("Read counts:", qc["counts"])
print("PACKAGE SMOKE TEST: PASS")
PY
