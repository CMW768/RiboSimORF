#!/bin/bash
#SBATCH --job-name=RiboSimORF_Regression
#SBATCH --partition=56c503g
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --account=Zhangqunjie_lab
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err

set -euo pipefail

source "${CONDA_SH:-$HOME/.miniconda/etc/profile.d/conda.sh}"
conda activate ribosimorf

PKG="${RIBOSIMORF_ROOT:-$(cd "$(dirname "$0")/.." && pwd)}"
OLD="${RIBOSIMORF_BASELINE:?Set RIBOSIMORF_BASELINE to the baseline result directory}"
NEW="${RIBOSIMORF_REGRESSION_OUT:-$PKG/dev_full_seed1}"

export PYTHONPATH="$PKG/src"

# 防止覆盖之前的测试数据
if [ -e "$NEW" ]; then
    echo "ERROR: New result directory already exists"
    exit 1
fi

echo "===== 1. Full simulation ====="

python -u -m ribosimorf.cli simulate \
    --config "$PKG/config/simulation.example.yaml" \
    --outdir "$NEW"

echo "===== 2. Check outputs ====="

test -s "$NEW/01_simulated.fastq.gz"
test -s "$NEW/02_ground_truth.tsv"
test -s "$NEW/03_simulation_report.html"

echo "===== 3. Compare FASTQ ====="
cmp "$OLD/01_simulated.fastq.gz" \
    "$NEW/01_simulated.fastq.gz"
echo "FASTQ REGRESSION: PASS"

echo "===== 4. Compare Ground Truth ====="
cmp "$OLD/02_ground_truth.tsv" \
    "$NEW/02_ground_truth.tsv"
echo "GROUND TRUTH REGRESSION: PASS"

echo "===== 5. Compare QC metrics ====="

python - "$OLD" "$NEW" <<'PY'
import json
import sys
from pathlib import Path

old = Path(sys.argv[1])
new = Path(sys.argv[2])

a = json.loads((old / "internal/qc_metrics.json").read_text())
b = json.loads((new / "internal/qc_metrics.json").read_text())

assert a == b, "QC metrics differ"
assert b["selected_orfs"] == 10000
assert b["active_orfs"] == 5000
assert b["truth_label_resolution"]["applied"] is True
assert b["truth_label_resolution"]["remaining_same_strand_mixed_pairs"] == 0

print("QC REGRESSION: PASS")
print("ORFs:", b["selected_orfs"])
print("Active:", b["active_orfs"])
print("Inactive:", b["selected_orfs"] - b["active_orfs"])
print("Reads:", sum(b["counts"].values()))
print("Remaining truth conflicts:",
      b["truth_label_resolution"]["remaining_same_strand_mixed_pairs"])
PY

echo "===== FULL PACKAGE REGRESSION: PASS ====="
