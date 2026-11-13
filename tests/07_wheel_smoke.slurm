#!/bin/bash
#SBATCH --job-name=RiboSimORF_Wheel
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

PROJ="${RIBOSIMORF_WORKDIR:-$PWD}"
ENV="${RIBOSIMORF_TEST_ENV:-$PROJ/.audit/ribosimorf_release_conda_test}"
OUT="${RIBOSIMORF_WHEEL_SMOKE_OUT:-$PROJ/.audit/ribosimorf_wheel_smoke_seed1}"

# 离开软件开发目录
mkdir -p "$PROJ/.audit"
cd "$PROJ/.audit"
unset PYTHONPATH

# 禁止覆盖已有测试结果
if [ -e "$OUT" ]; then
    echo "ERROR: Output already exists"
    exit 1
fi

echo "===== 1. Run installed RiboSimORF ====="

"$ENV/bin/ribosimorf" simulate \
    --smoke-test \
    --outdir "$OUT"

echo "===== 2. Verify outputs ====="

test -s "$OUT/01_simulated.fastq.gz"
test -s "$OUT/02_ground_truth.tsv"
test -s "$OUT/03_simulation_report.html"

echo "===== 3. Verify simulation ====="

"$ENV/bin/python" - "$OUT" <<'PY'
import csv
import gzip
import json
import sys
from pathlib import Path

out = Path(sys.argv[1])
qc = json.loads((out / "internal/qc_metrics.json").read_text())

with open(out / "02_ground_truth.tsv") as f:
    truth = list(csv.DictReader(f, delimiter="\t"))

with gzip.open(out / "01_simulated.fastq.gz", "rt") as f:
    lines = sum(1 for _ in f)

reads = lines // 4

assert lines % 4 == 0
assert len(truth) == 100
assert qc["selected_orfs"] == 100
assert qc["active_orfs"] == 50
assert reads == sum(qc["counts"].values())

print("ORFs:", len(truth))
print("Active:", qc["active_orfs"])
print("Inactive:", 100 - qc["active_orfs"])
print("FASTQ reads:", reads)
print("FASTQ / Truth / QC: PASS")
PY

echo "===== INDEPENDENT WHEEL SIMULATION: PASS ====="
