#!/usr/bin/env bash
set -euo pipefail

PKG="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SRC="$PKG/src/ribosimorf"

echo "===== RiboSimORF Package Preparation ====="

# 只使用src/ribosimorf作为正式源码
# 不再从根目录legacy复制旧代码

REQUIRED=(
    "$SRC/__init__.py"
    "$SRC/cli.py"
    "$SRC/legacy/14_preflight_full_orf_overlap.py"
    "$SRC/legacy/15_resolve_overlap_truth.py"
    "$SRC/legacy/16_simulate_overlapaware.py"
    "$SRC/legacy/canonical_control_sampler.py"
    "$SRC/config/simulation.example.yaml"
    "$SRC/reference/human/human_orf_catalog.tsv.gz"
)

echo "===== 1. 检查必要文件 ====="

for file in "${REQUIRED[@]}"; do
    if [[ ! -s "$file" ]]; then
        echo "ERROR: 缺失或空文件: $file" >&2
        exit 1
    fi
done

echo "REQUIRED FILES: PASS"

echo "===== 2. 检查Canonical-only源码 ====="

python - "$SRC" <<'PY'
from pathlib import Path
import sys

root = Path(sys.argv[1])

sim = (root / "legacy/16_simulate_overlapaware.py").read_text()
sampler = (root / "legacy/14_preflight_full_orf_overlap.py").read_text()
helper = (root / "legacy/canonical_control_sampler.py").read_text()

assert "canonical_only_active" in sim, "Simulator missing canonical mode"
assert "canonical_only_active" in sampler, "Sampler missing canonical mode"
assert "select_cross_type_safe" in helper, "Canonical helper missing"

print("CANONICAL SOURCE CHECK: PASS")
PY

echo "===== 3. 检查Python语法 ====="

python -m py_compile \
    "$SRC/cli.py" \
    "$SRC/legacy/14_preflight_full_orf_overlap.py" \
    "$SRC/legacy/15_resolve_overlap_truth.py" \
    "$SRC/legacy/16_simulate_overlapaware.py" \
    "$SRC/legacy/canonical_control_sampler.py"

echo "PYTHON SYNTAX: PASS"

echo "===== 4. 生成源码与数据校验清单 ====="

cd "$PKG"

sha256sum \
    src/ribosimorf/cli.py \
    src/ribosimorf/legacy/*.py \
    src/ribosimorf/config/*.yaml \
    src/ribosimorf/reference/human/*.gz \
    > PACKAGED_DATA.sha256

sha256sum -c PACKAGED_DATA.sha256

echo "===== PACKAGE ASSETS: PASS ====="
echo "No legacy source files were copied or overwritten."
