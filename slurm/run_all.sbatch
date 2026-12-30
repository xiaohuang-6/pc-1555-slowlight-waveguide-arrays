#!/bin/bash
# Portable batch runner for PC-1555 slow-light waveguide-QED proofs.
# Pass REPO, WORK_CACHE, and optional ENV_SCRIPT via environment (e.g. sbatch --export=...).
set -euo pipefail

if [ -n "${ENV_SCRIPT:-}" ] && [ -f "$ENV_SCRIPT" ]; then
  # shellcheck disable=SC1090
  source "$ENV_SCRIPT"
fi
export PYTHONDONTWRITEBYTECODE=1
export SOURCE_DATE_EPOCH=0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1

REPO="${REPO:-$(cd "$(dirname "$0")/.." && pwd)}"
WORK="${WORK_CACHE:-${TMPDIR:-/tmp}/pc1555_work_${SLURM_JOB_ID:-local}}"
mkdir -p "$WORK"
cd "$REPO"

echo "=== [1] Compile ISO C++17 crosscheck (-std=c++17 -O2 -Wall -Wextra -Werror) ==="
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o "$WORK/crosscheck" src/crosscheck.cpp

echo "=== [2] Run 1: T1-T5 + C++17 + verify_all ==="
python3 -B src/prove_theorem_1.py
python3 -B src/prove_theorem_2.py
python3 -B src/prove_theorem_3.py
python3 -B src/prove_theorem_4.py
python3 -B src/prove_theorem_5.py
"$WORK/crosscheck" data/results_cpp.json
python3 -B src/verify_all.py

mkdir -p "$WORK/run1_snap/data" "$WORK/run1_snap/plots"
cp data/results_*.json data/verification_report.json "$WORK/run1_snap/data/"
cp plots/*.png "$WORK/run1_snap/plots/"

echo "=== [3] Run 2: Double-run determinism check ==="
python3 -B src/prove_theorem_1.py
python3 -B src/prove_theorem_2.py
python3 -B src/prove_theorem_3.py
python3 -B src/prove_theorem_4.py
python3 -B src/prove_theorem_5.py
"$WORK/crosscheck" data/results_cpp.json
python3 -B src/verify_all.py

diff -rq "$WORK/run1_snap/data" data --exclude=primary_sources.json --exclude=tamper_report.json
diff -rq "$WORK/run1_snap/plots" plots
echo "DOUBLE_RUN_BYTE_IDENTICAL=OK"

echo "=== [4] Run tamper suite (36 tests + -O/PYTHONOPTIMIZE=1 exit 2) ==="
python3 -B src/test_tamper.py
python3 -B -c "import sys; sys.path.insert(0, 'src'); from verify_all import write_manifest; from common import repo_root; m=write_manifest(repo_root()); print('FINAL_MANIFEST_FILES=', m['file_count'])"

echo "=== [5] Hygiene checks ==="
PYC_COUNT=$(find "$REPO" -name '*.pyc' -o -name '__pycache__' | wc -l)
echo "PYC_COUNT=$PYC_COUNT"
test "$PYC_COUNT" -eq 0
echo "ALL_STEPS_OK"
