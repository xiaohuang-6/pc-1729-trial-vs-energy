#!/usr/bin/env bash
set -euo pipefail

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export FLINT_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export PYTHONHASHSEED=0

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

# Clean any stray bytecode
rm -rf scripts/__pycache__ __pycache__
find scripts -name "*.pyc" -delete 2>/dev/null || true

# 1. Verify strict refusal of python3 -O and PYTHONOPTIMIZE=1 (literal exit code 2)
set +e
python3 -O scripts/common.py >/dev/null 2>&1
rc_check=0
python3 -O scripts/prove_theorem_1.py >/dev/null 2>&1
rc_O=$?
PYTHONOPTIMIZE=1 python3 scripts/prove_theorem_1.py >/dev/null 2>&1
rc_ENV=$?
set -e
if [ "$rc_O" -ne 2 ] || [ "$rc_ENV" -ne 2 ]; then
  echo "FAIL: Expected literal exit 2 under -O ($rc_O) and PYTHONOPTIMIZE=1 ($rc_ENV)" >&2
  exit 1
fi
echo "OPT_GUARD_OK rc_O=$rc_O rc_ENV=$rc_ENV"

# 2. Run all 5 theorem proof + certification scripts
python3 -B scripts/prove_theorem_1.py
python3 -B scripts/prove_theorem_2.py
python3 -B scripts/prove_theorem_3.py
python3 -B scripts/prove_theorem_4.py
python3 -B scripts/prove_theorem_5.py

# 3. Dynamic primary-source audit (uses external cache if present, else dynamic schema/residual replay)
python3 -B scripts/audit_literature.py

# 4. Deterministic PNG figures
python3 -B scripts/make_figures.py

# 5. Independent zero-warning ISO C++17 cross-check (binary written to temp dir and removed)
TMPBIN="$(mktemp /tmp/pc1729_cc.XXXXXX)"
trap 'rm -f "$TMPBIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o "$TMPBIN"
"$TMPBIN" data

# 6. Adversarial tamper suite (38/38 tests)
python3 -B scripts/tamper_tests.py

# 7. Hygiene, leak, bytecode, and balanced-math checks
python3 -B scripts/check_hygiene.py

# 8. Manifest SHA-256 verification (skip only if --skip-manifest passed during initial build)
if [ "${1:-}" != "--skip-manifest" ]; then
  python3 -B scripts/check_manifest.py
fi

echo "VERIFY_ALL_PASS"
