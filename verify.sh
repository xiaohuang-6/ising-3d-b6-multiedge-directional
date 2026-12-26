#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-16}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

TMPBIN="$(mktemp -d)"
trap 'rm -rf "$TMPBIN"' EXIT

echo "=== [1/5] Compile C++17 interval provers ==="
g++ -O3 -std=c++17 -fopenmp -frounding-math -Wall -Wextra -Wpedantic -Werror \
    src/certify_557.cpp -o "$TMPBIN/certify_557"
g++ -O3 -std=c++17 -fopenmp -frounding-math -Wall -Wextra -Wpedantic -Werror \
    src/independent_557.cpp -o "$TMPBIN/independent_557"
"$TMPBIN/certify_557" /dev/null --selftest
"$TMPBIN/independent_557" /dev/null --selftest

echo "=== [2/5] Regenerate primary & independent 5x5x7 intervals ==="
"$TMPBIN/certify_557" "$TMPBIN/cert_557_intervals.json" 2>&1 | sed "s#$TMPBIN#<TMP>#g"
"$TMPBIN/independent_557" "$TMPBIN/indep_557_intervals.json" 2>&1 | sed "s#$TMPBIN#<TMP>#g"
diff -u data/cert_557_intervals.json "$TMPBIN/cert_557_intervals.json"
diff -u data/indep_557_intervals.json "$TMPBIN/indep_557_intervals.json"
echo "BYTE_IDENTICAL_557=PASS"

echo "=== [3/5] Zero-float pure-integer/Fraction 4x4x7/4x4x5 verifier ==="
python3 -B src/verify_exact_445.py "$TMPBIN/exact_445_summary.json" 2>&1 | sed "s#$TMPBIN#<TMP>#g"
diff -u data/exact_445_summary.json "$TMPBIN/exact_445_summary.json"
echo "BYTE_IDENTICAL_445=PASS"

echo "=== [4/5] Exact Fraction audit & cross-verification ==="
python3 -B src/verify_cert.py \
    --cert "$TMPBIN/cert_557_intervals.json" \
    --indep "$TMPBIN/indep_557_intervals.json" \
    --exact445 "$TMPBIN/exact_445_summary.json"

echo "=== [5/5] Adversarial tamper suite ==="
python3 -B src/verify_cert.py \
    --cert "$TMPBIN/cert_557_intervals.json" \
    --indep "$TMPBIN/indep_557_intervals.json" \
    --exact445 "$TMPBIN/exact_445_summary.json" \
    --tamper
