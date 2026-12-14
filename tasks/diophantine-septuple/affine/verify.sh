#!/bin/sh
# Reproduce the self-contained parts of the research note, from the shared package.
set -eu
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
scratch=$(mktemp -d)
trap 'rm -f "$scratch/coverage"; rmdir "$scratch"' EXIT
python3 affine/test_cases.py
python3 affine/products.py
python3 affine/triples.py
python3 affine/spacing.py
"${CXX:-c++}" -std=c++17 -O3 -Wall -Wextra -pedantic affine/coverage.cpp -o "$scratch/coverage"
"$scratch/coverage" affine/pairs.csv
python3 affine/verify.py
python3 affine/audit.py
sage_run() {
    if [ -n "${SAGE_PYTHON:-}" ]; then
        PATH="$(dirname "$SAGE_PYTHON"):$PATH" "$SAGE_PYTHON" "$@"
    else
        sage -python "$@"
    fi
}
sage_run affine/sage_triples.py
sage_run affine/pari_check.py
sage_run affine/sage_check.py
sage_run affine/rank_check.py
echo 'All offline checks passed. The general question and S3457 remain open.'
