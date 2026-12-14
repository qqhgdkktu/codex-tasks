#!/bin/sh
# Run from any directory in a complete checkout. Inputs are never overwritten.
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
py="${SAGE_PYTHON:-python3}"
lean_bin="${LEAN:-lean}"
work=$(mktemp -d)
trap 'rm -f "$work/result.json"; rmdir "$work"' EXIT
"$py" -B -c 'import sys; from sage.all import pari; from sage.version import version; assert __debug__; print(sys.version.split()[0], "SageMath", version, "PARI", pari.version())'
"$lean_bin" --version
(
    cd ..
    src=unbounded/genus2/certificates/fast_cert.json
    "$py" -B rank3457/compact.py "$src"
    "$py" -B rank3457/quadratic/checkaligned.py "$src"
    "$py" -B mixed3457/certificates.py
    "$py" -B mixed3457/split.py
)
"$py" -B pairing.py "$work/result.json"
"$py" -B outside_integer.py "$work/result.json"
"$py" -B ceiling.py
"$py" -B forcing_check.py
"$lean_bin" Mixed.lean
