#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
py="${PYTHON:-python3}"
"$py" -B --version
for f in rational quadratic orbit sample indices seventh local global_filter uniform_bound thirds; do
    "$py" -B "$f.py"
done
"$py" -B audit/counts_audit.py 10000
"$py" -B audit/thirds_audit.py
"$py" -B ../unbounded/elliptic/verify.py
"$py" -B ../unbounded/elliptic/verify_uniform.py
if [ "${SKIP_EXTRA:-0}" = 1 ]; then exit 0; fi
lean_bin="${LEAN:-lean}"
"$lean_bin" --version
"$lean_bin" Density.lean
"$lean_bin" Global.lean
"$lean_bin" audit/AuditGeometry.lean
sage_py="${SAGE_PYTHON:-python3}"
case "$sage_py" in /*) export PATH="$(dirname "$sage_py"):$PATH" ;; esac
for f in rational_audit audit descent tangent_audit seventh_audit local_lifts_audit global_audit division_audit; do
    "$sage_py" -B "audit/$f.py"
done
"$sage_py" -B audit/sample_audit.py ../last-pair/tables/screen.csv
