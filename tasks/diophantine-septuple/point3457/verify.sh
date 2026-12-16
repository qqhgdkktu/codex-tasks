#!/bin/sh
# Use Python with SageMath on its import path for the alternate replay.
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
python3 -B check.py
python3 -B controls.py
python3 -B replay.py
"${LEAN:-lean}" --version
"${LEAN:-lean}" -j1 Rows.lean
