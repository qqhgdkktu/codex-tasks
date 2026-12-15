#!/bin/sh
set -eu
cd "$(dirname "$0")"
: "${R:?Set R to the directory containing mixed3457, rank3457, and unbounded.}"
export PYTHONPATH="$R/mixed3457" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -B barrier.py "$R"
python -B optimum.py
python -B glue.py
python -B precompute.py
python -B norm.py
python -B extras.py
python -B solve.py
python -B controls.py
python -B models.py
python -B modelcheck.py
