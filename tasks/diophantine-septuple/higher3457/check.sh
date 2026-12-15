#!/bin/sh
# Read-only audit of existing evidence. The full replay regenerates the JSONs.
set -eu
cd "$(dirname "$0")"
export T="$(cd .. && pwd)" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
python -B -c 'from sage.version import version; from sage.all import pari; print("SageMath",version,"PARI",pari.version()); assert __debug__'
python -B barrier.py "$T"
python -B audit/minimum.py "$T"
python -B audit/independent.py
python -B audit/lift.py
python -B audit/fiber.py
