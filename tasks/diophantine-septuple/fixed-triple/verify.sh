#!/bin/sh
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
lean=${LEAN:-lean}
"$py" -B ../torsion3457/replay.py 3
"$py" -B height_certificate.py
"$py" -B check.py
"$lean" --version
"$lean" Fibres.lean
