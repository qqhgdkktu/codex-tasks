"""Run the S3457 checks against the sibling directories without modifying inputs."""

import os
import sys
import json
from pathlib import Path

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = HERE / "data"
OLD_DATA = ROOT / "global3457/data"
SOURCE = [
    "global3457",
    "global3457/local",
    "tower3457/transport",
    "sixteen3457",
    "mixed3457",
    "higher3457",
    "tower3457",
    "tower3457/projectors",
]
sys.path[:0] = [str(ROOT / p) for p in SOURCE]
os.environ.update(
    T=str(ROOT),
    OUT=str(OLD_DATA),
    REC=str(ROOT / "global3457/factors"),
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)


def load(path):
    return json.loads(path.read_text())
