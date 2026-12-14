"""Reproduce the unrestricted three-use calculation without build-tree writes."""

import argparse
from fractions import Fraction
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / "audit"
ALT = AUDIT / "alternative"
EVIDENCE = ROOT / "evidence"


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def build(src, target):
    compiler = os.environ.get("CXX", "c++")
    subprocess.run(
        [compiler, "-std=c++17", "-O3", str(src), "-o", str(target)], check=True
    )


def primary(work):
    target = work / "cover"
    build(AUDIT / "cover.cpp", target)
    subprocess.run([target, "--self-test"], check=True)
    data = subprocess.check_output([target], text=True)
    require(data == (EVIDENCE / "cover.txt").read_text(), "primary transcript changed")
    print(data, end="", flush=True)
    return [int(line.split()[3]) for line in data.splitlines()[:-1]]


def check_second(output, leaves):
    lines = output.splitlines()
    require(len(lines) == 181, "second angular grid is incomplete")
    totals = [0, 0, 0]
    depth = 0
    bands = [0] * 12
    for i, line in enumerate(lines[:-1]):
        row, col, count, passed, cells, level = map(int, line.split())
        require((row + 1, col) == divmod(i, 15), "angle order")
        require(0 < cells and count == 10 + 5 * (cells - 1), "cell accounting")
        require(0 < passed <= count and 0 <= level <= 30, "invalid statistics")
        depth = max(depth, level)
        bands[row + 1] += cells
        for j, value in enumerate((count, passed, cells)):
            totals[j] += value
    tail = re.fullmatch(
        r"Total checks (\d+), accepted (\d+), simplices (\d+), max depth (\d+), "
        r"largest residual (\d+) / 2\^78",
        lines[-1],
    )
    require(tail is not None, "malformed summary")
    require(list(map(int, tail.groups()[:4])) == totals + [depth], "second totals")
    require(Fraction(int(tail[5]), 2**78) < Fraction(1, 2**33), "second residual")
    require(bands == leaves, "unexpected change in per-band subdivision")
    return lines[-1]


def second(work, leaves):
    build(ALT / "triangular.cpp", work / "triangular")
    for name in ("basis.py", "direct.py"):
        shutil.copyfile(ALT / name, work / name)
    # The proposal uses doubles. Integer residuals alone certify it.
    data = subprocess.check_output([sys.executable, "-B", work / "basis.py"], text=True)
    print(check_second(data, leaves), flush=True)
    original = (EVIDENCE / "matrix-units.txt").read_text()
    check_second(original, leaves)
    if data != original:
        print("The matrix-unit transcript differs. Compare factor rounding and splits.")
    subprocess.run([sys.executable, "-B", work / "direct.py"], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--primary", action="store_true", help="integer Pauli check alone"
    )
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="qubit-cover-") as name:
        work = Path(name)
        leaves = primary(work)
        if not args.primary:
            second(work, leaves)
    print("Three-use cover passed.")


if __name__ == "__main__":
    main()
