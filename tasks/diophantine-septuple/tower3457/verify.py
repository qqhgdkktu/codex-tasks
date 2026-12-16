"""Verify the coefficients and expanded norms, then the local obstructions."""

from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
from hashlib import sha256
from fractions import Fraction
from itertools import combinations
from math import isqrt
import json
import sys
import check32
import sections16
import sections16_all
import cyclic_check
from projectors import three_primes

if not __debug__:
    raise SystemExit("Enable assertions")
here = Path(__file__).resolve().parent
data = here / "data"
root = here.parent


def sextuple():
    fields = (root / "unbounded/S3457.csv").read_text().split(",")
    assert fields[0] == "S3457"
    s = list(map(Fraction, fields[1].split()))
    assert len(set(s)) == len(s) == 6 and all(s)
    for x, y in combinations(s, 2):
        t = 1 + x * y
        assert (
            t >= 0
            and isqrt(t.numerator * t.denominator) ** 2 == t.numerator * t.denominator
        )
    print("S3457: 6 distinct nonzero entries and 15 square tests passed.")


def expand(folder):
    expected = check32.read(data / "expanded-sha256.json")
    keys = {f"{m}-{j}.json" for _, m in check32.CHARTS for j in range(4)}
    assert set(expected) == keys
    with ZipFile(data / "expanded.zip") as archive:
        assert len(archive.namelist()) == 28 and set(archive.namelist()) == keys
        for key in sorted(keys):
            buf = archive.read(key)
            assert sha256(buf).hexdigest() == expected[key]
            record = json.loads(buf)
            assert record["sign"] == 1
            assert [i for i, z in enumerate(record["lift"]) if z == ["0", "0"]] == list(
                range(12, 16)
            )
            (folder / key).write_bytes(buf)


def main():
    sextuple()
    with TemporaryDirectory() as name:
        folder = Path(name)
        expand(folder)
        args = root, data / "octic.json", data / "multipliers.json"
        check32.audit(*args, data / "sixteen.json", folder)
    sections16.run(*args)
    sections16_all.run(*args)
    cyclic_check.check(root)
    three_primes.main()
    print("All requested integer checks passed. The pairing is not evaluated.")


if __name__ == "__main__":
    main()
