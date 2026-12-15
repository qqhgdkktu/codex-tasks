"""Recheck every supplied quartic element with fractions and no Sage imports."""

from fractions import Fraction as Q
import json, sys
from pathlib import Path
from math import prod, isqrt

if not __debug__:
    raise SystemExit("Assertions required")


def run(root):
    data = json.loads(
        (
            Path("data/midnorm.json")
            if Path("data/conics.json").exists()
            else Path("midnorm.json")
        ).read_text()
    )
    source = json.loads((root / "rank3457/quadratic/twistpt.json").read_text())
    crt = json.loads(
        (root / "unbounded/genus2/certificates/fast_cert.json").read_text()
    )
    basis = crt["selmer"]["basis"]

    def delta(m, j):
        t = prod(int(b["coords"][j]) for i, b in enumerate(basis) if m >> i & 1)
        s = 1 if t > 0 else -1
        for p in crt["selmer"]["support"]:
            p = int(p)
            while t % p == 0:
                t //= p
                if s % p:
                    s *= p
                else:
                    s //= p
        assert isqrt(abs(t)) ** 2 == abs(t)
        return s

    count = 0
    bundled = Path("data/conics.json")
    rows = json.loads(bundled.read_text()) if bundled.exists() else None
    for s in data["charts"]:
        l, m = s["l"], s["m"]
        k = int(source[l]["d"])

        def mul(x, y):
            a, b = x
            c, d = y
            return a * c + k * b * d, a * d + b * c

        for j, g in enumerate(s["items"]):
            goal = (int(g["x"]), int(g["y"]))
            for b in range(4):
                t = delta(m, b)
                a = tuple(Q(z) * t for z in source[l]["alpha"][b])
                recipe = (
                    rows[f"{m}-{j}-{b}"]
                    if rows is not None
                    else json.load(open(f"quadratic/{m}-{j}-{b}.json"))
                )
                x, y = [tuple(map(Q, g)) for g in recipe]
                w = mul(x, x)
                z = mul(a, mul(y, y))
                assert (w[0] - z[0], w[1] - z[1]) == goal
                count += 1
    assert count == 112
    print(count, "exact norm identities over the seven sets of quadratic subextensions")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
