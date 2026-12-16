"""Reconcile two arithmetic runs, the printed Lean types, and the five conclusions.

The computations in this file start with the checked coefficients. They do
not prove any of the geometric prerequisites of the comparison.
"""

import functools
import math
import operator
import re
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions.")

HERE = Path(__file__).resolve().parent
TEX = (HERE / "quadratic.tex").read_text()
TYPES = " ".join((HERE / f).read_text() for f in ["lean.log", "orbit_lean.log"])


def numbers(s):
    return [int(x) for x in re.findall(r"\d+", s)]


def only(lines, prefix):
    (row,) = [line for line in lines if line.startswith(prefix)]
    return row[len(prefix) :]


def printed_type(h, p, lie, heights, slopes):
    name = "slopeObstruction" if h == 5 else f"orbit{h}"
    r, s, t, u, j = lie
    H, K, W, _, e = heights
    _, _, L, M, _ = slopes
    term = f"{(36 * j) % p} * c"
    eq = f"(2*a*{H} + b*{W} + 2*{M})%{p} = (b*({H}+{K}) + 4*c*{e} + {L})%{p}"
    if h == 5:
        eq = f"(2*a*{H} + b*({W}-{H}-{K}) + 2*{M})%{p} = (4*c*{e} + {L})%{p}"
        assert W >= H + K  # Natural subtraction in this particular printed statement.
    text = f"""S3457.Quadratic.{name} (a b c : Nat)
        (ha : a < {p}) (hb : b < {p}) (hc : c < {p})
        (h₁ : ({r}*a+{t}*b)%{p}=1)
        (h₂ : ({s}*a+{u}*b)%{p}=0)
        (h₃ : {term}%{p}=1) (equal : {eq}) : False"""
    return "".join(text.split()) in "".join(TYPES.split())


def display_row(file, h):
    subscript = str(h).translate(str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉"))
    r = only((HERE / file).read_text().splitlines(), f"| [V{subscript}")
    return numbers(r.split(") |", 1)[1].split("[Run]")[0])


def verify(h):
    root = HERE if h == 5 else HERE / f"v{h}"
    run = (
        (root / ("verification.log" if h == 5 else "check.log"))
        .read_text()
        .splitlines()
    )
    other = (root / "mumford_check.log").read_text().splitlines()
    p, N, NE, *slopes = numbers(
        only(
            run,
            "Fixed test "
            if h == 5
            else "p NJ NE globalJ globalE localJ localE residue ",
        )
    )
    data = numbers(only(run, "logs/p "))
    a, b, c = data[10:]
    H, K, W, Z, e = heights = data[5:10]
    r, s, t, u, j = lie = data[:5]
    assert p == int(other[0].split()[2])
    assert [*heights, a, b, c] == numbers(only(other, "Heights/p "))
    assert slopes == numbers(only(other, "Global slopes "))
    assert lie == functools.reduce(
        operator.iadd,
        [
            numbers(
                only(other, tag + " unit logs/p ")
                .split("Lie/p ")[1]
                .split(" digits")[0]
            )
            for tag in ["D0", "D1", "P"]
        ],
        [],
    )
    # Enumerate independently of matrix inversion, working only with the prime residues.
    assert [
        (i, k)
        for i in range(p)
        for k in range(p)
        if (r * i + t * k) % p == 1 and (s * i + u * k) % p == 0
    ] == [(a, b)]
    assert [i for i in range(p) if (36 * j * i) % p == 1] == [c]
    assert (W + Z - 2 * (H + K)) % p == 0
    G, F, L, M, d = slopes
    assert (2 * a * H + b * (W - H - K)) % p == G and 2 * c * e % p == F
    global_value, local_value = (G - 2 * F) % p, (L - 2 * M) % p
    assert (global_value - local_value) % p == d != 0
    assert printed_type(h, p, lie, heights, slopes)
    assert not printed_type(h, p, lie, heights, [G, F, (L + 1) % p, M, d])
    assert display_row("RESULT-RU.md", h) == [p, global_value, local_value, d]
    sieve = (root / "sage_sieve.log").read_text().splitlines()
    n, lower = numbers(only(sieve, f"{p} depth "))
    assert n >= 2 and lower >= 2
    assert display_row("README.md", h) == [p, min(n, lower), *slopes]
    if h != 5:
        assert f" {h}&{N}&{NE}&({r},{s})&({t},{u})&{j}&({a},{b},{c})" in TEX
        for row in [heights, slopes]:
            assert (" " + str(h) + "&" + "&".join(map(str, row))) in TEX
    else:
        assert f"({r},{s})" in TEX and f"({t},{u})" in TEX
        assert (
            f"{G}-2\\cdot{F}={global_value}" in TEX
            and f"{L}-2\\cdot{M}={local_value}" in TEX
        )
        for point, num in zip(["D_0", "D_1", "D_0+D_1", "D_0-D_1", "P"], heights):
            rows = [
                line.strip()
                for line in TEX.splitlines()
                if line.strip().startswith(point + " & ") and len(line.split("&")) == 5
            ]
            assert len(rows) == 1 and numbers(rows[0].split("&")[-1]) == [num]
    assert math.gcd((r * u - s * t) * j, p) == 1
    print(h, p, (r * u - s * t) % p, (a, b, c), global_value, local_value, d)


if __name__ == "__main__":
    print("h p det coefficients global local difference")
    for h in [3, 5, 7, 9, 11]:
        verify(h)
    print("Both runs and the supplied data in the printed Lean types agree.")
    print("Five changes of one local coefficient rejected.")
