"""Certify the C2 and shifted combs. No archived matrix or eigenvalue is read.

Use python-flint 0.9.0. Default serial mode. On POSIX a single-threaded CLI
may share the completed offset table with workers via fork (--jobs 2 or 3).
"""

import argparse
import json
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from io import StringIO
from math import factorial
from time import monotonic

import flint
from flint import arb as R
from flint import arb_mat as Mat
from flint import arb_poly, ctx

if __package__:
    from .spectrum import check, low_rank
else:
    from spectrum import check, low_rank

# t numerator (denominator 10000), center, cutoffs, precision, pivot exponent,
# and the narrow open interval required of the final result.
CASES = {
    "baseline": (7220, 960, 2100, 1950, 864, 242, "7.15227e-227", "7.15229e-227"),
    "edge": (7213, 800, 1900, 1629, 768, 211, "5.98573e-194", "5.98574e-194"),
    "direct": (7220, 800, 1900, 1629, 768, 211, "4.88319e-193", "4.88320e-193"),
    "compact": (7220, 550, 1350, 1155, 640, 165, "4.80420e-135", "4.80421e-135"),
    "control": (7220, 500, 1350, 1155, 640, 165, "-4.53e-123", "-4.51e-123"),
    "wide": (7220, 550, 1900, 1629, 640, 165, "4.80420e-135", "4.80421e-135"),
}
TABLE = {}


def amplitudes(nin, mu=800):
    """Both real input columns, multiplied by sqrt(1/2), merged by residue."""
    # The control from the first paper uses an unmodified comb.
    sigma2 = (R(97) / 100) ** 2 * mu if mu == 960 else R(24) ** 2 * mu / 625
    g = [
        (
            -(R(n - mu) ** 2) / (4 * sigma2) + (0 if mu == 960 else (R(2) / 5) ** n / 5)
        ).exp()
        if n % 3 != 2
        else R(0)
        for n in range(nin)
    ]
    norms = [(2 * sum((x * x for x in g[i::3]), R(0))).sqrt() for i in (0, 1)]
    return [x / norms[n % 3] if n % 3 != 2 else R(0) for n, x in enumerate(g)]


def offsets(t, g, dout, verbose=False):
    """Forward loss/amplifier convolutions in the number difference d >= 0."""
    nin = len(g)
    a = 2 * t / (1 + t)
    T = t * a
    fact = [R(factorial(i)) for i in range(max(nin, dout))]
    root = [x.sqrt() for x in fact]
    scaled = [z * root[n] for n, z in enumerate(g)]
    loss = arb_poly([(1 - T) ** i / fact[i] for i in range(nin)])
    gain = arb_poly([(1 - a) ** j / fact[j] for j in range(dout)])
    powers = [(T * a).sqrt() ** i for i in range(2 * nin)]
    out = {}
    for d in range(min(nin, dout)):
        for i in (0, 1):
            if (i + d) % 3 == 2:
                continue
            x = (
                arb_poly(
                    [
                        scaled[n] * scaled[n + d] if n % 3 == i else R(0)
                        for n in reversed(range(nin - d))
                    ]
                )
                * loss
            )
            y = (
                arb_poly(
                    [
                        a
                        * powers[2 * k + d]
                        * x[nin - d - 1 - k]
                        / (fact[k] * fact[k + d])
                        for k in range(min(nin, dout) - d)
                    ]
                )
                * gain
            )
            out[i, d] = [root[j] * root[j + d] * y[j] for j in range(dout - d)]
        if verbose and d % 300 == 0:
            print("offset", d, flush=True)
    return out


def entry(table, i, j, l, k):
    """Entry (i,j),(l,k); first index in each pair is the reference."""
    if k < j:
        return entry(table, l, k, i, j)
    if (i + k - j) % 3 != l or (i, k - j) not in table:
        return R(0)
    return table[i, k - j][j]


def blocks(table, dout, c):
    rows = range(c, dout, 3)
    b = Mat(
        [
            [entry(table, 0, j, 0, k) + entry(table, 1, j, 1, k) for k in rows]
            for j in rows
        ]
    )
    ix = [(i, j) for i in (0, 1) for j in range((c + i) % 3, dout, 3)]
    rb = Mat([[entry(table, i, j, l, k) for l, k in ix] for i, j in ix])
    return b, rb


def sector(args):
    c, dout, exponent = args
    # Return exact dyadics, avoiding decimal round trips and non-picklable balls.
    log = StringIO()
    lists = []
    with redirect_stdout(log):
        for matrix in blocks(TABLE, dout, c):
            lows = low_rank(matrix, R("1e-" + str(exponent)))
            check(all(x.is_exact() and x >= 0 for x in lows), "bad lower eigenvalue")
            lists.append([tuple(map(int, x.man_exp())) for x in lows])
    return c, log.getvalue(), lists


def enclose(parts, dout):
    eig = [[], []]
    check(sorted(s[0] for s in parts) == [0, 1, 2], "sector coverage")
    for c, log, lists in sorted(parts):
        print("charge", c)
        print(log, end="")
        for i, seq in enumerate(lists):
            check(len(seq) <= (i + 1) * (dout // 3), "spectrum dimension")
            eig[i].extend(R(pair) for pair in seq)
    intervals = []
    for z, spec in enumerate(eig):
        d = (z + 1) * (dout + 1)  # include the output flag
        deficit = (1 - sum(spec, R(0))).upper()
        check(0 < deficit < R("0.1"), "invalid trace deficit")
        entropy = -sum((x * x.log() for x in spec if x > 0), R(0)) / R(2).log()
        bound = deficit * (R(d) / deficit).log() / R(2).log()
        print("dimension", d, "deficit <=", deficit.str(13))
        intervals.append(entropy + R(0, bound.upper()))
    return intervals[0] - intervals[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=list(CASES), required=True)
    parser.add_argument("--jobs", type=int, choices=[1, 2, 3], default=1)
    parser.add_argument(
        "--guard",
        action="store_true",
        help="increase precision and decrease pivot cutoff",
    )
    args = parser.parse_args()
    num, mu, N, D, bits, exponent, lo, hi = CASES[args.case]
    check(D % 3 == 0, "uneven charges")
    if args.guard:
        bits += 64
        exponent += 9
    ctx.prec = bits
    ctx.threads = 1
    jobs = [(c, D, exponent) for c in range(3)]
    start = monotonic()
    print(
        "python-flint",
        flint.__version__,
        "FLINT",
        flint.__FLINT_VERSION__,
        "precision",
        ctx.prec,
        "t =",
        num,
        "/10000",
        "mu, N, D, exponent =",
        mu,
        N,
        D,
        exponent,
        flush=True,
    )
    TABLE.clear()
    TABLE.update(offsets(R(num) / 10000, amplitudes(N, mu), D, True))
    print("channel formed", round(monotonic() - start, 1), flush=True)
    if args.jobs == 1:
        parts = list(map(sector, jobs))
    else:
        with ProcessPoolExecutor(args.jobs, mp_context=mp.get_context("fork")) as pool:
            parts = list(pool.map(sector, jobs))
    out = enclose(parts, D)
    print(
        json.dumps(
            {
                "case": args.case,
                "Ic": out.str(30),
                "seconds": round(monotonic() - start, 2),
            }
        )
    )
    check(R(lo) < out < R(hi), "target interval not established")
    print("PASS", lo, "< Ic <", hi)


if __name__ == "__main__":
    main()
