"""Verify the 28 lifts through absolute degree 32 with integer arithmetic.

Usage: python3 -B check32.py octic.json multipliers.json sixteen.json [task-root]
       [--expanded expanded.json]

Only the 28 multipliers with suffix -1 are needed.  The optional expanded
input is a dictionary keyed by m-j, or a directory of m-j.json files.
The task root contains sixteen3457, rank3457 and unbounded.
"""

import argparse
import json
import sys
from fractions import Fraction as Q
from math import gcd, isqrt, lcm, prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions required")
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(100000)  # Expanded coefficients exceed 4300 digits.
CHARTS = [(0, 47), (0, 50), (0, 38), (1, 34), (1, 37), (1, 43), (1, 42)]
ZERO = (Q(0), Q(0))


def read(path):
    def unique(pairs):
        row = dict(pairs)
        if len(row) != len(pairs):
            raise ValueError(f"duplicate JSON key in {path.name}")
        return row

    return json.loads(path.read_text(), object_pairs_hook=unique)


def pair(row):
    x, y = row
    assert isinstance(row, list) and isinstance(x, str) and isinstance(y, str)
    return Q(x), Q(y)


def add(x, y):
    if isinstance(x, tuple):
        return add(x[0], y[0]), add(x[1], y[1])
    return x + y


def scale(x, n):
    if isinstance(x, tuple):
        return scale(x[0], n), scale(x[1], n)
    return x * n


def conj(x):
    return x[0], scale(x[1], -1)


def extend(mul, d):
    """Return multiplication and norm in the algebra with generator squared d."""

    def times(x, y):
        r, s = x
        u, v = y
        return add(mul(r, u), mul(d, mul(s, v))), add(mul(r, v), mul(s, u))

    def norm(x):
        r, s = x
        return add(mul(r, r), scale(mul(d, mul(s, s)), -1))

    return times, norm


def octic_cases(root, bundle):
    """Yield the 28 triples of octic lifts, then check the four rational targets."""
    sys.path.insert(0, str(root / "sixteen3457"))
    from sections import correction  # lattice reconstruction only

    data = root / "sixteen3457/data"
    sel = read(root / "unbounded/genus2/certificates/fast_cert.json")["selmer"]
    pts = read(root / "rank3457/quadratic/twistpt.json")
    charts = read(data / "midnorm.json")["charts"]
    conic, corr = read(data / "conics.json"), read(data / "quartic.json")
    rows = read(bundle)
    assert [(z["l"], z["m"]) for z in charts] == CHARTS
    expect = {f"{m}-{j}-{i}" for _, m in CHARTS for j in range(4) for i in (1, 2, 3)}
    assert isinstance(rows, dict) and set(rows) == expect, "missing or unexpected keys"
    small = set(map(int, sel["support"]))
    ram = {
        2,
        83,
        617,
        13234170386381156402005167672137,
        72894889972573232047641185365727191,
    }
    support = small | ram | {317, 353, 433, 887}

    def delta(m, j):
        n = prod(int(r["coords"][j]) for i, r in enumerate(sel["basis"]) if m >> i & 1)
        assert n
        h = -1 if n < 0 else 1
        for p in small:
            exponent = 0
            while n % p == 0:
                n //= p
                exponent += 1
            if exponent % 2:
                h *= p
        assert isqrt(abs(n)) ** 2 == abs(n)
        return h

    targets = [delta(112, j) for j in range(4)]
    for chart in charts:
        l, m = chart["l"], chart["m"]
        k = int(pts[l]["d"])
        K, nk = extend(lambda x, y: x * y, k)
        radi = [scale(pair(r), delta(m, i)) for i, r in enumerate(pts[l]["alpha"])]
        assert k > 0 and isqrt(k) ** 2 != k and len(radi) == 4
        # A square over K has square rational norm. Check all 15 products.
        for mask in range(1, 16):
            z = prod(nk(r) for i, r in enumerate(radi) if mask >> i & 1)
            assert (
                z < 0
                or isqrt(z.numerator * z.denominator) ** 2
                != z.numerator * z.denominator
            )
        a = radi[0]
        F, nf = extend(K, a)
        assert len(chart["items"]) == 4
        for j, rec in enumerate(chart["items"]):
            h = (int(rec["x"]), int(rec["y"]))
            assert nk(h)
            targets[j] *= nk(h)
            x, y = map(pair, conic[f"{m}-{j}-0"])
            assert nf((x, y)) == h
            t = correction(k, a, x, y, corr[str(m)][j], support)
            u = (K(t, x), K(t, y))
            assert t != ZERO and nf(u) == K(K(t, t), h)
            lifts = {}
            for i in (1, 2, 3):
                tag = f"{m}-{j}-{i}"
                b = radi[i]
                p, q = map(pair, conic[tag])
                assert extend(K, b)[1]((p, q)) == h, tag
                X, Y, Z, W = map(pair, rows[tag])
                assert ZERO not in (X, Y, Z, W), tag
                c = scale(K(t, add(x, p)), 2)
                assert nk(c), tag
                # Pairs over F, with second component multiplying sqrt(b).
                L, nl = extend(F, (b, ZERO))
                den = L(((X, ZERO), (Y, ZERO)), ((Z, ZERO), (ZERO, W)))
                num = (add(u, (K(t, p), ZERO)), (K(t, q), ZERO))
                assert nl(den) == (c, ZERO), (tag, "norm product")
                # Divide in L by multiplying by the conjugate, then by c^{-1}.
                inv_c = scale(conj(c), 1 / nk(c))
                w = tuple(F(z, (inv_c, ZERO)) for z in L(num, conj(den)))
                assert L(w, den) == num and nl(w) == u, (tag, "octic lift")
                lifts[i] = w
            yield k, radi, m, j, u, lifts
    assert all(v > 0 and isqrt(v) ** 2 == v for v in targets)


def audit(root, bundle, multipliers, sixteen, expanded=None):
    expect = {f"{m}-{j}-{i}" for _, m in CHARTS for j in range(4) for i in (1, 2, 3)}
    vals, extra = read(multipliers), read(sixteen)
    selected = {t for t in expect if t.endswith("-1")}
    assert isinstance(vals, dict) and set(vals) in (selected, expect), "multiplier keys"
    assert isinstance(extra, dict) and set(extra) == expect - selected, "sixteen keys"
    if expanded is not None:
        names = {t[:-2] for t in selected}
        if expanded.is_dir():
            expanded = {s: read(expanded / f"{s}.json") for s in names}
        else:
            expanded = read(expanded)
        assert isinstance(expanded, dict) and set(expanded) == names, "expanded keys"
        assert all(isinstance(t, dict) for t in expanded.values())
    for k, radi, m, j, u, lifts in octic_cases(root, bundle):
        record = None if expanded is None else expanded[f"{m}-{j}"]
        sign = check32(k, radi, m, j, u, lifts, vals, extra, record)
        print(f"mask {m}, target {j}: degree 32, sign {sign:+}", flush=True)
    print(
        "4 rational classes, 112 conics, 28 quartic inputs, 84 octic lifts, "
        "56 degree-16 lifts, 28 norms from degree 32 modulo squares"
    )
    if expanded is not None:
        print("All 28 expanded lifts, signs and square factors agree.")


def flat(x):
    if isinstance(x, tuple):
        for v in x:
            yield from flat(v)
    else:
        yield x


def prune(x, d):
    """Cancel a common integer factor of the coordinates and denominator."""
    g = gcd(d, *flat(x))

    def div(y):
        return tuple(map(div, y)) if isinstance(y, tuple) else y // g

    return div(x), d // g


def clear(*values):
    """Express a tuple of rational vectors over one integral denominator."""
    d = lcm(*(q.denominator for q in flat(values)))

    def num(x):
        if isinstance(x, tuple):
            return tuple(map(num, x))
        return x.numerator * (d // x.denominator)

    return num(values), d


def coefficients(values, den, scales, records):
    # Undo the integral scaling in binary monomial order, with a first.
    raw = list(flat(values))
    assert isinstance(records, list) and len(records) == 1 << len(scales)
    assert len(raw) == 2 * len(records)
    for i, row in enumerate(records):
        assert isinstance(row, list) and len(row) == 2
        factor = prod(s for j, s in enumerate(scales) if i >> j & 1)
        for x, y in zip(raw[2 * i : 2 * i + 2], row):
            assert isinstance(y, str)
            a, sep, b = y.partition("/")
            q = int(b) if sep else 1
            assert q > 0 and x * factor * q == int(a) * den, ("expanded", i)


def check32(k, radi, m, j, u, lifts, vals, extra, record=None):
    # Replace each sqrt(r) by D_r sqrt(r) to make structure constants integral.
    D = [lcm(p.denominator, q.denominator) for p, q in radi]
    a, b, c, d = [tuple(int(t * l * l) for t in r) for l, r in zip(D, radi)]
    zero = (0, 0)
    f0 = (zero, zero)
    l0 = (f0, f0)
    K, nk = extend(lambda x, y: x * y, k)
    F, nf = extend(K, a)
    L, nl = extend(F, (b, zero))

    def quart(row):
        x, y = row
        return x, scale(y, Q(1, D[0]))

    def octic(i):
        x, y = lifts[i]
        return quart(x), scale(quart(y), Q(1, D[i]))

    # The multiplier is z/g, each octic is w_i/h, and the prescribed value is U/ud.
    (z,), g = clear(quart(tuple(map(pair, vals[f"{m}-{j}-1"]))))
    (wb, wc, wd), h = clear(*(octic(i) for i in [1, 2, 3]))
    (U,), ud = clear(quart(u))
    assert scale(nl(wb), ud) == scale(U, h * h)
    target = L((z, f0), wb)
    assert nk(nf(z)) and nl(target) == F(F(z, z), nl(wb))

    def lift(i, wr, r):
        M, nm = extend(L, ((r, zero), f0))
        tag = f"{m}-{j}-{i}"
        ((x, y), (v, w)) = extra[tag]
        X, Y, Z, W = (quart(tuple(map(pair, t))) for t in (x, y, v, w))
        (X, Y), p = clear(X, scale(Y, Q(1, D[i])))
        (Z, W), q = clear(Z, scale(W, Q(1, D[i] * D[1])))
        den = M(((X, f0), (Y, f0)), ((Z, f0), (f0, W)))
        A = scale(add(wb[0], wr[0]), 2)
        n = nm(den)
        assert n[1] == f0 and scale(n[0], g * h) == scale(F(z, A), (p * q) ** 2), (
            tag,
            "den",
        )
        # The denominator in the field is den/(p*q). After cancelling z/g,
        # V = (wb+wr)*conj(den)/(p*q*A). Invert A using its absolute norm.
        num = ((add(wb[0], wr[0]), wb[1]), (wr[1], f0))
        R = M(num, conj(den))
        inv = F(conj(A), (conj(nf(A)), zero))
        norm = nk(nf(A))
        assert norm and F(A, inv) == ((norm, 0), zero)
        V = tuple(tuple(F(inv, t) for t in w) for w in R)
        V, denom = prune(V, p * q * norm)
        assert scale(nm(V), g * h) == scale(target, denom**2), (tag, "norm")
        return V, denom

    v, p = lift(2, wc, c)
    w, q = lift(3, wd, d)
    J = lcm(p, q)
    v = scale(v, J // p)
    w = scale(w, J // q)
    sign = -1 if add(v[0], w[0]) == l0 else 1
    w = scale(w, sign)
    T = scale(add(v[0], w[0]), 2)
    M, nm = extend(L, ((c, zero), f0))
    _, nn = extend(M, (((d, zero), f0), l0))
    H = ((add(v[0], w[0]), v[1]), (w[1], l0))
    n = nn(H)
    assert n == tuple(L(T, r) for r in v)
    # H/J is the actual lift. Its norm must equal u times [s/(g J^2)]^2.
    s = F(z, nl(T))
    actual = nl(nm(n))
    assert s != f0 and scale(actual, g * g * ud) == scale(F(F(s, s), U), J**4), (
        m,
        j,
        "norm",
    )
    if record is not None:
        assert set(record) == {"lift", "sign", "square"} and record["sign"] == sign
        coefficients(H, J, D, record["lift"])
        coefficients(s, g * J * J, D[:1], record["square"])
    return sign


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("octic", "multipliers", "sixteen"):
        parser.add_argument(key, type=Path)
    parser.add_argument(
        "root", type=Path, nargs="?", default=Path(__file__).resolve().parents[1]
    )
    parser.add_argument("--expanded", type=Path)
    args = parser.parse_args()
    audit(
        args.root.resolve(), args.octic, args.multipliers, args.sixteen, args.expanded
    )
