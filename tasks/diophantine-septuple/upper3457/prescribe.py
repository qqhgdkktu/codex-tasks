"""Prescribe norm classes at the finite support by simultaneous approximation."""

from exceptional import special
from scan import rows, rootsq
from classes import load, bit, remove, E, S
from predict import beta
from gmpy2 import mpz, mpq, invert
from pathlib import Path
from math import prod
from functools import lru_cache
import json

choices = [tuple(x) for x in json.load((Path(__file__).parent / "choice3.json").open())]
sites = sorted(S + E)
unram = (0, 1, 0)
ram = (0, 0, 16)


def modify(f):
    return [(1, 0), (2, 0)] if f == ram else []


def parts(d, rvs, values):
    # Projector on E over Qp, sum both embeddings for quadratic completions.
    # An rvs entry (r,j) denotes r * sqrt(d)^j.
    # A values entry (b,k) denotes b / sqrt(d)^k.
    ans = []
    for j, (b, k) in enumerate(values):
        for mask in range(32):
            a = mpz(1)
            t = k
            for z, (u, v) in enumerate(rvs):
                if mask >> z & 1:
                    a *= u
                    t += v
            ans.append(
                mpq(0) if t % 2 else mpq(b, (32 if d == 1 else 16) * a * d ** (t // 2))
            )
    return ans


@lru_cache(None)
def hvalue(p, w):
    # Product over all 16 sign patterns.
    for step in range(1, 18):
        for t in range(1, 50):
            h = 15 + p**step * t
            if bit(prod(h + 2 * j - 15 for j in range(16)), p) == w:
                return h
    raise ArithmeticError((p, w))


def split(p, rec):
    l, m, k, n, s, j, cost = rec
    model = load(l, m)
    n = 2 * n
    records = [z for z in rows(l, m, p, s, model, n) if z[0] == k and z[1] == j]
    assert len(records) == 1
    _, _, roots, g = records[0]
    assert (l, m, k) != ram
    upper = [rootsq(x, p, n) for x in g]
    return roots, upper


def split_element(p, w, roots, upper):
    rvs = [(x, 0) for x in roots]
    co = [(hvalue(p, w) - 1, 0)] + [(mpq(1 << j, t), 0) for j, t in enumerate(upper)]
    return parts(1, rvs, co)


def qmul(x, y, d):
    a, b = x
    c, e = y
    return (a * c + d * b * e, b * c + a * e)


def qval(a, b, t, h, p, kind):
    # Norm in the rank-16 algebra over the selected quadratic completion.
    mod = p**4

    def add(x, y):
        return ((x[0] + y[0]) % mod, (x[1] + y[1]) % mod)

    def sub(x, y):
        return ((x[0] - y[0]) % mod, (x[1] - y[1]) % mod)

    def mul(x, y):
        u, v = qmul(x, y, t)
        return (u % mod, v % mod)

    def square(x):
        return mul(x, x)

    def scale(x, y):
        return mul(x, (y, 0))

    A, B, C, D = a
    H = (h, 0)
    m = square(H)
    u = add(sub(m, add(C, D)), add(A, B))
    f = add(square(u), scale(sub(add(mul(m, add(A, B)), mul(A, B)), mul(C, D)), 4))
    q = mul(scale(H, 4), add(u, scale(B, 2)))
    r = mul(scale(H, 4), add(u, scale(A, 2)))
    z = scale(add(u, scale(m, 2)), 4)
    v = sub(
        add(square(f), mul(A, square(q))), mul(B, add(square(r), mul(A, square(z))))
    )
    y = scale(sub(mul(f, q), mul(B, mul(r, z))), 2)
    U, V = sub(square(v), mul(A, square(y)))
    w = U * U - t * V * V
    return bit(w, p) if w % p**2 else None


def exceptional(p, kind):
    l, m, k = ram if p == 137 else unram
    s = 1 if kind == "u" else -1
    opts = special(l, m, p, s, kind, load(l, m), n=125)
    kk, j, r, rs, d, xs, ev = next(q for q in opts if q[0] == k and q[1] == 0)
    shifts = [u[0] for u in ev]
    for i, b in modify((l, m, k)):
        xs[i] = qmul(xs[i], xs[b], d)
        shifts[i] += shifts[b]
    hts = [v // 2 for v in shifts]
    rad = []
    for (a, b), e in zip(xs, hts):
        if kind == "u":
            divisor = p ** (2 * e)
        else:
            divisor = p**e
        assert not a % divisor and not b % divisor
        rad.append((a // divisor, b // divisor))
    best = next(
        (h, bit0)
        for h in range(1, p + 1)
        if (bit0 := qval(rad, None, d, h, p, kind)) in ([1] if kind == "u" else [2, 3])
    )
    w, cl = best
    z = [(w - 1, 0)] + (
        [(mpq(1, p**e), 0) for e in hts] if kind == "u" else [(1, e) for e in hts]
    )
    print(
        "exceptional",
        p,
        kind,
        "translation",
        w,
        "norm class",
        cl,
        "exponents",
        hts,
        flush=True,
    )
    return cl, parts(d, [(r, 0)] + rs, z)


def prescriptions():
    wanted = {}
    cov = {
        int(k): v
        for k, v in json.load((Path(__file__).parent / "places.json").open()).items()
    }
    for p in S:
        if p in [137, 106207]:
            continue
        obs = min((x for x in cov[p] if tuple(x[:3]) in choices), key=lambda x: x[-1])
        f = tuple(obs[:3])
        roots, upper = split(p, obs)
        for i, b in enumerate(beta()):
            t = bit(b, p)
            if t:
                wanted.setdefault((*f, i), {})[p] = (
                    t,
                    split_element(p, t, roots, upper),
                )
    for p in (137, 106207):
        f = ram if p == 137 else unram
        code, u = exceptional(p, "u")
        assert code == 1
        if p == 137:
            v, r = exceptional(p, "r")
        for i, b in enumerate(beta()):
            t = bit(b, p)
            if not t:
                continue
            if p == 106207:
                assert t == 1
            q = u if t == 1 else r if t == v else [a + b for a, b in zip(u, r)]
            wanted.setdefault((*f, i), {})[p] = (t, q)
    return wanted


def integers(rows):
    # Store coefficients of N*(1+sum e_v(z_v-1)).
    sizes = {
        p: max(remove(x.denominator, p)[1] for x in co) for p, (s, co) in rows.items()
    }
    mult = prod(mpz(p) ** h for p, h in sizes.items())
    global_mod = prod(mpz(p) ** (3 if p == 2 else 1) for p in sites if p not in rows)
    out = [mpz(0)] * 160
    for p, (s, co) in sorted(rows.items()):
        mod = mpz(p) ** (sizes[p] + (15 if p == 2 else 6))
        inv = invert(global_mod, mod)
        for j, y in enumerate(co):
            if not y and not out[j]:
                continue
            t = y * mult
            rr = t.numerator * invert(t.denominator, mod)
            out[j] += global_mod * ((rr - out[j]) * inv % mod)
        global_mod *= mod
    out = [x if 2 * x <= global_mod else x - global_mod for x in out]
    out[0] += mult
    return mult, [out[i : i + 32] for i in range(0, 160, 32)]


if __name__ == "__main__":
    targets = prescriptions()
    print(
        "number of elements",
        len(targets),
        "constraints",
        sum(map(len, targets.values())),
    )
    data = {}
    for f, records in sorted(targets.items()):
        den, co = integers(records)
        data["-".join(map(str, f))] = dict(
            scale=int(den),
            want={p: s for p, (s, u) in records.items()},
            x=[list(map(int, r)) for r in co],
        )
    Path("inputs.json").write_text(json.dumps(data, separators=(",", ":")) + "\n")
