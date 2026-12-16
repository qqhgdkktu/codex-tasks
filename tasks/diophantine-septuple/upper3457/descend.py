"""Descent to the degree-32 field, and upper Kummer radicands."""

from place import D, rd, proj, chart, prep, row, ZZ, memo, Qp
from projector import special
from mq import mpz, gcd, isqrt, is_square, quo, scale, add, sub, integral, Tower
import time
from pathlib import Path
from gmpy2 import remove

support = rd("unbounded/genus2/certificates/fast_cert.json")["selmer"]["support"]


@memo(None)
def cut_primes():
    ps = set(support) | {83}
    for d in D.values():
        ps.update(int(p) for p, e in ZZ(d).factor())
    return sorted(ps)


def simplify(x):
    k = gcd(*x)
    assert k
    rest = k
    for p in cut_primes():
        if rest % p == 0:
            rest, j = remove(rest, p)
            if j % 2:
                k //= p
    if not is_square(rest):
        k //= rest
    t = isqrt(k)
    assert t * t == k
    return quo(x, k)


def parity83(l, a, G):
    # The monomial basis is étale after removing the even valuations of a.
    F = Qp(83, 100)
    assert l and D[l] % 83 and D[0] % 83 == 0 and 83 not in support

    def val(x, y, u):
        if not x and not y:
            return 10**8
        if u is None:
            return min(int(remove(t, 83)[1]) for t in (x, y) if t)
        z = F(int(x)) + u * F(int(y))
        assert z and z.precision_relative() > 12
        return int(z.valuation())

    roots = [None]
    if F(D[l]).is_square():
        u = F(D[l]).sqrt()
        roots = [u, -u]
    parities = []
    for u in roots:
        xs = [val(mpz(x), mpz(y), u) for x, y in a]
        assert all(t % 2 == 0 for t in xs)
        parities.append(
            min(
                val(G[2 * h], G[2 * h + 1], u)
                + sum(v // 2 for j, v in enumerate(xs) if h >> j & 1)
                for h in range(16)
            )
            % 2
        )
    assert len(set(parities)) == 1
    return parities[0]


def extract(l, m, i):
    a, Y, Z = chart(l, m)
    g = special(l, m, i)
    K, F, r, s, B, H = prep(l)
    T = Tower(D[l], a)
    if not l:
        return simplify(integral([v for t in g for v in t.list()])), 0
    P = [proj(l, K, x) for x in g]
    assert all(
        x == p[0][0] + p[0][1] * r + s * (p[1][0] + p[1][1] * r) for x, p in zip(g, P)
    )
    X = simplify(integral([u for j in (0, 1) for pair in P for u in pair[j].list()]))
    A, Q = X[:32], X[32:]
    V = sub(T.sq(A), scale(T.sq(Q), D[0]))
    assert any(Q) and any(V)
    R = T.sqrt(V)
    assert R, (l, m, i, "square root")
    U, d = R
    assert T.sq(U) == scale(V, d * d)
    G = scale(add(scale(A, d), U), 2 * d)
    bit = parity83(l, a, G)
    return simplify(scale(G, D[0] ** bit)), bit


def make(l, m):
    start = time.monotonic()
    a, _, _ = chart(l, m)
    g, bits = zip(*(extract(l, m, i) for i in range(4)))
    res = {
        "l": l,
        "m": m,
        "d": D[l],
        "a": [list(map(int, t)) for t in a],
        "bits": list(bits),
        "g": [[v.digits(16) for v in c] for c in g],
        "twist": list(map(int, row(16)[:4])),
    }
    print(
        "model",
        l,
        m,
        "".join(map(str, bits)),
        [max(t.bit_length() for t in col) for col in g],
        round(time.monotonic() - start, 2),
        flush=True,
    )
    return res


if __name__ == "__main__":
    import sys, json

    for arg in sys.argv[1:]:
        l, m = map(int, arg.split("-"))
        res = make(l, m)
        Path(f"data/{l}-{m}.json").write_text(
            json.dumps(res, sort_keys=True, separators=(",", ":")) + "\n"
        )
