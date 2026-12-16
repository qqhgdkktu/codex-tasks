"""Vertical contribution over each additional good prime in S with even weights."""

from common import *
from vertical import W, old, charts, here, model, factors
from normalized import correction
from functools import lru_cache
from gmpy2 import mpq
from itertools import chain


def co(v):
    return tuple((ZZ(t.numerator), ZZ(t.denominator)) for t in v)


@lru_cache(None)
def tables(m, i):
    out = []
    for (j, n, t, c), (j0, mu) in zip(factors(m, i), correction(m, i)):
        assert j0 == j
        out.append((j, n, t, [co(a) for a in c + tuple(mu)]))
    return out


@lru_cache(None)
def entries(m):
    return [[co(a) for a in row0] for row0 in model(m)[2]]


def good(p, m, b, I, h, prec=0, mask=0):
    assert p not in old and p > 2 and p in S and max(h) < 2
    K, r, A, z = get(m, p, b, prec)

    def emb(t):
        (x, d), (y, e) = t
        return K(x) / d + r * y / e

    R, J, ids, sc = layout(p, A, mask)
    assert I == J
    assert all(not a.valuation() % 2 for a in A) and len({w % p for w in W}) == 5
    if I:
        assert not R[1].valuation() % 2

    def v(a):
        if not I:
            assert a and a.precision_relative() > 5
            return int(a.valuation())
        t, u = a
        y = min(t.valuation(), u.valuation() + R[1].valuation() // 2)
        assert y + 5 < min(
            t.precision_absolute(), u.precision_absolute() + R[1].valuation() // 2
        )
        return int(y)

    def evalext(x, y, j):
        if not I:
            return x + y * sc[j]
        return (x, y * sc[j]) if ids[j] else (x + y * sc[j], K.zero())

    def times(a, j):
        if not I:
            return a * sc[j]
        t, u = a
        if ids[j]:
            return u * R[1] * sc[j], t * sc[j]
        return t * sc[j], u * sc[j]

    def plus(x, y):
        if not I:
            return x + y
        return x[0] + y[0], x[1] + y[1]

    # Check the four marked gamma valuations.
    for coeff in entries(m):
        y = K.zero() if not I else (K.zero(), K.zero())
        for j, c in enumerate(coeff):
            y = plus(y, evalext(K.zero(), emb(c), j))
        assert v(y) % 2 == 0
    tags = []
    for i in range(4):
        rr = [K(W[i] - q) for j, q in enumerate(W) if j != i]
        ext = None
        t = [(0, K.one())]
        for a in rr:
            if a.is_square():
                mask0, scale = 0, a.sqrt()
            elif I:
                mask0, scale = 1, (a / R[1]).sqrt()
            else:
                if ext is None:
                    ext = a
                mask0, scale = 1, (a / ext).sqrt()
            t.extend(
                [
                    (j ^ mask0, x * scale * ((R[1] if I else ext) if j & mask0 else 1))
                    for j, x in t
                ]
            )
        half = 0
        ordL = 0
        for j, n, k, c in tables(m, i):
            a, d, e, f, g, o = map(emb, c)
            X = evalext(a, d, j)
            Y = times(evalext(e, f, j), k)
            u = evalext(g, o, j)
            s, x = t[n]
            if not I and s:
                high = low = min(X.valuation(), Y.valuation() + x.valuation())
                assert high + 6 < min(
                    X.precision_absolute(), Y.precision_absolute() + x.valuation()
                )
            elif I:
                e, f = Y
                if s:
                    e, f = f * R[1], e
                high = v((X[0] + x * e, X[1] + x * f))
                low = v((X[0] - x * e, X[1] - x * f))
            else:
                high = v(X + x * Y)
                low = v(X - x * Y)
            if n.bit_count() % 2:
                half += int(high + low)
            ordL += int(high) + v(u)
        assert not half % 2
        tags.append(int((ordL + half // 2) % 2))
    return tags


def batch(ms, alt=0):
    start = time.monotonic()
    out = {}
    for m in ms:
        for p, mm, b, I, h in NEEDS:
            if mm != m or p in old or p < 3 or p not in S or max(h) >= 2:
                continue
            try:
                y = good(p, m, b, I, h, 100 if alt else 45)
            except Exception as ex:
                print("FAIL", p, m, b, I, flush=True)
                raise
            out[f"{p}-{m}-{b}"] = y
        dest = NOTES / f"good-{m}{'b' if alt else ''}.json"
        dest.write_text(
            json.dumps({k: v for k, v in out.items() if k.split("-")[1] == str(m)})
        )
        print("good", m, len(out), round(time.monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    batch(list(map(int, sys.argv[1:])), int(os.environ.get("ALT", "0")))
