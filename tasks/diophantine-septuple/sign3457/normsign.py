"""Factor the product of two conjugate projector coefficients over the quadratic base."""

import json
import pickle
import sys
import time
from collections import defaultdict

from gmpy2 import is_square, isqrt, lcm, legendre, mpq, mpz
from vertical import W, factors, here, model, pair, read

sys.set_int_max_str_digits(0)
start = time.monotonic()


def log(*a):
    print(round(time.monotonic() - start, 2), *a, flush=True)


def par(m):
    return int(m).bit_count() % 2


def sg(m):
    return 1 - 2 * par(m)


Z = mpz(0), mpz(0)
O = mpz(1), mpz(0)


def mul(x, y):
    a, b = x
    c, d = y
    return a * c + k * (b * d), a * d + b * c


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[0], -x[1]


def bar(x):
    return x[0], -x[1]


def scale(x, t):
    return x[0] * t, x[1] * t


def nm(x):
    a, b = x
    return a * a - k * (b * b)


def inv(x):
    return scale(bar(x), mpq(1) / nm(x))


def divide(x, y):
    return mul(x, inv(y))


def den(x):
    return lcm(x[0].denominator, x[1].denominator)


def sq(x):
    return mul(x, x)


def rootq(x):
    if x < 0 or not is_square(x.numerator) or not is_square(x.denominator):
        return
    return mpq(isqrt(x.numerator), isqrt(x.denominator))


def rootk(u):
    a, b = u
    if not b:
        w = rootq(a)
        if w is not None:
            return w, Z[0]
        w = rootq(mpq(a) / k)
        if w is not None:
            return Z[0], w
        return
    d = rootq(nm(u))
    if d is None:
        return
    for q in [d, -d]:
        x = rootq((a + q) * mpq(1, 2))
        if x:
            y = b / (2 * x)
            assert sq((x, y)) == u
            return x, y


def mon(A):
    R = [O]
    for a in A:
        R += [mul(x, a) for x in R]
    return R


def poly(x, y):
    z = {}
    for a, u in x.items():
        for b, v in y.items():
            t = mul(u, v)
            if a & b:
                t = mul(t, R[a & b])
            z[a ^ b] = add(z.get(a ^ b, Z), t)
    return {a: u for a, u in z.items() if u != Z}


def flip(x, t):
    return {a: scale(u, sg(a & t)) for a, u in x.items()}


def con(x):
    return {0: x}


def sumv(*xs):
    z = {}
    for n, x in xs:
        z[n] = add(z.get(n, Z), x)
    return {a: v for a, v in z.items() if v != Z}


def quad(x):
    assert len(x) <= 2, x.keys()
    m = next((m for m in x if m), 0)
    assert not m or set(x) <= {0, m}, x.keys()
    return m, x.get(0, Z), x.get(m, Z) if m else Z


def qnorm(x):
    m, a, b = quad(x)
    return add(sq(a), neg(mul(R[m], sq(b))))


def qinv(x):
    if len(x) > 2:
        v = flip(x, 1 << (max(x).bit_length() - 1))
        return poly(v, qinv(poly(x, v)))
    m, a, b = quad(x)
    if not m:
        return {0: inv(a)}
    z = inv(qnorm(x))
    return sumv((0, mul(a, z)), (m, mul(neg(b), z)))


def nbits(a):
    return max(max(x.numerator.bit_length(), x.denominator.bit_length()) for x in a)


def multree(vals):
    def pack(v):
        d = den(v)
        return (tuple(mpz(t * d) for t in v), d)

    def go(U):
        if len(U) == 1:
            return U[0]
        j = len(U) // 2
        a, b = go(U[:j])
        c, d = go(U[j:])
        return mul(a, c), b * d

    if not vals:
        return O
    a, b = go(list(map(pack, vals)))
    return tuple(mpq(v, b) for v in a)


def setup(m, i):
    global k, R, ds, js, al, rg
    k, al, C, H = model(m)
    k = mpz(k)
    js = [j for j in range(5) if j != i]
    ds = [mpz(W[i] - W[j]) for j in js]
    rg = al + [(d, mpz(0)) for d in ds]
    if m == 34:
        rg += [neg(O)]
    R = mon(rg)


def chars():
    # Small characters only suggest the monomial. Check the exact square afterwards.
    from gmpy2 import next_prime

    p = 7000
    U = []
    for _ in range(500):
        p = int(next_prime(p))
        if legendre(k, p) != 1 or p % 4 != 3:
            continue
        r = pow(int(k), (p + 1) // 4, p)

        def ev(a):
            return int((a[0] + a[1] * r).numerator * (a[0] + a[1] * r).denominator % p)

        vals = [int(legendre(ev(a), p)) for a in rg]
        if all(vals):
            U.append((p, r))
            if len(U) == 31:
                break

    def V(a):
        out = 0
        for j, (p, r) in enumerate(U):
            x = a[0] + a[1] * r
            b = legendre(x.numerator * x.denominator, p)
            if not b:
                return None
            out |= int(b < 0) << j
        return out

    L = {V(a): j for j, a in enumerate(R)}
    assert len(L) == len(R)

    def rt(z):
        key = V(z)
        if key is not None and key not in L:
            raise ValueError(("class not in span", key))
        candidates = [L[key]] if key is not None else range(len(R))
        for j in candidates:
            h = rootk(divide(z, R[j]))
            if h:
                return j, h
        raise ValueError("not a square")

    return rt


def build(m, i, t):
    setup(m, i)
    rt = chars()
    side = defaultdict(list)
    known = []
    L = []

    def append(v, n=1):
        if n < 0:
            return append(qinv(v), -n)
        known.extend([v] * (n // 2))
        if n % 2:
            side[quad(v)[0]].append(v)

    def take(v, n=1):
        vs = flip(v, t)
        if v == vs:
            known.extend([v if n > 0 else qinv(v)] * abs(n))
        else:
            append(poly(v, vs), n)

    cc = [
        list(map(pair, q))
        for q in json.loads((here / f"corrections/{m}-{i}.json").read_text())
    ]
    for (x, N, P, (a, b, c, d)), (e, f) in zip(factors(m, i), cc, strict=True):
        h = P | (N << 4)
        z = sumv((0, a), (x, b), (h, neg(c)), (h ^ x, neg(mul(d, R[x & h]))))
        lam = poly(z, flip(z, 16 << ((N & -N).bit_length() - 1)))
        assert set(lam) <= {0, x}
        take(sumv((0, e), (x, f)))
        take(z)
        j = N.bit_count()
        if not par(x & t):
            append(lam, 2 * int(j >= 3) - j)

        else:
            n = poly(lam, flip(lam, t))
            assert set(n) == {0}
            L += [n[0]] * j
            if j >= 3:
                append(n)
    log("nfactors", len(L), [len(v) for v in side.values()])
    # Norm of product of the four scales divided by gamma_i gamma_4.
    eta2 = multree(L)
    E, B = rt(eta2)
    assert mul(sq(B), R[E]) == eta2
    log("square of the scale product", m, i, t, E, nbits(B))
    append({E: B}, -1)
    for M, N, *args in read(f"global3457/factors/{m}-{i}.json"):
        a, b, c, d = map(pair, args)
        take(sumv((0, a), (M, b), (N, c), (M ^ N, mul(d, R[M & N]))), -1)
    # Half of T_a, U(w_i) up to a square.  T from the Weil matrix.
    mask = t ^ (15 if par(t) else 0)
    abc = [j for j in range(4) if mask >> j & 1]
    if len(abc) > 2:
        abc = [j for j in range(5) if j not in abc]
    for a in abc:
        if a == i:
            append({240: O})
        else:
            e = js.index(a)
            for j in range(4):
                if e == j:
                    continue
                # (1+x) = (1+y)/2 * ((1+x+y)/(1+y))^2 for x^2+y^2=1.
                append(
                    {
                        0: scale(O, mpq(1, 2)),
                        ((1 << e) | (1 << j)) << 4: scale(O, mpq(1, 2 * ds[e])),
                    }
                )
    log("torsion", abc, "known", len(known))

    def comb(vals):
        if len(vals) < 2:
            return vals[0]
        j = len(vals) // 2
        return poly(comb(vals[:j]), comb(vals[j:]))

    rows = {u: comb(q) for u, q in side.items()}
    log("quadratic factors", len(rows))
    return rows, known, abc, (E, B)


if __name__ == "__main__":
    m, i, t = map(int, sys.argv[1:4])
    X = build(m, i, t)
    pickle.dump(X, open(f"n{m}-{i}-{t}.pkl", "wb"))
