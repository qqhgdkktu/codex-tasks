"""Independent exact check, no imports from the project. Run in repository root with Sage Python."""

import json
from pathlib import Path

from sage.all import QQ, ZZ, PolynomialRing, prod

assert __debug__


def read(s):
    return json.loads(Path(s).read_text())


bse = "rank3457/certificates/"
res = "mixed3457/certificates/"
initial = read("rank3457/quadratic/twistpt.json")
aligned = read("rank3457/quadratic/aligned.json")
src = read(bse + "second.json")
raw = read(bse + src["certificate"]["companion_file"])["left_blocks"][0]
left = read("unbounded/genus2/certificates/fast_cert.json")
scales = read(bse + "e2.json")["representative"]
W = list(map(QQ, src["curve"]["quintic_roots"]))
assert src["curve"] == left["curve"]
assert raw["left_class"] == left["selmer"]["basis"][6]["coords"]
sxt = list(map(QQ, src["curve"]["sextuple"]))
aa = QQ(src["curve"]["quintic_scale"])
bb = QQ(src["curve"]["quintic_offset"])
assert all(w == bb + aa * sxt[5] * a / (a - sxt[5]) for a, w in zip(sxt, W))
d, e = (QQ(z["d"]) for z in initial)
assert (
    [d, e]
    == [aligned["d"], aligned["e"]]
    == [1098436142069635981366428916787371, 89952294226155368346789222741307353694]
)
assert all(not x.is_square() for x in (d, e, d * e))
P = PolynomialRing(QQ, "t")
t = P.gen()
L = P.quotient(t**4 - 2 * (d + e) * t**2 + (d - e) ** 2, "w")
w = L.gen()
a = (w + (d - e) / w) / 2
b = w - a
assert (a * a, b * b) == (d, e)


def decode(z):
    return sum(c * QQ(n) for c, n in zip([L.one(), a, b, a * b], z, strict=True))


bridge = read(res + "bridge.json")
assert bridge["sign"] == 1
alpha = []
for f, (info, root) in enumerate(zip(initial, [a, b])):

    def put(v, root=root):
        return L(QQ(v[0])) + root * QQ(v[1])

    q, y, A = ([put(z) for z in info[k]] for k in ["q", "y", "alpha"])

    def val(terms, q=q):
        return sum(QQ(z) * prod(v**j for v, j in zip(q, js)) for js, z in terms)

    assert not val(raw["kummer_terms"]) and any(q) and any(y)
    for i, ls in enumerate(raw["odd_product_terms"]):
        assert y[i // 6] * y[i % 6] == val(ls)
    for ff in raw["functions"]:
        if ff["hyperplane"] == 0:
            j = ff["torsion_index"]
            assert A[j] and A[j] * QQ(scales[j]) == val(ff["even_terms"]) + sum(
                yy * QQ(cc) for yy, cc in zip(y, ff["odd_coefficients"])
            )

    def unsub(z, root=root):  # odd and even parts in t
        r = z.lift()
        assert r[2] == 0
        coeff = r[3] / root.lift()[3]
        assert z == r[0] + root * coeff
        return r[0], coeff

    def sq(z, info=info):
        x, y = unsub(z)
        m = QQ(info["d"])
        n = x * x - m * y * y
        if not y:
            return x.is_square() or (x / m).is_square()
        if not n.is_square():
            return False
        return any(((x + h) / 2).is_square() for h in [n.sqrt(), -n.sqrt()])

    def indep(ar):
        return sum(
            sq(prod(v for j, v in enumerate(ar) if mask >> j & 1))
            for mask in range(1, 16)
        )

    assert indep(A) == 0
    A.append(prod(A))
    alpha.append(A)
    assert list(map(decode, bridge["points"][f]["alpha"])) == A
    for i in range(4):
        leaf = read(res + f"new{f}{i}.json")
        assert (leaf["field"], leaf["i"]) == (f, i)
        ids = [j for j in range(5) if i != j]
        coeff = [A[i] * A[j] for j in ids]
        assert indep(coeff) == 0
        accum = [put(x) ** 2 for x in leaf["scale"]]
        for mask, p, q, delta in leaf["factors"]:
            assert 1 <= mask <= 15
            js = [j for j in range(4) if mask >> j & 1]
            delta = QQ(delta)
            ld = delta / prod(W[i] - W[ids[j]] for j in js)
            assert ld > 0 and ld.is_square()
            norm = put(p) ** 2 - delta * put(q) ** 2
            assert norm
            for j in js:
                accum[j] *= norm
        assert coeff == accum
        print(
            f,
            i,
            len(leaf["factors"]),
            "norm check, square classes 15+15 OK",
            flush=True,
        )
B = PolynomialRing(L, "X")
X = B.gen()
F = prod(X - z for z in W)


def parse(data):
    u, v = (B(list(map(decode, data[k]))) for k in ["u", "v"])
    assert (
        u.degree() == 2
        and u.is_monic()
        and v.degree() < 2
        and (v * v - F) % u == 0
        and u[1] ** 2 != 4 * u[0]
    )
    assert all(u(z) for z in W)
    return u, v


def inverse(r, u):
    c = r % u
    s = B([c[0] - u[1] * c[1], -c[1]])
    v = (c * s) % u
    assert v.degree() == 0 and v[0]
    return s * (~v[0])


def add(P1, P2):
    u, v = P1
    r, s = P2
    if u == r:
        assert v == s
        g = ((F - v * v) // u) * inverse(2 * v, u)
    else:
        g = (s - v) * inverse(u, r)
    h = v + u * (g % r)
    assert h.degree() == 3
    h2 = h * h - F
    assert not h2 % (u * r)
    z = (h2 // (u * r)) * (~(h[3] ** 2))
    assert z.is_monic() and z.degree() == 2
    return z, (-h) % z


R, S = map(parse, bridge["points"])
D = parse(bridge)
for (u, v), tri in zip([R, S], aligned["U"]):
    p0, p1, p2 = map(QQ, tri)
    den = X - bb - aa * sxt[5]
    num = sxt[5] * (X - bb)
    g = p0 * num**2 + p1 * num * den + p2 * den**2
    assert g == g[2] * u
assert add(R, S) == add(D, D)
u, v = D
norm = v[0] ** 2 - u[1] * v[0] * v[1] + u[0] * v[1] ** 2
etas = list(map(decode, bridge["scale"]))
for k, z in enumerate(W):
    assert etas[k] ** 2 * alpha[1][k] == u(z) * alpha[0][k]
assert prod(etas) * alpha[1][4] == norm * alpha[0][4]
assert norm**2 == prod(u(z) for z in W)
print("bridge 2D=RA+RB, supports, 5 square and signed norm identities OK")


# Exact descent data. Check identities of lifts at one regular fiber.
# Both lifts of a given translation differ by a constant deck transformation.
def star(x):
    return x.lift()(b - a)


def bar(p):
    return B(list(map(star, p)))


def act(Y, Z, Q, H):
    u, v = Y
    g, h = Q
    assert u != g
    f = v + u * (((h - v) * inverse(u, g)) % g)
    assert f.degree() == 3 and all(f(w0) * u(w0) * g(w0) for w0 in W)
    return add(Y, Q), [
        q * t * f(w0) / (f[3] * u(w0) * g(w0)) for q, t, w0 in zip(Z, H, W)
    ]


def neg(Q, H):
    return (Q[0], -Q[1]), [Q[0](x) / t for x, t in zip(W, H)]


def cn(Q, H):
    return tuple(map(bar, Q)), list(map(star, H))


assert star(a) == -a and star(b) == b
assert bar(R[0]) == R[0] and bar(R[1]) == -R[1]
assert tuple(map(bar, S)) == S
Dbar, ebar = cn(D, etas)
shift = read(res + "shift.json")
etaA = list(map(decode, shift))
assert all(z[2:] == ["0", "0"] for z in shift)
assert all(
    h * star(h) == R[0](x) and h * h * star(ab) == R[0](x) * ab
    for x, h, ab in zip(W, etaA, alpha[0])
)
assert prod(etaA) == R[0].resultant(R[1]) * alpha[0][-1] / star(alpha[0][-1])
Y = add(R, (S[0], -S[1]))
assert all(Y[0](x) for x in W)
# Formal units compare multipliers on all actual geometric lifts.
test = (Y, [L.one()] * 5)
assert act(*act(*test, D, etas), *neg(D, etas)) == test
Y1 = act(*test, R, etaA)
assert act(*act(*test, D, etas), *neg(Dbar, ebar)) == Y1
assert act(*Y1, *cn(R, etaA)) == test
print("Descent: inverse, conjugate transition and cocycle checked on a regular fiber")
bad = [-x if j < 2 else x for j, x in enumerate(etaA)]
assert prod(bad) == prod(etaA) and [x**2 for x in bad] == [x**2 for x in etaA]
assert act(*test, R, bad) != Y1
print(
    "Negative control: two wrong signs preserve all squares and the product but fail descent"
)
# Support of the unramified Kummer data.
from sage.all import gcd

primes = list(map(ZZ, left["selmer"]["support"]))
assert 2 in primes and len(primes) == len(set(primes)) == 72


def outside(z, P):
    n = abs(ZZ(z))
    assert n
    for p in P:
        if n % p == 0:
            n = n.prime_to_m_part(p)
    return n


for j, x in enumerate(W):
    assert x.denominator() == 1
    for z in W[:j]:
        assert outside(x - z, primes) == 1
for n, info in zip((ZZ(d), ZZ(e)), initial):
    assert n.is_squarefree()
    for x, y in info["alpha"]:
        x, y = QQ(x), QQ(y)
        assert all(
            (x * x - n * y * y).valuation(p) == 0 for p in n.prime_divisors() if p != 2
        )
        h = QQ(
            gcd(x.numerator() * y.denominator(), y.numerator() * x.denominator())
        ) / (x.denominator() * y.denominator())
        for r0 in [h, x * x - n * y * y]:
            assert outside(
                r0.numerator() * r0.denominator(), primes + n.prime_divisors()
            ).is_square()
assert gcd(ZZ(d), ZZ(e)) == 1
for i, x in enumerate(W):
    assert (R[0](x) / QQ(left["selmer"]["basis"][6]["coords"][i])).lift().degree() == 0
    assert QQ(
        (R[0](x) / QQ(left["selmer"]["basis"][6]["coords"][i])).lift()[0]
    ).is_square()
print("Support outside the 72 primes and identification with epsilon_2 checked")
