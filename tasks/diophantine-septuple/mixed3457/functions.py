"""Evaluate the eight descent functions by their local square classes."""

import json

from sage.all import QQ, ZZ, lcm, prod

from localpoints import DATA, W, alpha_at, nrm, source, zero


def subset(v, m):
    return [a for i, a in enumerate(v) if m >> i & 1]


def prodm(v, m):
    return prod(subset(v, m))


def sign(m, t):
    return -1 if (int(m & t)).bit_count() % 2 else 1


def getfac(l, i):
    obj = json.loads((DATA / f"new{l}{i}.json").read_text())
    den = ZZ(1)
    J = [j for j in range(5) if j != i]
    dd = [W[i] - W[j] for j in J]
    factors = []
    for m, x, y, d0 in obj["factors"]:
        a, b = map(QQ, x)
        u, v = map(QQ, y)
        d0 = ZZ(d0)
        den *= lcm([a.denominator(), b.denominator(), u.denominator(), v.denominator()])
        z = (QQ(d0) / prodm(dd, m)).sqrt()
        factors.append((m, a, b, u * z, v * z))
    return den, dd, factors, [list(map(QQ, h)) for h in obj["scale"]]


fac = {(l, i): getfac(l, i) for l in range(2) for i in range(4)}


class Cube:
    """Coefficients of a local multiquadratic field keyed by radical masks."""

    def __eq__(self, y):
        return (self - y).zero()

    def __rtruediv__(self, y):
        return self.inv() * y

    def __init__(self, C, q):
        self.C = C
        self.v = q if type(q) == dict else {0: q}

    def norm(self):
        return self.v[0]

    def __mul__(self, y):
        if not isinstance(y, Cube):
            return Cube(self.C, {i: a * y for i, a in self.v.items()})
        z = {}
        for i, a in self.v.items():
            for j, b in y.v.items():
                u = a * b
                if i & j:
                    u *= self.C[i & j]
                if i ^ j in z:
                    z[i ^ j] += u
                else:
                    z[i ^ j] = u
        return Cube(self.C, z)

    __rmul__ = __mul__

    def __truediv__(self, y):
        if isinstance(y, Cube):
            return self * y.inv()
        return Cube(self.C, {i: a / y for i, a in self.v.items()})

    def sign(self, m):
        return Cube(self.C, {i: sign(i, m) * x for i, x in self.v.items()})

    def __neg__(self):
        return self * (-1)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __add__(self, y):
        z = self.v.copy()
        for i, x in y.v.items() if isinstance(y, Cube) else [(0, y)]:
            if i in z:
                z[i] += x
            else:
                z[i] = x
        return Cube(self.C, z)

    __radd__ = __add__

    def inv(self):
        if len(self.v) == 1:
            k, a = next(iter(self.v.items()))
            return Cube(self.C, {k: 1 / (a * self.C[k])})
        b = 1 << (max(self.v).bit_length() - 1)
        t = self.sign(b)
        z = self * t
        q = Cube(self.C, {i: x for i, x in z.v.items() if not (i & b)})
        return t * q.inv()

    def zero(self):
        return all(zero(x) for x in self.v.values())

    def __repr__(self):
        return str([(a, b.valuation()) for a, b in self.v.items()])


def mul(v, one):
    r = one
    for x in v:
        r = r * x
    return r


def gens(F, numbers, real=False):
    """Build independent local square roots, expressing dependent ones in the same basis."""
    D = [F(1)]
    result = []
    for n in numbers:
        for i, d0 in enumerate(D):
            q = F(n) / d0
            if real and q > 0 or not real and q.is_square():
                result.append(Cube(D, {i: q.sqrt()}))
                break
        else:
            result.append(Cube(D, {len(D): F(1)}))
            D.extend([t * n for t in D])
    return result, D


def evaluate(inp, i, real=False, verify=True):
    l, r, Y, z = inp
    F = r.parent()
    al = alpha_at(l, r)
    den, dd, fac0, sc = fac[l, i]
    J = [j for j in range(5) if j != i]
    roots, D = gens(F, al[:4] + list(map(F, dd)), real)
    O = Cube(D, F(1))
    ra = roots[:4]
    ra.append(mul(ra, O))
    R = roots[4:]
    beta = [x * y for x, y in zip(ra, z)]
    mu = [ra[i] * ra[k] for k in J]

    def rootmask(L):
        return next(iter(L.v))

    Aidx = [rootmask(m) for m in mu]
    Bidx = [rootmask(m) for m in R]

    def action(m, Q):
        return sum(1 << j for j, x in enumerate(Q) if sign(m, x) < 0)

    b, c, u, v = Y
    delta = b * b - 4 * c
    tt = [q * 2 + (b - 2 * w) for w, q in zip(W, beta)]
    ll = [beta[i] + beta[j] - d0 for j, d0 in zip(J, dd)]
    H = tt[i] * mul(ll, O)
    h, k = O * 0, O
    for w, q in zip(W, beta):
        h, k = h * (q + (b - w)) + k, k * (q - w) - h * c
    A = (k * (b * u + v) + h * (u * c)) / nrm(Y)
    if verify:
        assert (A * A - mul(tt, O)).zero()
        assert (A * u - h).zero()

    # Track changes of sign in the functions c_j.
    def cl(L):
        ti = tt[i]
        a = A
        eps = [False] * 5
        res = O
        for o, j in enumerate(J):
            if L >> o & 1:
                tj = tt[j] if not eps[j] else tt[j].inv() * delta
                sj = beta[j] if not eps[j] else -beta[j]
                si = beta[i] if not eps[i] else -beta[i]
                lj = si + sj - dd[o]
                res = res * a * delta / (ti * ti * ti * tj * lj)
                a = tj * (delta * delta) / a
                ti = ti.inv() * delta
                eps = [x if k == j else not x for k, x in enumerate(eps)]
        return res

    bm = [
        (m, O * (a + r * g), mul(subset(R, m), O) * (u + r * v))
        for m, a, g, u, v in fac0
    ]
    kk = mul([x + y for m, x, y in bm if m.bit_count() % 2 == 0], O).inv()

    def weight(M):
        """Coordinate of the eigenvector at the embedding indexed by M."""
        den = O
        L = 0
        for j in range(4):
            if M >> j & 1:
                den = den * (sc[j][0] + sc[j][1] * r)
                for m, x, y in bm:
                    if m >> j & 1:
                        den = den * (x + y * sign(m, L))
                L |= 1 << j
        return mul(subset(mu, M), O) / den

    G = H * kk * weight(15) * den
    tr = []
    for sig in range(len(D)):
        L = action(sig, Aidx)
        M = action(sig, Bidx)
        n = cl(L) * mul(subset(R, L), O) * weight(M).sign(sig)
        if verify:
            assert (G.sign(sig) - G * n * n).zero(), (l, i, L, M, sig)
        tr.append(n)
    # Hilbert 90. Try each basis element in the twisted trace.
    for k in range(len(D)):
        b0 = O * 0
        for sig, x in enumerate(tr):
            b0 += x * sign(k, sig)
        if b0.zero():
            continue
        b0 = b0 * Cube(D, {k: F(1)})
        g = G * b0 * b0
        assert all(zero(q) for j, q in g.v.items() if j), (l, i)
        if zero(g.norm()):
            continue
        return g.norm()
    raise ValueError("zero")


def uu(l, j, r):
    a, b, *_ = source["witnesses"][j][4 + l]
    return a + r * b


def hs(a, b):
    K = a.parent()
    p = K.prime()
    assert p != 2 and a and b
    x, y = int(a.valuation() % 2), int(b.valuation() % 2)
    return (-1) ** int(
        bool(
            (y and not a.unit_part().is_square())
            ^ (x and not b.unit_part().is_square())
            ^ (x and y and (int(K.residue_field().order()) % 4 == 3))
        )
    )
