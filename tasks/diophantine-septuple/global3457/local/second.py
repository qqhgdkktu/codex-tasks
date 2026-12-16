"""Global projector with one chosen local embedding per base field."""

import json
import pickle
import sys
import time
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile

from localpts import (
    CHARTS,
    OLD,
    Cube,
    T,
    W,
    ground,
    ll,
    lp,
    mat,
    mon,
    mul,
    projection,
    rad,
    rd,
    six,
    solvepoint,
    subset,
    zero,
)
from sage.all import QQ, ZZ, Qp, RealIntervalField, prod

sys.path.insert(0, str(T / "tower3457"))
from collections import defaultdict

import weights as wt
from functions import sign

PD = T / "tower3457/projectors"


def invlist(x, R):
    if len(x) == 1:
        return [1 / x[0]]
    n = len(x) // 2
    q = invlist(wt.norm(x, R), R)
    return wt.mult(x[:n], q, R) + [-v for v in wt.mult(x[n:], q, R)]


def rsqrt(x, R):
    if len(x) == 1:
        u = x[0]
        assert u and u.precision_relative() > 9
        return [u.sqrt()] if u.is_square() else None
    n = len(x) // 2
    if not any(x[n:]):
        y = rsqrt(x[:n], R)
        if y is not None:
            return y + [R[0] * 0] * n
        y = rsqrt([t / R[n] for t in x[:n]], R)
        return None if y is None else [R[0] * 0] * n + y
    d = rsqrt(wt.norm(x, R), R)
    if d is None:
        return
    for q in [1, -1]:
        y = [(a + q * b) / 2 for a, b in zip(x[:n], d)]
        if not any(y):
            continue
        t = rsqrt(y, R)
        if t is not None:
            u = [j / 2 for j in wt.mult(x[n:], invlist(t, R), R)]
            assert wt.mult(t + u, t + u, R) == x
            return t + u


class Sub:
    """Subfield of the radical algebra on a squareclass basis over K_v."""

    __slots__ = ("D", "v")

    def __init__(self, v, D):
        self.v = v
        self.D = D

    def __neg__(self):
        return Sub([-x for x in self.v], self.D)

    def __add__(self, y):
        if isinstance(y, Cube):
            return NotImplemented
        if isinstance(y, Sub):
            return Sub([a + b for a, b in zip(self.v, y.v)], self.D)
        return Sub([self.v[0] + y] + self.v[1:], self.D)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        if isinstance(y, Cube):
            return NotImplemented
        if isinstance(y, Sub):
            if len(self.v) == 2:
                a, b = self.v
                c, d = y.v
                return Sub([a * c + b * d * self.D[1], a * d + b * c], self.D)
            return Sub(wt.mult(self.v, y.v, self.D), self.D)
        return Sub([x * y for x in self.v], self.D)

    __rmul__ = __mul__

    def inv(self):
        return Sub(invlist(self.v, self.D), self.D)

    def __truediv__(self, y):
        if isinstance(y, Cube):
            return NotImplemented
        if isinstance(y, Sub):
            return self * y.inv()
        return Sub([x / y for x in self.v], self.D)

    def __rtruediv__(self, y):
        if isinstance(y, Cube):
            return NotImplemented
        return self.inv() * y

    def contains_zero(self):
        return not any(self.v)

    def __bool__(self):
        return any(self.v)


def rootlist(A, p):
    one = A[0] * 0 + 1
    D = [one]
    roots = []
    for v in A:
        for i, t in enumerate(D):
            u = v / t
            if not p:
                if u < 0:
                    continue
                assert u > 0
                z = u.sqrt()
            elif isinstance(u, Sub):
                x = rsqrt(u.v, u.D)
                if x is None:
                    continue
                z = Sub(x, u.D)
            else:
                assert u.precision_relative() > 8
                if not u.is_square():
                    continue
                z = u.sqrt()
            assert zero(z * z - u)
            roots.append(Cube(D, {i: z}))
            break
        else:
            roots.append(Cube(D, {len(D): one}))
            D.extend([t * v for t in D])
    return roots, D


def coeffs(row):
    return [tuple(map(QQ, v)) for v in row]


@lru_cache(None)
def cert(m, i):
    key = f"{m}-{i}"
    with ZipFile(PD / (key + ".zip")) as z:
        obj = json.loads(z.read("projector.json"))
    assert (obj["m"], obj["i"]) == (m, i)
    mu = rd(PD / "corrections" / (key + ".json"))
    assert len(mu) == len(obj["factors"])
    roots = [coeffs(c) for c in obj["roots"]]
    factors = [
        (M, N, P, coeffs(row + q)) for (M, N, P, *row), q in zip(obj["factors"], mu)
    ]
    return roots, factors


def pointdata(p, pt, m, vals):
    """Move from the joint auxiliary algebra into the marked local field."""
    l, r, _Y, _z = pt
    K = r.parent()
    if p:
        F = K if K.degree() == 1 else K.base_ring()
        branch = int(K.degree() == 1 and r != F([lp.d, lp.e][l]).sqrt())
    else:
        branch = int(r < 0)
    _wm, ar, R, Z, gamma, ids = vals
    A = rad(l, m, r)[:4]
    if p:
        D, idx, mask0, sc = wt.basis(A)
    else:
        assert all(t > 0 for t in A)
        D = [K.one()]
        idx = []
        mask0 = [0] * 16
        sc = mon([t.sqrt() for t in A], K.one())
    assert len(D) == len(ids)
    basis = mon([ar[j] for j in idx], Cube(ar[0].C, K.one()))
    table = [next(iter(y.v.items())) for y in basis]
    assert sorted(j for j, x in table) == ids

    def cv(t):
        assert all(zero(x) for j, x in t.v.items() if j not in ids)
        v = [t.v.get(j, K.zero()) / x for j, x in table]
        return Sub(v, D) if len(D) > 1 else v[0]

    E = [cv(x) for x in ar[:4]]
    one = cv(basis[0])
    M = mon(E, one)
    mask = 0
    for j, u in enumerate(E):
        y = (
            M[sum((1 << idx[k]) for k in range(len(idx)) if mask0[1 << j] >> k & 1)]
            * sc[1 << j]
        )
        if zero(u + y):
            mask |= 1 << j
        else:
            assert zero(u - y)
    assert all(not (mask >> i & 1) for i in idx)
    return (
        branch,
        mask,
        idx,
        D,
        M,
        list(map(cv, R)),
        list(map(cv, Z)),
        list(map(cv, gamma)),
    )


def g2(m, i, p, r, data, verify=True, alternate=False):
    """Evaluate the corrected character using Hilbert 90 or a direct projection."""
    _br, _mask, _idx, D, M, Y, z, al = data
    K = r.parent()
    js = [j for j in range(5) if i != j]
    dd = [W[i] - W[j] for j in js]
    roots, ds = rootlist(al[:4] + [M[0] * d for d in dd], p)
    one = Cube(ds, M[0])
    ra = roots[:4]
    ra.append(mul(ra, one))
    dr = roots[4:]
    beta = [x * y for x, y in zip(ra, z)]
    mu = [ra[i] * ra[k] for k in js]
    b, c, _u, _v = Y
    delta = b * b - c * 4
    t, A = mat(None, beta, Y, one)
    H = t[i] * mul([beta[i] + beta[j] - d for j, d in zip(js, dd)], one)

    def cl(L):
        ti = t[i]
        a = A
        eps = [False] * 5
        res = one
        for o, j in enumerate(js):
            if L >> o & 1:
                tj = t[j] if not eps[j] else t[j].inv() * delta
                sj = beta[j] if not eps[j] else -beta[j]
                si = beta[i] if not eps[i] else -beta[i]
                lj = si + sj - dd[o]
                res = res * a * delta / (ti * ti * ti * tj * lj)
                a = tj * (delta * delta) / a
                ti = ti.inv() * delta
                eps = [x if k == j else not x for k, x in enumerate(eps)]
        return res

    def val(pair):
        a, b = pair
        return K(a) + K(b) * r

    def dot(c):
        return sum(u * val(v) for u, v in zip(M, c))

    sc0, ff = cert(m, i)
    sc = [dot(c) for c in sc0]
    dmask = mon(dd, ZZ.one())
    dsrad = mon(dr, one)
    # w(M) = product(mu/s) * product(lambda^floor(k/2) * bar(L)^(k mod 2)).
    # kappa*w(*) = product(mu/s) * product(bar(L)*lambda^floor((|N|-1)/2)).
    factors = [one] * 16
    positive = [one] * 16
    lams = [M[0]] * 16
    corr = M[0]
    for x, N, P, c0 in ff:
        a, g, h, k, o, q = map(val, c0)
        V = M[x] * g + a
        Y1 = (M[x] * k + h) * M[P]
        C = M[x] * q + o
        L = one * V - dsrad[N] * Y1
        lam = V * V - Y1 * Y1 * dmask[N]
        factors[N] = factors[N] * L
        if alternate:
            positive[N] = positive[N] * (one * V + dsrad[N] * Y1)
        lams[N] = lams[N] * lam
        corr = corr * C
    if verify:
        for j, k in enumerate(js):
            assert zero(
                sc[j] * sc[j]
                - al[i] * al[k] * prod(lams[t] for t in range(1, 16) if t >> j & 1)
            )
    if alternate:
        # Directly form the four B_j operators, project a semilinear trace
        # and evaluate the trace form rather than using a Hilbert 90 factor.
        kap = one
        X = {}
        for n in range(1, 16):
            assert (positive[n] * factors[n] - lams[n]).zero()
            if n.bit_count() % 2 == 0:
                kap = kap * positive[n]
        for j in range(4):
            entry = sc[j] / prod(lams[t] for t in range(1, 16) if t >> j & 1)
            for q in range(0, 16, 2 << j):
                X[j, q] = (
                    mul(
                        [
                            (factors[n] if (q & n).bit_count() % 2 else positive[n])
                            for n in range(1, 16)
                            if n >> j & 1
                        ],
                        one,
                    )
                    * entry
                )
        GW, *_ = projection(i, ra, dr, beta, Y, t, A, one, (X, kap.inv()), corr)
        v0 = ground(GW)
        vals = v0.v if isinstance(v0, Sub) else [v0]
        if p == 2:
            return vals
        if p:
            return wt.oddclass(vals, D)
        assert v0 > 0 or v0 < 0
        return int(v0 < 0)
    unit = [a / b for a, b in zip(mu, sc)]
    G = H * mul(unit, one) * corr
    for N in range(1, 16):
        G = G * factors[N]
        if N.bit_count() > 2:
            G = G * lams[N]

    @lru_cache(None)
    def weight(mask):
        z = mul(subset(unit, mask), one)
        for N in range(1, 16):
            v = (N & mask).bit_count()
            if v & 1:
                z = z * factors[N]
            for _ in range(v // 2):
                z = z * lams[N]
        return z

    def change(sig, roots):
        return sum(
            1 << j for j, x in enumerate(roots) if sign(sig, next(iter(x.v))) < 0
        )

    tr = [one]
    for sig in range(1, len(ds)):
        L = change(sig, mu)
        mm = change(sig, dr)
        x = cl(L) * dsrad[L] * weight(mm).sign(sig)
        assert (G.sign(sig) - G * x * x).zero()
        tr.append(x)
    for k in range(len(ds)):
        b0 = sum(x * sign(k, sig) for sig, x in enumerate(tr))
        if b0.zero():
            continue
        g = G * b0 * b0 * ds[k]
        assert all(zero(v) for j, v in g.v.items() if j)
        g = g.v[0]
        assert not zero(g)
        vals = g.v if isinstance(g, Sub) else [g]
        if p == 2:
            return vals
        if p:
            return wt.oddclass(vals, D)
        assert g > 0 or g < 0
        return int(g < 0)
    raise ValueError("zero trace")


def additional(mid):
    """Primes left after removing the support already in the midnorm archive."""
    from math import gcd

    allowed = prod(ZZ(p) for p in mid["P"][1:])
    left = set()
    for c in mid["charts"]:
        for item in c["items"]:
            for x, y, t, z in item["terms"]:
                a = ZZ(gcd(ZZ(x), ZZ(y), ZZ(z))) * abs(ZZ(t))
                assert a
                while (g := a.gcd(allowed)) > 1:
                    a //= g
                if a != 1:
                    assert a.is_prime(proof=True)
                    left.add(int(a))
    assert len(left) == 58
    out = []
    for p in sorted(left):
        F = Qp(p, 40)
        if F(lp.d).is_square() or F(lp.e).is_square():
            out.append(p)
    assert len(out) == 31
    return out


def requests(extra):
    mid = rd(six / "midnorm.json")
    groups = {c["m"]: c for c in mid["charts"]}
    primes = additional(mid) if extra else [0] + mid["P"][1:]
    for l, m in CHARTS:
        H = [(ZZ(u["x"]), ZZ(u["y"])) for u in groups[m]["items"]]
        k = [lp.d, lp.e][l]
        norms = [x * x - k * y * y for x, y in H]
        for p in primes:
            if p not in OLD and all(n % p for n in norms):
                continue
            F = Qp(p, 320 if p == 2 else 115) if p else RealIntervalField(32000)
            K, r = lp.dual(p, F, k)
            for b, u in enumerate([r, -r] if K == F else [r]):
                zz = [x + y * u for x, y in H]
                if p:
                    assert all(x.precision_relative() > 12 for x in zz)
                    if p not in OLD and all(x.valuation() % 2 == 0 for x in zz):
                        continue
                    if p != 2 and all(x.is_square() for x in zz):
                        continue
                    _D, I, _ids, _sc = wt.basis(rad(l, m, u)[:4])
                else:
                    assert all(not x.contains_zero() for x in zz)
                    if all(x > 0 for x in zz):
                        continue
                    assert all(t > 0 for t in rad(l, m, u))
                    I = []
                yield int(p), m, b, I


def run(selection, high, output, extra):
    byplace = defaultdict(list)
    for p, m, b, idx in selection:
        byplace[p].append((m, b, idx))
    places, total, name = (
        (31, 59, "g-added.json") if extra else (287, 955, "g-values.json")
    )
    assert len(byplace) == places and sum(map(len, byplace.values())) == total
    result = {}
    count = 0
    for p, requests in byplace.items():
        t = time.monotonic()
        pts, _wv, vals = solvepoint(p, requests, high)
        result[str(p)] = {}
        for pt, row in zip(pts, vals):
            for m, values in row.items():
                data = pointdata(p, pt, m, values)
                branch0, mask, idx, D = data[:4]
                assert (m, branch0, idx) in requests
                res = [g2(m, i, p, pt[1], data, alternate=high) for i in range(4)]
                if p == 2:
                    with open(output / f"dyadic-{m}.pkl", "wb") as f:
                        pickle.dump((pt[1], D, res), f)
                    res = ["dyadic"] * 4
                result[str(p)].setdefault(str(m), []).append(
                    {"branch": branch0, "mask": mask, "basis": idx, "classes": res}
                )
                count += 1
        print(
            "place",
            p,
            "rows",
            len(requests),
            "cumulative",
            count,
            "time",
            round(time.monotonic() - t, 2),
            flush=True,
        )
        if len(result) % 5 == 0:
            (output / name).write_text(json.dumps(result))
    assert count == total
    (output / name).write_text(json.dumps(result))


if __name__ == "__main__":
    ll.install()
    for extra in [True, False]:
        run(requests(extra), bool(int(sys.argv[1])), Path(sys.argv[2]), extra)
