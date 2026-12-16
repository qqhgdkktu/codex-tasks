"""Direct finite-field check of the split-place character arrays.

Usage: Sage's python -B audit_signs.py TASK_ROOT SIGN_DIRECTORY [MASK ...]
No import of the sign generator or reconstruction code. The comparison uses
the matrix projectors and trace forms over Sage finite fields.
"""

from pathlib import Path
from sage.all import ZZ, GF, PolynomialRing
from itertools import product
from math import prod, isqrt
from zipfile import ZipFile
from gmpy2 import mpq, legendre
from collections import Counter
import json, sys, time

if not __debug__:
    raise SystemExit("Enable assertions")
ROOT = Path(sys.argv[1])
INPUT = Path(sys.argv[2])
MS = (47, 50, 38, 34, 37, 43, 42)


def read(path):
    return json.loads(Path(path).read_text())


rawW = tuple(
    map(
        int,
        read(ROOT / "unbounded/genus2/certificates/fast_cert.json")["curve"][
            "quintic_roots"
        ],
    )
)
marks = read(ROOT / "sixteen3457/data/factors.json")


def load(m, i):
    l = int(m not in MS[:3])
    source = read(ROOT / f"mixed3457/certificates/new{l}{i}.json")
    mark = marks[str(m)][i]
    initial = source["factors"] + [
        [n, [x, 0], [y, 0], d] for n, x, y, d, _ in mark["factors"]
    ]
    scales = list(zip(source["scale"], mark["scales"]))
    with ZipFile(ROOT / f"tower3457/projectors/{m}-{i}.zip") as ar:
        second = json.loads(ar.read("projector.json"))
    corr = read(ROOT / f"tower3457/projectors/corrections/{m}-{i}.json")
    assert len(second["factors"]) == len(corr)
    return initial, scales, second, corr


def select(L, m):
    return [v for i, v in enumerate(L) if m >> i & 1]


def mon(L):
    a = [L[0].parent()(1)]
    for x in L:
        a = a + [x * y for y in a]
    return a


def par(m):
    return -1 if m.bit_count() % 2 else 1


class Direct:
    def __init__(self, m, sample, model, data):
        p, t, roots, dst = sample
        assert p % 4 == 3
        self.p = p
        self.t = t
        self.dst = dst
        self.F = F = GF(p)
        L = PolynomialRing(F, "v")
        v = L.gen()
        # -1 is a nonsquare since p = 3 mod 4.
        self.K = K = GF(p * p, name="j", modulus=v**2 + 1)
        self.x = X = PolynomialRing(K, "x").gen()
        self.W = W = list(map(K, rawW))
        self.curve = prod(X - w for w in W)
        self.ar = list(map(K, roots))
        self.ar.append(prod(self.ar))
        self.monomials = [
            mon([u * par((1 << j) & s) for j, u in enumerate(self.ar[:4])])
            for s in range(16)
        ]
        self.gammas = []
        coords = [list(map(self.embed, col)) for col in model]
        for s in range(16):
            vals = [sum(x * y for x, y in zip(co, self.monomials[s])) for co in coords]
            self.gammas.append(vals + [prod(vals)])
        self.data = [self.prepare(i, d) for i, d in enumerate(data)]

    def val(self, v):
        h = mpq(v)
        return self.K(int(h.numerator % self.p)) / int(h.denominator % self.p)

    def embed(self, v):
        return self.val(v[0]) + self.t * self.val(v[1])

    def chosen_root(self, a):
        # Match the convention only for the initial four beta coordinates.
        assert a**self.p == a and a
        if a ** ((self.p - 1) // 2) == 1:
            return a ** ((self.p + 1) // 4)
        return self.K.gen() * (-a) ** ((self.p + 1) // 4)

    def geometric(self, U, V, betas, i, roots):
        """Recompute all 16 signed C values by polynomial reduction."""
        W = self.W
        b, c = -U[1], U[0]
        delta = b * b - 4 * c
        J = [j for j in range(5) if i != j]
        assert all(z * z == U(w) for z, w in zip(betas, W))
        assert prod(betas) == U.resultant(V)
        assert not (self.curve - V * V) % U

        def pieces(M):
            ch = select(J, M)
            bb = [z * (-1) ** (len(ch) - int(k in ch)) for k, z in enumerate(betas)]
            tt = [b - 2 * w + 2 * z for w, z in zip(W, bb)]
            E = [bb[i] + bb[k] + W[k] - W[i] for k in J]
            return bb, tt, E

        _, tt, E = pieces(0)
        H = tt[i] * prod(E)
        assert H
        vinv = V.inverse_mod(U)
        C = [self.K.one()]
        for n in range(1, 16):
            j = n.bit_length() - 1
            prev = n ^ (1 << j)
            bb, tt, E = pieces(prev)
            A = (prod(self.x - w + z for w, z in zip(W, bb)) * vinv) % U
            assert not A[1] and A[0] * A[0] == prod(tt)
            f = delta * A[0] / (tt[i] ** 3 * tt[J[j]] * E[j])
            C.append(C[prev] * f * roots[j])
        summands = [sum(par(r & n) * x for n, x in enumerate(C)) for r in range(16)]
        return H, summands

    def shape(self, roots, facts, sc):
        """Matrices X_j on the 16 split signs, stored by their nonzero entries."""
        K = self.K
        kap = [K.one() for _ in range(16)]
        BM = [[z for _ in range(16)] for z in sc]
        RR = mon(roots)
        for n, A, B in facts:
            Z = B * RR[n]
            L = (A + Z, A - Z)
            assert all(L)
            for s in range(16):
                f = L[(n & s).bit_count() % 2]
                if n.bit_count() % 2 == 0:
                    kap[s] /= f
                for j in range(4):
                    if n >> j & 1:
                        BM[j][s] *= f
        return BM, kap

    def prepare(self, i, record):
        first, sc, second, corr = record
        J = [j for j in range(5) if j != i]
        D = [rawW[i] - rawW[j] for j in J]
        # Independent choices of auxiliary radical signs.
        roots = [(-1) ** j * self.K(d).sqrt() for j, d in enumerate(D)]
        factors = []
        for n, a, b, r in first:
            ratio = mpq(r) / prod(select(D, n))
            h = mpq(isqrt(ratio.numerator), isqrt(ratio.denominator))
            assert h * h == ratio
            factors.append((n, self.embed(a), self.embed(b) * self.val(h)))
        coeff = [self.embed(a) * self.val(b) for a, b in sc]
        first_maps = self.shape(roots, factors, coeff)
        scales = [list(map(self.embed, col)) for col in second["roots"]]
        records = [
            (M, N, P, *map(self.embed, co), *map(self.embed, mu))
            for (M, N, P, *co), mu in zip(second["factors"], corr)
        ]
        return J, roots, first_maps, scales, records

    def project(self, maps, mu, vec):
        B, kap = maps
        v = vec[:]
        for j in [3, 2, 1, 0]:
            v = [(v[h] + B[j][h] * v[h ^ (1 << j)] / mu[j]) / 2 for h in range(16)]
        assert v[0] and all(
            B[j][h] * v[h ^ (1 << j)] == mu[j] * v[h]
            for j in range(4)
            for h in range(16)
        )
        q = sum(kap[s] * v[s] * v[s ^ 15] for s in range(16))
        assert q
        return v, q

    def start(self, seed):
        p = self.p
        target = tuple(x ** ((p - 1) // 2) for x in self.gammas[0][:4])
        points = []
        for n in range(seed, seed + 1000):
            x = self.K(n)
            q = self.curve(x)
            if not q or q ** ((p - 1) // 2) != 1:
                continue
            y = q ** ((p + 1) // 4)
            sym = tuple((x - w) ** ((p - 1) // 2) for w in self.W[:4])
            need = tuple(a * b for a, b in zip(target, sym))
            for z, t, bits in reversed(points):
                if bits == need:
                    u = (self.x - x) * (self.x - z)
                    v = y + (self.x - x) * (y - t) / (x - z)
                    return u, v
            points.append((x, y, sym))
        raise ArithmeticError

    def addbranch(self, R, w):
        u, v = R
        f = v - u * v(w) / u(w)
        U, r = (f * f - self.curve).quo_rem(u * (self.x - w))
        assert not r
        U = U.monic()
        return U, (-f) % U

    def tangent(self, R):
        u, v = R
        s, r = (self.curve - v * v).quo_rem(u)
        assert not r
        f = v + u * ((s * (2 * v).inverse_mod(u)) % u)
        U, r = (f * f - self.curve).quo_rem(u * u)
        assert not r and f[3]
        U = U.monic()
        B = [f(w) / (f[3] * u(w)) for w in self.W]
        return U, (-f) % U, B, f[3]

    def points(self, seed):
        R = [self.start(seed)]
        for j in range(4):
            R = R + [self.addbranch(self.addbranch(t, self.W[j]), self.W[4]) for t in R]
        A = list(map(self.tangent, R))
        U, V, B, _ = A[0]
        Z = [[] for _ in range(16)]
        for i in range(4):
            J, roots, first_maps, _, _ = self.data[i]
            const = []
            G = []
            vals = []
            for s, ((u, v), (U1, V1, bs, h)) in enumerate(zip(R, A)):
                assert U == U1 and V == V1
                signs = [s >> j & 1 for j in range(4)] + [s.bit_count() % 2]
                assert all(x == (-1) ** e * y for x, y, e in zip(bs, B, signs))
                aa = [x * (-1) ** e for x, e in zip(self.ar, signs)]
                mu = [aa[i] * aa[j] for j in J]
                H, vec = self.geometric(U, V, bs, i, roots)
                Pv, qv = self.project(first_maps, mu, vec)
                P1, q1 = self.project(first_maps, mu, [self.K.one()] * 16)
                d = h * (-U[1] - 2 * self.W[i] + 2 * bs[i]) ** 2
                assert H == u(self.W[i]) * d * d
                G.append(H * qv)
                g = self.gammas[s][i]
                const.append(q1 / g)
                eta = Pv[0] / P1[0]
                assert qv == eta**2 * q1
                vals.append(d * self.chosen_root(g) * eta)
            assert len(set(G)) == len(set(const)) == 1
            x = self.chosen_root(R[0][0](self.W[i]))
            for s, ((u, v), z) in enumerate(zip(R, vals)):
                a = x * vals[0] / z
                assert a * a == u(self.W[i])
                Z[s].append(a)
        for (u, v), z in zip(R, Z):
            z.append(u.resultant(v) / prod(z))
        return R, Z

    def second_maps(self, i, s, mu):
        J, roots, first_maps, scale0, records = self.data[i]
        rr = self.monomials[s]
        scales = [sum(x * y for x, y in zip(col, rr)) for col in scale0]
        sec = []
        correction = self.K.one()
        RR = mon(roots)
        for M, N, P, a, b, c, d, e, f in records:
            A = a + b * rr[M]
            B = (c + d * rr[M]) * rr[P]
            lam = A * A - (B * RR[N]) ** 2
            for j in range(4):
                if N >> j & 1:
                    scales[j] /= lam
            correction *= e + f * rr[M]
            sec.append((N, A, B))
        return self.shape(roots, sec, scales), correction

    def run(self, seed=0):
        p = self.p
        R, Z = self.points(seed)
        signs = []
        for i in range(4):
            J, roots, *_ = self.data[i]
            mask = 0
            for s, ((u, v), betas) in enumerate(zip(R, Z)):
                gs = [self.chosen_root(g) for g in self.gammas[s][:4]]
                gs.append(prod(gs))
                mu = [gs[i] * gs[j] for j in J]
                assert all((z / g) ** p == z / g for z, g in zip(betas, gs))
                H, vec = self.geometric(u, v, betas, i, roots)
                maps, z = self.second_maps(i, s, mu)
                _, q = self.project(maps, mu, vec)
                g = H * q * z
                assert g**p == g and g
                if g ** ((p - 1) // 2) != 1:
                    mask |= 1 << s
            signs.append(mask)
            delta = mask ^ self.dst[i]
            assert delta in ((0, 65535) if seed else (0,)), (
                self.p,
                i,
                seed,
                mask,
                self.dst[i],
                delta,
            )
        return signs


def main(m, indices=(0,), seeds=(0, 750)):
    start = time.monotonic()
    rows = read(INPUT / f"chi-{m}.json")
    with ZipFile(ROOT / "sixteen3457/data/models.zip") as ar:
        model = json.loads(ar.read(f"{m}.json"))
    data = [load(m, i) for i in range(4)]
    for j in indices:
        sample = rows[j]
        P = Direct(m, sample, model, data)
        for seed in seeds:
            signs = P.run(seed)
            print(
                "direct",
                m,
                sample[0],
                sample[1],
                seed,
                signs,
                "agree",
                round(time.monotonic() - start, 1),
                flush=True,
            )


if __name__ == "__main__":
    for m in list(map(int, sys.argv[3:])) or MS:
        main(m)
