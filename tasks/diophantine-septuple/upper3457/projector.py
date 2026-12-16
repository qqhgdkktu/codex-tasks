"""Contract the first descent projector with one geometric coefficient at a time."""

from place import K0, A0, W, ll, fn, memo, nrm, U, prep, chart, embed
from functions import Cube, prodm, sign


def mons(seq):
    return [prodm(seq, j) for j in range(16)]


@memo(None)
def kernel(i):
    den, dd, ff, sc = fn.fac[0, i]
    rad = mons(dd)
    js = [j for j in range(5) if i != j]
    s = K0.gen()
    weights = [x + s * y for x, y in sc]
    norm = den / ll.lam(0, i, s)
    A = mons(A0[:4])
    result = {}
    for M in range(16):
        # mu_M=scale times the indicated standard radical monomial.
        idx = 0
        scale = K0.one()
        for j, k in enumerate(js):
            if M >> j & 1:
                for v in (i, k):
                    bit = 1 << v if v < 4 else 15
                    scale *= A[idx & bit]
                    idx ^= bit
        assert idx not in result
        assert scale * scale * A[idx] == prodm([A0[i] * A0[k] for k in js], M)
        e = norm * prodm(weights, M) / scale
        q = [K0.one()] + [K0.zero()] * 15
        for f, a, b, u, v in ff:
            x = a + s * b
            y = u + s * v
            lam = x * x - y * y * rad[f]
            c = (f & M).bit_count() - (1 - f.bit_count() % 2)
            e *= lam ** (c // 2)
            if c & 1:
                # A negative odd exponent means L^{-1} = conjugate(L)/lambda.
                if (f.bit_count() & 1) == 0:
                    y = -y
                q = [z * x + q[j ^ f] * y * rad[f & (f ^ j)] for j, z in enumerate(q)]
        result[idx] = [sign(L, M) * rad[L] * e * q[L] for L in range(16)]
    return result


def geometric(Y, i):
    b, c, u, v = Y
    B = mons([U(Y, w) for w in W[:4]])
    one = Cube(B, b.parent().one())
    beta = [Cube(B, {1 << j: b.parent().one()}) for j in range(4)]
    beta.append(Cube(B, {15: nrm(Y) / B[15]}))
    t = [2 * q + b - 2 * w for q, w in zip(beta, W)]
    js = [j for j in range(5) if j != i]
    ell = [beta[i] + beta[j] - (W[i] - W[j]) for j in js]
    H = t[i] * fn.mul(ell, one)
    delta = b * b - 4 * c
    a0, a1 = one * ((v + u * b) / nrm(Y)), one * (-u / nrm(Y))
    for q, w in zip(beta, W):
        a0, a1 = a0 * (q - w) - a1 * c, a0 + a1 * (q - w + b)
    assert a1.zero() and (a0 * a0 - fn.mul(t, one)).zero()
    ti = t[i].sign(1 << i)
    # 1/ell_j = -(beta_i-beta_j-d_j)/(d_j*t_i)
    P = a0 * ti * ti * ti * ti / (delta**4)
    gen = []
    for j in js:
        tj = t[j].sign(1 << j if j < 4 else 1)
        f = P * tj * (beta[j] - beta[i] + (W[i] - W[j])) / (W[i] - W[j])
        gen.append(f)
    chain = [H]
    for j, f in zip(js, gen):
        ext = [None] * len(chain)
        for mask, z in enumerate(chain):
            flip = 0
            for pos, k in enumerate(js):
                if mask >> pos & 1:
                    flip ^= 15 ^ (1 << k if k < 4 else 0)
            ext[mask] = z * f.sign(flip)
        chain.extend(ext)
    assert len(chain) == 16
    return chain


def special(l, m, i):
    a, Y, Z = chart(l, m)
    K, F, r, s, B, H = prep(l)
    geom = geometric(Y, i)
    Q = kernel(i)
    return [
        prodm(Z, T) * sum(embed(Q[T][L], s) * y.v.get(T, 0) for L, y in enumerate(geom))
        for T in range(16)
    ]
