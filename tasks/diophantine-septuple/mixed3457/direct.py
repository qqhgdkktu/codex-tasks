"""Direct projector test, avoiding Hilbert 90. Reuses local points and split algebra arithmetic only."""

import json

from sage.all import QQ, ZZ, lcm, pari, prod

from functions import Cube, gens
from localpoints import DATA, W, alpha_at, d, e


def pro(x, one):
    r = one
    for v in x:
        r = r * v
    return r


def pick(v, t):
    return [z for j, z in enumerate(v) if t >> j & 1]


def fw(A):
    A = list(A)
    for j in [1, 2, 4, 8]:
        for t in range(16):
            if t & j:
                continue
            a, b = A[t], A[t ^ j]
            A[t], A[t ^ j] = a + b, a - b
    return A


def direct(pt, i, real=False):
    l, r, Y, z = pt
    K = r.parent()
    b, c, u, v = Y
    II = [j for j in range(5) if i != j]
    D = [W[i] - W[j] for j in II]
    alpha = alpha_at(l, r)
    both, constants = gens(K, list(map(K, D)) + list(alpha[:4]), real)
    one = Cube(constants, K(1))
    R = both[:4]
    ar = both[4:] + [pro(both[4:], one)]
    mu = [ar[i] * ar[j] for j in II]
    beta = [x * y for x, y in zip(ar, z)]
    delta = b * b - 4 * c

    def data(signs):
        be = [-q if k in signs else q for k, q in enumerate(beta)]
        t = [2 * q + b - 2 * w for q, w in zip(be, W)]
        ell = [be[i] + be[j] - d for j, d in zip(II, D)]
        return be, t, ell

    _, t, ell = data([])
    H = t[i] * pro(ell, one)
    # Evaluate A directly as resultant product modulo X^2-bX+c divided by uX+v.
    # Multiply by (X-w+beta) using a right shift from the y-coordinate inverse.
    nrm = u * u * c + u * v * b + v * v
    A0, A1 = one * ((v + u * b) / nrm), one * (-u / nrm)
    for q, w in zip(beta, W):
        A0, A1 = A0 * (q - w) - A1 * c, A0 + A1 * (q - w + b)
    assert A1.zero() and (A0 * A0 - pro(t, one)).zero()
    C = [None] * 16
    C[0] = one
    A = [None] * 16
    A[0] = A0
    for m in range(1, 16):
        j = (m & -m).bit_length() - 1
        q = m ^ (1 << j)
        k = II[j]
        flip = [n for n in range(5) if (q.bit_count() - (n in pick(II, q))) % 2]
        _, tt, ll = data(flip)
        # Recursion via direct signed betas, C= c_L R_L.
        C[m] = C[q] * R[j] * A[q] * delta / (tt[i] * tt[i] * tt[i] * tt[k] * ll[j])
        A[m] = tt[k] * (delta**2) / A[q]
    V = fw(C)
    obj = json.loads((DATA / f"new{l}{i}.json").read_text())

    def emb(xx):
        return QQ(xx[0]) + QQ(xx[1]) * r

    facs = []
    den = 1
    for m, x, y, d0 in obj["factors"]:
        h = lcm([QQ(q).denominator() for q in x + y])
        den *= h
        t = QQ(d0) / prod(pick(D, m))
        L = one * emb(x) + pro(pick(R, m), one) * (emb(y) * t.sqrt())
        N = emb(x) ** 2 - QQ(d0) * emb(y) ** 2
        facs.append((m, L, N))
    kap = pro([L for m, L, N in facs if not m.bit_count() % 2], one).inv()
    factors = [emb(s) for s in obj["scale"]]

    # inverse of weight via closed formula. Each shared factor cancels into its norm for a pair of flips.
    def invweight(t):
        coeff = prod(pick(factors, t))
        z = one
        for m, L, N in facs:
            j = (m & t).bit_count()
            if j >= 2:
                coeff *= N ** (j // 2)
            if j % 2:
                z = z * L
        return z * coeff / pro(pick(mu, t), one)

    inv = [invweight(t) for t in range(16)]
    # q(v,w)^2/q(w,w) = kappa(+) w(all) [sum(v_R/w_R)]^2/16.
    scalar = sum((x * y for x, y in zip(V, inv)), one * 0)
    g = H * kap * den * scalar * scalar / (inv[15] * 16)
    assert all((v.contains_zero() if real else v == 0) for m, v in g.v.items() if m)
    assert not g.v[0].contains_zero() if real else g.v[0] != 0
    return g.v[0]


def oddhs(a, g):
    K = a.parent()
    q = int(K.residue_field().order())

    def unit(z):
        rr = z.unit_part().residue()
        return 1 if rr ** ((q - 1) // 2) == 1 else -1

    return (
        (-1) ** int((a.valuation() * g.valuation() * ((q - 1) // 2)) % 2)
        * unit(a) ** int(g.valuation() % 2)
        * unit(g) ** int(a.valuation() % 2)
    )


def ph(a, b, l):
    t = [d, e][l]
    s = ZZ(t % 16)
    F = a.parent().base_ring()
    m = F(t / s).sqrt()
    nf = pari("x^2-" + str(s)).nfinit()
    pp = nf.idealprimedec(2)
    assert len(pp) == 1

    def image(z):
        adj = F(2) ** (-2 * (z.valuation() // 4))
        f = z.polynomial()
        a0 = (f[0] - f[1] * (1 - l)) * adj
        a1 = f[1] * adj * m
        assert min(a0.precision_absolute(), a1.precision_absolute()) > 25
        x, y = (ZZ(c.residue(22)) for c in (a0, a1))
        assert min(x.valuation(2), y.valuation(2)) <= 1
        return pari("Mod(" + str(x) + "+" + str(y) + "*x,x^2-" + str(s) + ")")

    return int(nf.nfhilbert(image(a), image(b), pp[0]))
