from place import chart, D, Qp, lp, prod, fn, ll
from functions import sign, prodm
from sage.all import GF, prime_range, legendre_symbol


def spots(l, m, lo=20173):
    a, Y, Z = chart(l, m)
    for p in list(prime_range(lo, lo + 100000)):
        if legendre_symbol(D[0], p) != 1 or legendre_symbol(D[l], p) != 1:
            continue
        L = GF(p)
        root = L(D[l]).sqrt()
        for e in [root, -root]:
            vals = [L(x) + L(y) * e for x, y in a]
            if all(x and x.is_square() for x in vals):
                yield p, int(e), [int(v.sqrt()) for v in vals]


def local(l, m, i, g, p, h, plain, higher=0, flip=0, cs=1):
    a, Y, Z = chart(l, m)
    T = Qp(p, 55 + higher)

    def signed(v, w):
        t = T(v).sqrt()
        return t if t.residue(1) == w else -t

    r = signed(D[l], h)
    s = r if not l else cs * T(D[0]).sqrt()

    def E(x):
        return sum(t * (r + s if l else s) ** j for j, t in enumerate(x.list()))

    roots = [
        signed(x + y * r, u) * sign(flip, 1 << j)
        for j, ((x, y), u) in enumerate(zip(a, plain))
    ]
    y = tuple(map(E, Y))
    z = [E(x) * q for x, q in zip(Z, roots)]
    z.append(lp.nrm(y) / (prod(z) * lp.alpha_at(0, s)[4]))
    lp.test(y, z, lp.alpha_at(0, s))
    A = sum(E(x) * prodm(roots, j) for j, x in enumerate(g))
    ref = fn.evaluate((0, s, y, z), i)
    u = ref / (A * ll.lam(0, i, s))
    assert u and u.precision_relative() > 20 and u.is_square(), (
        l,
        m,
        i,
        p,
        h,
        flip,
        cs,
        u,
    )
    return int(not A.is_square())
