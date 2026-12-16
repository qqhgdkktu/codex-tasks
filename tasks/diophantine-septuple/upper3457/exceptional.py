from scan import r0, mpz, rootsq, square, remove, fw
from gmpy2 import invert


def special(l, m, p, s, kind, model, n=65):
    a, g, tw = model
    z = r0(l, p, n) * s
    M = mpz(p) ** n
    t = mpz(p if kind == "r" else next(j for j in range(2, 100) if not square(j, p)))
    rs = []
    for x, y in a:
        v = (x + y * z) % M
        r = rootsq(v, p, n)
        if r is not None:
            rs.append((r, 0))
        else:
            if kind == "r" and v % p:
                return
            r = rootsq(v // p if kind == "r" else v * invert(t, M) % M, p, n - 1)
            if r is None:
                return
            rs.append((r, 1))
    if not any(j for v, j in rs):
        return
    u = [(mpz(1), 0)]
    for v, j in rs:
        u.extend([(a * v * (t if k & j else 1) % M, k ^ j) for a, k in u])
    cols = [
        fw([((c[2 * j] + c[2 * j + 1] * z) * x) % M for j, (x, k) in enumerate(u)])
        for c in g
    ]
    J = sum(1 << j for j, (x, h) in enumerate(rs) if h)
    for sign in range(16):
        if sign > sign ^ J:
            continue
        for k, r in [(0, [1] * 4), (16, tw)]:
            v = [
                (
                    (c[sign] + c[sign ^ J]) * x * invert(2, M) % M,
                    (c[sign] - c[sign ^ J]) * x * invert(2, M) % M,
                )
                for c, x in zip(cols, r)
            ]

            def val(x):
                return remove(x, p)[1] if x else n

            def char(a, b):
                if kind == "r":
                    v = min(2 * val(a), 2 * val(b) + 1)
                    x = (b if v % 2 else a) // (p ** (v // 2))
                    return v, int(not square(x, p))
                v = min(val(a), val(b))
                x = (a * a - t * b * b) // (p ** (2 * v))
                return v, int(not square(x, p))

            ev = [char(a, b) for a, b in v]
            if kind == "r":
                if len({(t % 2, h) for t, h in ev} - {(0, 0)}) != 1 or not any(
                    t % 2 for t, h in ev
                ):
                    continue
            if kind == "u":
                if any(t % 2 for t, h in ev):
                    continue
            yield k, sign, z, rs, t, v, ev
