"""Exact coefficients of the trace form in a radical algebra of dimension 256 or 512."""

import functools
import pickle
import sys

from gmpy2 import divexact, gcd, lcm, mpq, mpz

import normsign as n
from normsign import (
    O,
    add,
    bar,
    chars,
    den,
    log,
    mul,
    nbits,
    neg,
    nm,
    par,
    poly,
    qnorm,
    scale,
    sg,
    sq,
)


def intvec(a):
    b = tuple(map(mpz, a))
    assert a == b
    return b


def divk(a, b):
    x = mul(a, bar(b))
    l = nm(b)
    out = tuple(divexact(u, l) for u in x)
    assert mul(out, b) == a
    return out


def integrals(rows):
    global R, D
    D = [mpz(1)]
    for z in n.rg:
        D += [q * den(z) for q in D]
    R = [intvec(scale(a, d * d)) for a, d in zip(n.R, D)]
    n.R = R
    C = mpq(1)
    V = {}
    for u, row in rows.items():
        q = [(x, tuple(mpq(b, D[x]) for b in v)) for x, v in row.items()]
        d = lcm(*(den(z) for x, z in q))
        r = {x: intvec(scale(z, d)) for x, z in q}
        g = gcd(*(a for z in r.values() for a in z))
        C *= mpq(g, d)
        v = {x: tuple(t // g for t in z) for x, z in r.items()}
        if len(v) == 1 and 0 in v:
            u = 0
        V[u] = poly(V.get(u, {0: O}), v)
    return V, C


def prodk(A):
    if not A:
        return O
    if len(A) == 1:
        return A[0]
    m = len(A) // 2
    return mul(prodk(A[:m]), prodk(A[m:]))


def weights(V):
    # W_g / J_l is a square root of the product of changed norms.
    norms = {u: qnorm(v) for u, v in V.items() if u}
    rt = chars()
    Z = {0: (0, O)}
    for j in range(len(n.rg)):
        s = 1 << j
        N = prodk([v for u, v in norms.items() if s & u])
        h, t = rt(N)
        assert not h & s, (j, h)
        H = intvec(mul(t, R[h]))
        assert sq(H) == mul(N, R[h])
        log("root", s, h, nbits(H))
        for g, (l, A) in list(Z.items()):
            assert par(h & g) == par(s & l), (h, g, s, l)
            z = prodk(
                [R[l & h]] + [v for u, v in norms.items() if s & u and par(u & g)]
            )
            Z[s ^ g] = (l ^ h, divk(scale(mul(A, H), sg(h & g)), z))
    return Z


def components(V, Z):
    # Constant coefficients of the conjugate products by a meet-in-the-middle sum.
    vals = []
    VV = sorted(
        (u for u in V if u), key=lambda u: -max(nbits(x) for x in V[u].values())
    )

    @functools.lru_cache(maxsize=85)
    def block(t):
        if not t:
            return {0: O}
        if len(t) == 1:
            return V[t[0]]
        return poly(block(t[1:]), V[t[0]])

    for g, (l, A) in sorted(Z.items()):
        fixed = tuple(u for u in VV if not par(g & u))
        left, right = block(fixed[::2]), block(fixed[1::2])
        c = n.Z
        for x, a in left.items():
            if (l ^ x) in right:
                c = add(c, mul(mul(a, right[l ^ x]), R[x & (l ^ x)]))
        vals.append(mul(c, A))
        if g % 32 == 0:
            log("progress", g, len(fixed), nbits(vals[-1]))
    return vals


def transform(B):
    B = B[:]
    j = 1
    while j < len(B):
        for a in range(len(B)):
            if a & j:
                b = a ^ j
                B[b], B[a] = add(B[b], B[a]), add(B[b], neg(B[a]))
        j *= 2
    return B


def main(m, i, t):
    n.setup(m, i)
    rows, known, abc, eta = pickle.load(open(f"a{m}-{i}-{t}.pkl", "rb"))
    V, C = integrals(rows)
    a = V.pop(0, {0: O})[0]
    log("content", nbits([C]), nbits(a), "factors", len(V))
    Z = weights(V)
    pickle.dump((V, C, a, Z, D), open(f"w{m}-{i}-{t}.pkl", "wb"))
    B = components(V, Z)
    log("components", nbits(B[0]))
    F = transform(B)
    pickle.dump(F, open(f"f{m}-{i}-{t}.pkl", "wb"))


if __name__ == "__main__":
    main(*map(int, sys.argv[1:4]))
