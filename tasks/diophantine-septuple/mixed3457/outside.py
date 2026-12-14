"""Support and vertical valuations for the normalized functions."""

import json

from sage.all import QQ, ZZ, Qp, kronecker_symbol, lcm, prod

from functions import fac, prodm, subset, uu
from localpoints import DATA, S, d, dual, e

small = S + [317, 353, 433, 887]


def extract(l, i):
    k = (d, e)[l]
    rows = []
    _, dd, _, _ = fac[l, i]
    for m, x, y, d0 in json.loads((DATA / f"new{l}{i}.json").read_text())["factors"]:
        a, b, u, v = map(QQ, x + y)
        h = lcm([z.denominator() for z in [a, b, u, v]])
        d0 = ZZ(d0)
        rr = (QQ(d0) / prodm(dd, m)).sqrt()
        A, B, U0, V = [ZZ(x * h) for x in (a, b, u, v)]
        l0 = A * A + k * B * B - d0 * (U0 * U0 + k * V * V)
        l1 = 2 * (A * B - d0 * U0 * V)
        norm = l0 * l0 - k * l1 * l1
        assert norm != 0
        rows.append((m, h, A, B, U0, V, d0, rr, l0, l1, norm))
    return dd, rows


def at(p, l, i, root, dd, rows):
    K = root.parent()
    u = uu(l, i, root)
    assert u.valuation() % 2 == 0

    half = 0
    ordL = 0
    part = [0] * 4
    # For every square product of d_j choose compatible roots.
    ss = None
    vals = []
    for m, h, A, B, U0, V, d0, rr, l0, l1, norm in rows:
        if norm % p and h % p:
            continue
        t = l0 + l1 * root
        assert t and t.precision_relative() > 4
        y = t.valuation()
        if m.bit_count() % 2:
            half += y - 2 * K(h).valuation()
        for j in range(4):
            if m >> j & 1:
                part[j] += y
        if y == 0:
            continue
        x = A + B * root
        z = U0 + V * root
        mn = min(x.valuation(), z.valuation())
        rest = y - 2 * mn
        assert rest >= 0
        val = mn
        if rest:
            if not vals:
                for a0 in dd:
                    a = K(a0)
                    if a.is_square():
                        vals.append((a.sqrt(), 0))
                    else:
                        if ss is None:
                            ss = a
                        vals.append(((a / ss).sqrt(), 1))
            v0 = subset(vals, m)
            n = sum(b for a, b in v0)
            assert n % 2 == 0, (p, m, y, mn)
            q = prod(a for a, b in v0) * rr
            if n:
                q *= ss ** (n // 2)
            assert q * q == d0
            if (x + q * z).valuation() > mn:
                val += rest
            assert val == (x + q * z).valuation()
        ordL += val
    assert all(j % 2 == 0 for j in part) and half % 2 == 0, (p, l, i, part, half)
    return (int((half // 2 - ordL) % 2), int(not u.unit_part().is_square()))


def out(l, i):
    dd, rows = extract(l, i)
    k = (d, e)[l]
    P = list(map(ZZ, json.loads((DATA / f"sup{l}{i}.json").read_text())))
    res = {}
    for p in P:
        if p in small:
            continue
        q = kronecker_symbol(k, p)
        _, t = dual(p, Qp(p, 25), k)
        rr = [t, -t] if q == 1 else [t]
        signs = [at(p, l, i, r, dd, rows) for r in rr]
        if any(a[0] for a in signs):
            res[str(p)] = signs

    return res


def check_support():
    P = set()
    for l in range(2):
        for i in range(4):
            old = set(map(ZZ, json.loads((DATA / f"sup{l}{i}.json").read_text())))
            P.update(old)
            assert set(small) <= old and all(
                p in old for p in (d, e)[l].prime_divisors()
            )
            for m, h, A, B, U, V, g, z, s, t, n in extract(l, i)[1]:
                if B:
                    a = n
                    b = h
                    for p in old:
                        if a % p == 0:
                            a = a.prime_to_m_part(p)
                        if b % p == 0:
                            b = b.prime_to_m_part(p)
                    assert abs(a) == b == 1
                else:
                    assert not t and not U * V and s % (h * h) == 0
                    rem = s // (h * h)
                    for p in old:
                        if rem % p == 0:
                            rem = rem.prime_to_m_part(p)
                    assert abs(rem) == 1
                    assert ZZ(A).gcd(U).gcd(V).gcd(h) == 1
                    rem = ZZ(A).gcd(U).gcd(V)
                    for p in old:
                        if rem % p == 0:
                            rem = rem.prime_to_m_part(p)
                    assert rem == 1
    print(len(P), max(P).nbits(), flush=True)
    for j, p in enumerate(sorted(P)):
        assert p.is_prime(proof=True)
    print("support OK")
    assert len(P) == 731
