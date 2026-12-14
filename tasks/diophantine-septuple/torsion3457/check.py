"""S3457. Exhaustive rational roots of the marked-torsion equations, standard library.
Mikita Aharodni, 14 December 2026. Run with assertions enabled.
"""
import csv
from hashlib import sha256
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, lcm
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")

with Path(__file__).with_name("S3457.csv").open(newline="") as stream:
    row, = csv.reader(stream)
    assert row[0] == "S3457"
    T = tuple(map(Q, row[1].split()))
old = (Q(0),) + tuple(t*s for t, s in combinations(T, 2))
anchor = (6, 8, 11)
# Nonzero root hints only. After removing actual linear factors we prove
# completeness by a nonsquare discriminant or a prime with no residue root.
hints = tuple(map(Q, ("5/9", "-27/20", "-55/36", "-32/45", "13/20",
                      "28/45", "36/127", "108/185", "12/5", "36/43")))
primes = [p for p in range(2, 2001)
          if all(p % j for j in range(2, isqrt(p)+1))]


def square(q):
    n = q.numerator * q.denominator
    return n >= 0 and isqrt(n)**2 == n


def add(a, b, scale=1):
    r = list(a) + [0]*max(0, len(b)-len(a))
    for j, v in enumerate(b):
        r[j] += scale*v
    return tuple(r)


def mul(a, b):
    r = [0]*(len(a)+len(b)-1)
    for i, t in enumerate(a):
        for j, s in enumerate(b):
            r[i+j] += t*s
    return tuple(r)


def primitive(a):
    d = lcm(*(c.denominator for c in a))
    z = [int(c*d) for c in a]
    if not any(z):
        return ()
    while not z[-1]:
        z.pop()
    while not z[0]:
        z.pop(0)
    h = gcd(*z)
    return tuple(c//h for c in z)


def divide(a, q):
    """Quotient by denominator(q)*X - numerator(q), or None."""
    n, d = q.numerator, q.denominator
    if a[0] % n or a[-1] % d:
        return None
    r = [0]*len(a)
    for i in range(len(a)-1, 0, -1):
        r[i-1], rem = divmod(a[i]+n*r[i], d)
        if rem:
            return None
    if a[0]+n*r[0] == 0:
        return tuple(r[:-1])
    return None


def evalmod(f, t, p):
    s = 0
    for v in reversed(f):
        s = (s*t+v) % p
    return s


def roots(f, witnesses):
    """All nonzero rational roots of a nonzero polynomial with f(0) != 0."""
    if len(f) > 3:
        for q in hints:
            while len(f) > 3:
                g = divide(f, q)
                if g is None:
                    break
                assert mul(g, (-q.numerator, q.denominator)) == f
                yield q
                f = g
    if len(f) == 1:
        return
    if len(f) == 2:
        yield Q(-f[0], f[1])
        return
    if len(f) == 3:
        c, b, a = f
        disc = b*b - 4*a*c
        if square(disc):
            for r in {isqrt(disc), -isqrt(disc)}:
                yield Q(-b+r, 2*a)
        return
    # A rational root has denominator dividing the leading coefficient.
    for p in primes:
        if f[-1] % p and all(evalmod(f, t, p) for t in range(p)):
            witnesses[p] += 1
            return
    raise AssertionError(("unresolved polynomial", f))


def tests(a, b, c):
    ab, ac, bc = mul(a, b), mul(a, c), mul(b, c)
    u = add(add(ab, ac), bc, -1)
    v = add(add(ab, bc), ac, -1)
    w = add(add(ac, bc), ab, -1)
    for z in (u, v, w):
        yield 4, z
    A, B, C = mul(u, v), mul(u, w), mul(v, w)
    for j, k in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        yield 36, add(add(A, B, j), C, k)
    for L, M, N in ((A, B, C), (B, C, A), (A, C, B)):
        yield 8, add(add(mul(L, L), mul(M, M)), mul(N, N), -1)


def run():
    assert len(set(T)) == 6 and 0 not in T and len(set(old)) == 16
    assert all(1+u and square(1+u) for u in old)
    assert tuple(old[i] for i in anchor) == (Q(33,16), Q(-275,324), Q(-3,4))
    laws = [(1+u,) for u in old]+[(Q(1), t) for t in T]
    bad, witnesses, cases, identities = defaultdict(set), Counter(), Counter(), []
    # Coincidences with zero or between two fresh labels are impossible for q != 0.
    for t in T:
        bad[-1/t].add(("zero",))
        for u in old[1:]:
            bad[u/t].add(("repeat",))
    for I in combinations(range(22), 3):
        for order, equation in tests(*(laws[i] for i in I)):
            f = primitive(equation)
            if not f:
                identities.append((I, order))
            elif I[-1] >= 16:
                cases[order] += 1
                for q in roots(f, witnesses):
                    assert q and divide(f, q) is not None
                    bad[q].add((I, order))
            else:
                assert len(f) == 1
    assert identities == [(anchor, 36)]
    assert cases == {4:2940, 36:3920, 8:2940}
    assert Q(4,7) + 2 == Q(18,7)
    print("Fixed identity", identities, "moving tests", dict(cases))
    print("No-root modular certificates", sum(witnesses.values()), "largest prime", max(witnesses))
    print("Union of nonzero rational roots, including zero radicands and collisions", len(bad))
    digest = sha256("".join(str(q)+"\n" for q in sorted(bad)).encode()).hexdigest()
    print("SHA256 of sorted nonzero roots", digest)
    assert digest == "0f74727407536dec03574feec93b7919665facc092d604f74b2a0f5a6c921ad7"
    assert len(bad) == 3611
    hist, hits = Counter(), {}
    for q in sorted(bad):
        passed = tuple(i+1 for i, t in enumerate(T) if square(1+q*t))
        hist[len(passed)] += 1
        if len(passed) < 2 or q in T:
            continue
        labels = old+tuple(q*t for t in T)
        assert len(set(labels)) == 22 and -1 not in labels
        triples = sorted(bad[q])
        for I, k in triples:
            assert k == 36
            a, b, c = [1+labels[i] for i in I]
            assert all(square(z) for z in (a, b, c))
            assert (a*b+a*c+b*c)**2 == 4*a*b*c*(a+b+c)
        hits[q] = passed, tuple(I for I, _ in triples)
        print(str(q), "passed", passed, "extra order-three triples", hits[q][1])
    print("Height-free histogram", dict(sorted(hist.items())))
    assert hist == {0:2126, 1:1474, 2:3, 3:2, 5:6}
    assert hits == {
        Q(-5184,3125): ((2,5), ((0,8,20),)),
        Q(-459,500): ((2,5), ((6,11,20),)),
        Q(-32,45): ((2,3,5), ((6,18,20), (11,18,20))),
        Q(28,45): ((2,3), ((11,17,18),)),
        Q(13,20): ((2,3,5), ((11,18,20),))
    }
    return bad


if __name__ == "__main__":
    run()
