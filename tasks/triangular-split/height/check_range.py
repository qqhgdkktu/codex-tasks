"""Exact finite checks for the triangular height note.
Run python3 -I -B check_range.py > receipt.json. Only the standard library.
The analytical cutoffs and the proof of completeness are in HEIGHT.md.
"""
from math import isqrt, prod
import json


def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def primes(n):
    ok = bytearray([1])*(n+1)
    for p in range(2, n+1):
        if ok[p]:
            yield p
            if p*p <= n:
                ok[p*p::p] = bytes(1 + (n-p*p)//p)


def seeds(p):
    for s in range(isqrt(p*p//2)+1, p+1):
        t = isqrt(2*s*s-p*p)
        if t*t+p*p == 2*s*s:
            yield t, s
            if s != p:
                yield -t, s


def entries(p, starts, bound, by_first):
    D = p*p-1
    for t, s in starts:
        while True:
            t, s = 3*t+4*s, 2*t+3*s
            if (t if by_first else s) >= bound:
                break
            c, r = divmod(s*s-p*p, D)
            if not r and c > 0 and c not in (D//8, D//4):
                require(t*t == 2*D*c+p*p and s*s == D*c+p*p, (p, t, s))
                yield c, t, s


def medium(p, c, t, starts):
    k = 1
    while (5*t*t)**k < 1408*p*p*t**4*(132*p**6)**k:
        k += 1
    xbound = 16*p*p*t*(22*t*t)**k
    count = 0
    for d, _, _ in entries(p, starts, xbound, False):
        if d > c:
            value = 8*c*d+p*p
            require(isqrt(value)**2 != value, ("quadruple", p, c, d))
            count += 1
    return k, count


def product(a, b, q):
    x, y = a
    z, w = b
    return (x*z+2*y*w) % q, (x*w+y*z) % q


def beta(j, q):
    result, term = (1, 0), (3, 2)
    while j:
        if j & 1:
            result = product(result, term, q)
        term = product(term, term, q)
        j //= 2
    return result


def period(m, q):
    return beta(m, q) in ((1, 0), (q-1, 0))


def valid(p, c, s, q):
    D = p*p-1
    v = D*(8*c*(s*s-p*p)+D*p*p)
    return pow(v, (q-1)//2, q) != q-1


def base_test(p, c, start, qs):
    # The extra integrality test at p=7 discards j = 1, -2 mod 5040.
    D = p*p-1
    J = list(range(5040))
    if p == 7:
        require(beta(5040, D) == (1, 0), "integrality period")
        J = [j for j in J if (product(start, beta(j, D), D)[1]**2-p*p) % D == 0]
    for q in qs:
        if D % q == 0:
            continue
        J = [j for j in J if valid(p, c, product(start, beta(j, q), q)[1], q)]
        if not J or (start == (p, p) and set(J) == {0, 5039}):
            break
    if start == (p, p):
        require({j % 2520 for j in J} == {0, 2519}, (p, c, start, J))
    else:
        require(not J, (p, c, start, J))
    return J


def lift(small, M, ell, primes_list):
    # q +- 1 and the previous period are just filters for finding useful q.
    # The new period is always checked by modular exponentiation.
    remaining = {(p, c): list(range(1, ell)) for p, c in small}
    witnesses = []
    for q in primes_list:
        if q <= 3:
            continue
        multiple = q-1 if q % 8 in (1, 7) else q+1
        if multiple % ell or (2*M*ell) % multiple or period(M, q):
            continue
        if not period(M*ell, q):
            continue
        witnesses.append(q)
        jump = beta(M, q)
        powers = [(1, 0)]
        for _ in range(1, ell):
            powers.append(product(powers[-1], jump, q))
        for p, c in list(remaining):
            if (p*p-1) % q == 0:
                continue
            J = [i for i in remaining[p, c]
                 if valid(p, c, product((p, p), powers[i], q)[1], q)]
            if J:
                remaining[p, c] = J
            else:
                del remaining[p, c]
        if not remaining:
            return witnesses
    raise ArithmeticError(("incomplete lift", M, ell, remaining))


def main():
    qs = list(primes(100000))
    split = [p for p in qs if p <= 2000 and p % 8 in (1, 7)]
    small, middle = [], []
    total_starts = 0
    for p in range(3, 2001, 2):
        ss = list(seeds(p))
        total_starts += len(ss)
        for c, t, s in entries(p, ss, p**20, True):
            if t*t <= 27*p**6:
                require(c < 10**13 and c*((p*p-1)//8) < 10**18, ("small", p, c))
                small.append((p, c))
            else:
                k, count = medium(p, c, t, ss)
                middle.append([p, c, t, k, count])
    require(len(set(small)) == len(small), "duplicate small case")
    base_q = [q for q in qs if 2 < q < 40000 and period(5040, q)]
    base = []
    for p, c in small:
        for a, b in seeds(p):
            survivors = base_test(p, c, (a, b), base_q)
            base.append([p, c, a, b, survivors])
    M = 2520
    lifts = []
    for ell in (r for r in qs if 11 <= r <= 241):
        witnesses = lift(small, M, ell, qs)
        M *= ell
        lifts.append([ell, witnesses])
    require(M > 10**99 and M == 2520*prod(r for r, _ in lifts), "final modulus")
    return dict(odd_parameters=len(range(3, 2001, 2)), split=split, starts=total_starts,
                small=small, middle=middle, base_primes=base_q, base=base, lifts=lifts,
                modulus=M, tested_pairs=sum(r[-1] for r in middle))


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
