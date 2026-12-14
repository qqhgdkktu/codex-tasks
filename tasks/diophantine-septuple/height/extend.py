"""Enumerate rational extensions by elementary congruences, with a height bound."""
from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from pathlib import Path


def factor(n):
    """Prime powers as (p, exponent)."""
    factors = []
    p = 2
    while p*p <= n:
        k = 0
        while n % p == 0:
            n //= p
            k += 1
        if k:
            factors.append((p, k))
        p += 1 if p == 2 else 2
    if n > 1:
        factors.append((n, 1))
    return factors


def squarefree(n):
    return prod(p for p, k in factor(n) if k % 2)


def primes_up_to(n):
    sieve = bytearray([1])*(n+1)
    for p in range(2, n+1):
        if sieve[p]:
            yield p
            if p*p <= n:
                sieve[p*p::p] = bytes((n-p*p)//p+1)


def admissible(base, p, e):
    """Necessary local conditions when v_p(denominator) is e or e+2j."""
    character = None
    for a, b in base:
        s = 0
        while a % p == 0:
            a //= p
            s += 1
        while b % p == 0:
            b //= p
            s -= 1
        if s >= e:
            continue
        if (e-s) % 2:
            return False
        if p > 2:
            symbol = pow(a*b, (p-1)//2, p)
            if character is not None and symbol != character:
                return False
            character = symbol
    return True


def denominator_classes(base):
    a, b = base[0]
    possible_odd = [p for p, _ in factor(abs(a)*b) if admissible(base, p, 1)]
    for k in range(len(possible_odd)+1):
        for subset in combinations(possible_odd, k):
            yield prod(subset)


def denominators(base, D, B, forbidden):
    """Yield m>=1 with D*m*m<=B after necessary local tests."""
    M = isqrt(B//D)
    ok = bytearray([1])*(M+1)
    for p in forbidden:
        if p > M:
            break
        if D % p:
            ok[p::p] = bytes(M//p)
    for p, _ in factor(D):
        if p <= M and not admissible(base, p, 3):
            ok[p::p] = bytes(M//p)
    for m in range(1, M+1):
        if ok[m]:
            yield m


@lru_cache(maxsize=256)
def crt(rules):
    """Combine independent lists of residues at pairwise coprime moduli."""
    roots, step = [0], 1
    for q, allowed in rules:
        inverse = pow(step, -1, q)
        roots = [r + step*((s-r)*inverse % q) for s in allowed for r in roots]
        step *= q
    return roots, step


def signs(factors, r, m):
    """If L divides (t-rm)(t+rm), t is +/-rm at each reduced power."""
    for p, k in factors:
        exponent = k
        y = 2*r*m
        while exponent > (k+1)//2 and y % p == 0:
            y //= p
            exponent -= 1
        q = p**exponent
        yield q, tuple(sorted({r % q, -r % q}))


def pivot(base, D, R, B):
    candidates = []
    for a, b in base:
        c = squarefree(b*D)
        r = isqrt(b*D//c)
        L = R*abs(a)//gcd(R*abs(a), c)
        factors = factor(L)
        residues, step = crt(tuple(signs(factors, r, 1)))
        # Efficiency heuristic only. Any pivot gives a complete search.
        cost = len(residues)*(1 + isqrt((b+abs(a))*B//c)//step)
        candidates.append((cost, a, b, c, r, factors))
    return min(candidates)[1:]


def compatible(a, b, n, d):
    z = b*d*(b*d + a*n)
    return z >= 0 and isqrt(z)**2 == z


def sieving_primes(base, D, a, c, r, factors):
    """Conditions on t/m modulo p when m is a unit."""
    options = []
    for p in primes_up_to(179):
        if a % p == 0 or any(q == p for q, _ in factors):
            continue
        residues = {j*j % p for j in range(p)}
        inverse = pow(a, -1, p)
        allowed = []
        for t in range(p):
            n = c*(t*t-r*r)*inverse % p
            if all(v*D*(v*D+u*n) % p in residues for u, v in base):
                allowed.append(t)
        if p > 2*len(allowed):
            options.append((p, tuple(allowed)))
    # Higher selectivity means less work. This changes only the order of sieves.
    return sorted(options, key=lambda rule: Fraction(len(rule[1]), rule[0]))


def extensions(xs, B):
    """Yield reduced, nonzero, distinct extensions up to inclusive height B."""
    if not xs or 0 in xs or len(set(xs)) != len(xs) or B < 1:
        raise ValueError('Expected distinct nonzero rationals and a positive height bound')
    base = [(x.numerator, x.denominator) for x in xs]
    forbidden = [p for p in primes_up_to(isqrt(B)) if not admissible(base, p, 2)]
    required = lcm(*(squarefree(b) for _, b in base))
    for D in denominator_classes(base):
        R = required//gcd(required, D)
        if R > B:
            continue
        a, b, c, r, factors = pivot(base, D, R, B)
        extra = sieving_primes(base, D, a, c, r, factors) if B > 10000 else []
        for m in denominators(base, D, B, forbidden):
            d = D*m*m
            lo, hi = -B, B
            for u, v in base:
                if u > 0:
                    lo = max(lo, -(v*d//u))
                else:
                    hi = min(hi, v*d//(-u))
            # a*n = c*(t*t - (r*m)**2).
            x = r*m
            lower = max(0, x*x - ((-min(a*lo, a*hi))//c))
            upper = x*x + max(a*lo, a*hi)//c
            t_min = isqrt(lower-1)+1 if lower else 0
            t_max = isqrt(upper)
            rules = list(signs(factors, r, m))
            step = prod(q for q, _ in rules)
            for p, allowed in extra:
                if step*4 >= t_max-t_min:
                    break
                if m % p:
                    rules.append((p, allowed))
                    step *= p
            multipliers, step = crt(tuple(rules))
            first = {(s*m-t_min) % step + t_min for s in multipliers}
            for start in first:
                for t in range(start, t_max+1, step):
                    n, rem = divmod(c*(t*t-x*x), a)
                    if rem or not n or n % R or gcd(n, d) != 1:
                        continue
                    if all(compatible(u, v, n, d) for u, v in base if (u, v) != (a, b)):
                        y = Fraction(n, d)
                        if y not in xs:
                            yield y


def signed_bases(path):
    for line in path.read_text(encoding='ascii').splitlines():
        if line.startswith('tuple 6 '):
            xs = tuple(sorted(map(Fraction, line.split()[2:])))
            if len(xs) != 6 or not all(compatible(x.numerator, x.denominator, y.numerator, y.denominator)
                                         for x, y in combinations(xs, 2)):
                raise ValueError('Invalid sextuple')
            if xs <= tuple(-x for x in reversed(xs)):
                yield xs


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('bound', type=int)
    parser.add_argument('--file', type=Path, default=Path(__file__).with_name('census-5000.txt'))
    args = parser.parse_args()
    bases = sorted(signed_bases(args.file), key=lambda xs: max(max(abs(x.numerator), x.denominator) for x in xs))
    if args.bound < 1 or not bases:
        raise SystemExit('A positive bound and a nonempty sextuple file are required.')
    hits = 0
    for xs in bases:
        extras = sorted(extensions(xs, args.bound))
        hits += len(extras)
        print('base', *xs, 'extensions', len(extras), *extras, flush=True)
    print(f'height {args.bound} bases_up_to_sign {len(bases)} extensions {hits}')


if __name__ == '__main__':
    main()
