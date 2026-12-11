"""Upper bounds by split 2-descent on y^2 = x(x+n^2)(x+m^2)."""
from math import gcd
from functools import lru_cache


@lru_cache(maxsize=None)
def primes_of(n):
    if n <= 0:
        raise ValueError('positive argument required')
    primes = []
    p = 2
    while p*p <= n:
        if n % p == 0:
            primes.append(p)
            while n % p == 0:
                n //= p
        p = 3 if p == 2 else p + 2
    if n > 1:
        primes.append(n)
    return tuple(primes)


def nonsquare(d, p):
    """Assumes p is an odd prime."""
    return pow(d, (p-1)//2, p) == p-1


def rank(rows):
    basis = {}
    for value in rows:
        while value:
            pivot = value.bit_length()
            if pivot not in basis:
                basis[pivot] = value
                break
            value ^= basis[pivot]
    return len(basis)


def v2(x):
    if not x:
        raise ValueError('zero has no finite valuation')
    return (x & -x).bit_length()-1


def class2(x):
    v = v2(x)
    u = (x >> v) % 8
    return (v % 2) | (u & 2) | (4 if u in (3,5) else 0)


def dyadic_classes(roots):
    classes = {0}
    for i, ei in enumerate(roots):
        distances = [ei-e for e in roots if e != ei]
        ts = [class2(ei-e) if e != ei else class2(distances[0]*distances[1])
              for e in roots]
        classes.add(ts[0] | ts[1] << 3)
        for t in range(-2, max(map(v2, distances))+3):
            # x = ei + 2^t*u. Multiply all differences by the square 4.
            for u in (1,3,5,7):
                ds = [4*(ei-e)+(u << (t+2)) for e in roots]
                if not all(ds) or any(v2(d) > t+2 for d in ds):
                    continue
                a,b,c = map(class2,ds)
                if a^b^c == 0:
                    classes.add(a | b << 3)
    return classes


def rank_bound(m,n):
    if not (m > n > 0 and gcd(m,n) == 1):
        raise ValueError('expected coprime m > n > 0')
    roots = (0,-n*n,-m*m)
    basis = [-1]+sorted({2}.union(*(primes_of(v) for v in (m,n,m-n,m+n))))
    size = len(basis)
    def coord(i, mask):
        return (mask, mask << size, mask ^ (mask << size))[i]

    # The third difference x + m^2 is positive except at the smallest root,
    # where its replacement by the product of the other differences is positive.
    eqs = [coord(2,1)]
    for bit,p in enumerate(basis[2:],start=2):
        i,j,k = (0,1,2) if n%p == 0 else (0,2,1) if m%p == 0 else (1,2,0)
        val = 1 << bit
        chi = sum(1 << r for r,d in enumerate(basis) if d != p and nonsquare(d,p))
        eqs.append(coord(k,val))
        if not nonsquare(roots[i]-roots[k],p):
            eqs.append(coord(k,chi))
        else:
            delta = roots[i]-roots[j]
            odd = False
            while delta%p == 0:
                odd = not odd
                delta //= p
            eqs.append(coord(i,val) ^ (coord(k,chi) if odd else 0))

    local = dyadic_classes(roots)
    masks = [sum(1 << j for j,d in enumerate(basis) if class2(d) & (1 << b))
             for b in range(3)]
    for test in range(1,64):
        if all((t & test).bit_count()%2 == 0 for t in local):
            row = 0
            for b in range(6):
                if test & (1 << b):
                    row ^= coord(b//3,masks[b%3])
            eqs.append(row)
    bound = 2*size - rank(eqs) - 2
    if bound < 0:
        raise ArithmeticError('bound contradicts rational two-torsion')
    return bound
