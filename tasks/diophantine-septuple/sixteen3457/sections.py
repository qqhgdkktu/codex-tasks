"""Reconstruct the quartic corrections and test all ternary coordinate sections.

No Sage imports. The input directory is either the published data/ folder or
the output of run.py --generate. Coordinates of an element of K are rational
numbers in the basis (1, sqrt(k)). Indices j and i below start at zero.
"""
import json
import sys
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def scale(a, n):
    return a[0]*n, a[1]*n


def mul(a, b, k):
    return a[0]*b[0]+k*a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def bezout(a, b):
    x, y, z, w = 1, 0, 0, 1
    while b:
        q = a//b
        a, b = b, a-q*b
        x, z = z, x-q*z
        y, w = w, y-q*w
    return (a,x,y) if a >= 0 else (-a,-x,-y)


def row_basis(rows):
    # Upper triangular row Hermite normal form, derived from the two
    # determinantal divisors rather than a matrix-library call.
    d, t = 0, 0
    for a,b in rows:
        d,u,v = bezout(d,a)
        t = u*t+v*b
    det = gcd(*(a*y-b*x for (a,b),(x,y) in combinations(rows,2)))
    assert d and det and det%d == 0
    h = det//d
    t %= h
    assert all(a%d == 0 and (b-a//d*t)%h == 0 for a,b in rows)
    return d,t,h


def correction(k, a, x, y, rec, support):
    def outside_sqrt(n):
        n = abs(n)
        assert n
        for p in support:
            while n%p == 0:
                n //= p
        r = isqrt(n)
        assert r*r == n
        return r

    D = lcm(*(c.denominator for c in a))
    A = tuple(int(c*D**2) for c in a)
    g = gcd(*A)
    C = (A[0]//g, A[1]//g)
    u = outside_sqrt(g)
    n = outside_sqrt(C[0]**2-k*C[1]**2)
    gens = [x,scale(y,Q(u*n,D)),scale(mul(y,C,k),Q(u,D))]
    gens += [(k*b,a) for a,b in gens]
    L = lcm(*(r.denominator for z in gens for r in z))
    d,t,h = row_basis([(int(a*L),int(b*L)) for a,b in gens])
    f,v1,v2,w = map(int,rec["pre"])
    p,q = d*v1,t*v1+h*v2
    assert p*p-k*q*q == f*d*h*w*w
    value = Q(p,L),Q(q,L)
    for line in rec["terms"]:
        value = mul(value,tuple(map(int,line[:2])),k)
    return value


def local_class(z, p, k, r):
    # Compute valuation parity and unit modulo p by Hensel lifting the
    # chosen square root. Certify the valuation before reducing the unit.
    L = lcm(*(q.denominator for q in z))
    a,b = (int(q*L) for q in z)
    assert a*a-k*b*b != 0 and r%p and (r*r-k)%p == 0
    parity = 0
    while L%p == 0:
        parity ^= 1
        L //= p
    modulus = p
    while (a+b*r)%modulus == 0:
        modulus *= p
        r = (r - (r*r-k)*pow(2*r,-1,modulus)) % modulus
        assert (r*r-k)%modulus == 0
        parity ^= 1
    assert (a+b*r) % (modulus//p) == 0
    return parity, ((a+b*r)//(modulus//p)*pow(L,-1,p)) % p


def check_section(diagonal, omit, p, r, k):
    assert 2 < p <= 10**10 and all(p%q for q in range(2,isqrt(p)+1))
    blocks = [[],[]]
    for name,z in zip("XYZW",diagonal):
        if name != omit:
            e,u = local_class(z,p,k,r)
            assert u
            blocks[e].append(u)
    assert sorted(map(len,blocks)) == [1,2]
    u,v = max(blocks,key=len)
    assert pow(-u*v,(p-1)//2,p) == p-1


def run(root, folder, witnesses):
    def read(f):
        return json.loads(f.read_text())

    sel = read(root/"unbounded/genus2/certificates/fast_cert.json")["selmer"]
    source = read(root/"rank3457/quadratic/twistpt.json")
    basis = sel["basis"]
    small = set(map(int,sel["support"]))
    ram = {83, 13234170386381156402005167672137, 2, 617,
           72894889972573232047641185365727191}
    support = small | ram | {317,353,433,887}
    assert len(support) == 80
    charts = read(folder/"midnorm.json")["charts"]
    cor = read(folder/"quartic.json")
    bundle = folder/"conics.json"
    values = read(bundle) if bundle.exists() else None
    tests = {tuple(key):v for key,v in read(witnesses)}
    assert len(tests) == 168
    cap = max(p for case in tests.values() for p,r in case.values())
    if folder == Path(__file__).resolve().parent/"data":
        assert cap <= 79
    count = 0
    for group in charts:
        l,m = group["l"],group["m"]
        k = int(source[l]["d"])
        def rad(i):
            n = prod(int(b["coords"][i]) for j,b in enumerate(basis) if m>>j & 1)
            t = -1 if n < 0 else 1
            for p in small:
                while n%p == 0:
                    n //= p
                    t = t//p if t%p == 0 else t*p
            assert isqrt(abs(n))**2 == abs(n)
            return tuple(Q(q)*t for q in source[l]["alpha"][i])

        for j in range(4):
            def first(i):
                tag = f"{m}-{j}-{i}"
                z = values[tag] if values else read(folder/"quadratic"/(tag+".json"))
                return [tuple(map(Q,h)) for h in z]
            a = rad(0)
            x,y = first(0)
            t = correction(k,a,x,y,cor[str(m)][j],support)
            for i in [1,2,3]:
                b = rad(i)
                P,_ = first(i)
                for sign in [1,-1]:
                    c = scale(mul(t,add(x,scale(P,sign)),k),2)
                    assert any(c)
                    diag = [(Q(1),Q(0)),scale(b,-1),scale(c,-1),mul(mul(a,b,k),c,k)]
                    case = tests.pop((m,j,i,sign))
                    assert sorted(case) == list("WXYZ")
                    for omit,(p,r) in case.items():
                        check_section(diag,omit,p,r,k)
                        count += 1
    assert not tests and count == 672
    print("168 quadrics, 672 coordinate sections: all excluded at split odd primes <=", cap)


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    if len(sys.argv) <= 2:
        root = Path(sys.argv[1]) if len(sys.argv) == 2 else here.parent
        run(root,here/"data",here/"data/sections.json")
    elif len(sys.argv) == 4:
        run(*map(Path,sys.argv[1:]))
    else:
        raise SystemExit("usage: sections.py [task-root [generated-directory witness-file]]")
