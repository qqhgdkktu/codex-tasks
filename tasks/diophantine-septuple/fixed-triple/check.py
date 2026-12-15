"""Finite checks for the fixed-triple paper. Standard Python 3.10+."""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, prod, comb
from pathlib import Path
import csv

if not __debug__:
    raise SystemExit("Enable assertions")

def square(x):
    return x >= 0 and all(isqrt(k)**2 == k for k in (x.numerator, x.denominator))

def regular(a, b, c, d, e):
    return (a*b*c*d*e + 2*a*b*c + a+b+c-d-e)**2 == 4*(1+a*b)*(1+a*c)*(1+b*c)*(1+d*e)

def add(A, B):
    if A is None or B is None:
        return B if A is None else A
    x,y = A
    u,v = B
    if x == u and y == -v:
        return None
    m = (v-y)/(u-x) if x != u else (3*x*x+1202*x-4469256)/(2*y)
    z = m*m-601-x-u
    w = m*(x-z)-y
    assert w*w == (z+2673)*(z-972)*(z-1100)
    return z,w

def times(n,A):
    B = None
    for _ in range(n):
        B = add(B,A)
    return B

def mul(poly, q, p):
    # Homogeneous coefficients ordered from highest to lowest exponent of Y.
    return [q*x+p*y for x,y in zip(poly+[0],[0]+poly)]

def main():
    with (Path(__file__).resolve().parents[1]/'unbounded/S3457.csv').open() as f:
        name, entries, *_ = next(csv.reader(f))
    T = set(map(Q, entries.split()))
    assert name == 'S3457' and len(T)==6 and 0 not in T
    assert all(square(1+x*y) for x,y in combinations(T,2))
    a,b,c = Q(-55,36), Q(-27,20), Q(5,9)
    P = Q(0), Q(53460)
    S = Q(1296), Q(15876)
    assert a*b*c*1296 == 1485 and times(3,S) is None and times(2,S) is not None
    assert (1+a*b)*(1+a*c)*(1+b*c)==(S[1]/46656)**2
    orb = [add(times(5,P),times(i,S))[0]/1485 for i in range(3)]
    assert {a,b,c,*orb} == T
    assert all(regular(a,b,c,x,y) for x,y in combinations(orb,2))
    for x in T:
        # Cases where a linear form vanishes.
        assert any(not square(1-y/x) for y in T)
    print("S3457: 15 pair tests, 3 regular pairs in the orbit, 6 branch exclusions")
    for nodal,ram in [(False,8),(True,4)]:
        cap = ram + (2 if nodal else 0)
        pairs = [(m,n) for m in range(1,cap+1) for n in range(1,m+1)
                 if gcd(m,n)==1 and m*m+n*n <= cap]
        assert pairs == [(1,1),(2,1)]
        print("nodal",nodal,"absolute primitive slopes up to interchange",pairs)
    assert all(abs(t) < 2 for t in T)
    D = prod(t.denominator for t in T)
    assert D < 10**62
    k = 1000
    m = sum(comb(6,i)*((k-i)//2+1) for i in range(7))-1
    assert m == 31951 and m < 10**5 and 4*16*D < 10**65
    assert 5*m + 65*m*m < 66*m*m
    assert 6 + 66*m*m < 67*m*m and m + 67*m*m < 68*m*m
    assert 32*k + 62*32 + 64*67*m*m < 4300*m*m < 10**13
    print("order",m,"functions",m+1,"norm degree at most",32*k)
    F = [1,0]  # Y
    R = 1
    sf = []
    for t in sorted(T):
        p,q = t.numerator,t.denominator
        F = mul(F,q,p)
        u = next(k for k in range(1,101) if q%k==0 and isqrt(q//k)**2*k==q)
        sf.append(u)
        R *= u*(abs(p)+q)
    assert len(F)==8 and gcd(*F)==1 and F[-1]==0
    M = max(map(abs,F))
    assert M==234257407184254896620301696885336144123508310812169037663217
    # Rational lower bound for e from its Taylor polynomial, and 2.301 < log 10.
    from math import factorial
    lower = sum(Q(1,factorial(i)) for i in range(10))
    upper = lower + Q(11,10*factorial(10))
    assert upper**2301 < 10**1000 and 10**5000 < lower**11513
    assert M**5 < lower**684 and R < lower**288
    print("primitive F, coefficients by increasing X exponent", F)
    print("squarefree parts",sf,"R",R)
    print("h(F) < 136.8, log(R)/2 < 144, 2.301 < log(10) < 2.3026")
    scale = 10**10446
    h0 = Q(5792,1000)*scale
    assert Q(m-500,m)*h0 - 10**13*Q(11513,5000) > Q(2476,1000)*Q(11513,5000)*scale
    assert h0-1 > Q(2515,1000)*Q(11513,5000)*scale
    assert 144 + Q(1378,10)*Q(42,10)*10**10444 < h0
    print("log10 |N| > 2.476 * 10^10446 and log10 d > 2.515 * 10^10446")
    print("C <= 4.20 * 10^10444 would suffice; no such bound proved here")

if __name__ == "__main__":
    main()
