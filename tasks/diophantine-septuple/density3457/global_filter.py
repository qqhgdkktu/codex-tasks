"""Global screens from the common elliptic orbit and residue classes.
The prior Mordell-Weil sieve certificates are replayed by verify.sh.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from math import gcd,isqrt,prod
import json,sys
from orbit import elliptic
from seventh import H,data
from sample import square
SIEVE=Path(__file__).resolve().parents[1]/"unbounded/elliptic"
sys.path.insert(0,str(SIEVE))
from verify import law, P, S, A, B, C
from verify_uniform import projective
if not __debug__:
    raise SystemExit("Assertions required")

def seed():
    # Projective compatibility at 103 fixes the translate. Three further
    # primes leave m = +/-1 (mod 12), regardless of n.
    rows=list(product(range(1,12,2),range(3),range(1,12,2)))
    counts=[]
    for p,r in ((103,4),(199,3),(13,6),(23,12)):
        orb,ok=projective(p,r)
        rows=[(m,j,n) for m,j,n in rows if all(ok(orb[m%r][j],a) for a in orb[n%r])]
        counts.append(len(rows))
    assert counts==[36,28,24,12]
    assert set(rows)==set(product([1,11],[0],range(1,12,2)))
    print("Index sieve at 103, 199, 13, 23:",counts)
    add,mul=law()
    X,Y=mul(12,P)
    z=-X/Y
    assert add(P,(X,Y))[0]==B/X+2*C/X**2+2*P[1]/(z*X)
    for p,s in [(2,3),(3,2),(5,1)]:
        def val(q):
            return H.split(q.numerator,p)[0]-H.split(q.denominator,p)[0]
        assert (val(z),val(X))==(s,-2*s)
        assert min(2*s,4*s,val(2*P[1])+s)>=val(Q(1485))
    u,v=S
    assert 3*u*u+2*A*u+B==67*2*v
    for t in (0,1,2,3):
        assert t**3+A*t**2+B*t+C-(v+67*(t-u))**2==(t-u)**3
    assert P[1]-v+67*u==124416==2**9*3**5

def interval(a,b):
    return [p for p in range(a,b+1) if all(p%q for q in range(2,isqrt(p)+1))]

def rank(M):
    # First column (b0,b1), second (b2,b3).
    u,v=M%4,M//4
    return 0 if M==0 else (1 if u==v or u*v==0 else 2)

def span():
    spaces={frozenset([0])}
    for v in range(1,16):
        spaces|={W|frozenset(x^v for x in W) for W in spaces}
    assert len(spaces)==67
    scores={}
    for W in spaces:
        rate=Q(sum(2**rank(x) for x in W),4*len(W))
        r=len(W).bit_length()-1
        scores[r]=max(rate,scores.get(r,0))
    assert max(scores.values())==Q(13,16) and scores[4]==Q(43,64)
    assert [sum(rank(x)==r for x in range(16)) for r in range(3)]==[1,9,6]
    print("All 67 subspaces, maxima by dimension:",sorted(scores.items()))
    # Columns are valuations of (385,-5) and (5,-10).
    masks={((a^b),(c^a),a,(a^c^d)) for a,b,c,d in product([0,1],repeat=4)}
    assert len(masks)==16
    assert all(not square(Q(x*y)) for x in [5,-10,-2] for y in [1,-3,-11,33])
    T=data()[0][1:]
    basis=[a/Q(5,9) for a in T if a!=Q(5,9)]+[-1,5,77,2]
    all_products=[Q(1)]
    for q in basis:
        all_products+=[u*q for u in all_products]
    assert len(all_products)==512 and sum(map(square,all_products))==1
    print("S3457 independent rational classes: 9")
    return T

def half(p):
    # Compare all four halves with the Kummer column-space test.
    _,mul=law(p)
    sq={t*t%p:t for t in range(1,p)}
    ab,ac=sq[-3%p],sq[-11%p]
    def delta(x):
        return int((x+2673)%p not in sq)+2*int((x-972)%p not in sq)
    def bits(a,b):
        return int(a%p not in sq)+2*int(b%p not in sq)
    U=bits(385,-5)
    V=bits(5,-10)
    cols={0,U,V,U^V}
    vectors=[]
    for i,j in product((-1,1),repeat=2):
        a,b=i*ab,j*ac
        u,v,w=-9*a*b,18*a,10*b
        x=(u*v+u*w+v*w)%p
        y=(-53460-(u+v+w)*x)%p
        assert (y*y-(x+2673)*(x-972)*(x-1100))%p==0
        assert mul(2,(x,y))==(0,53460%p)
        vectors.append(delta(x))
    assert set(vectors)=={t^vectors[0] for t in cols}
    return 0 in vectors

def third(p):
    # For 3R=P the intermediate 2R has a different abscissa from R.
    # Enumerating one sign suffices since the target abscissa is zero.
    sq={t*t%p:t for t in range(1,p)}
    for x in range(p):
        val=((x+2673)*(x-972)*(x-1100))%p
        if val not in sq:
            continue
        y=sq[val]
        m=(3*x*x+1202*x-4469256)*pow(2*y,-1,p)%p
        u=(m*m-601-2*x)%p
        if u==x:
            continue
        v=(m*(x-u)-y)%p
        if ((v-y)**2-(601+u+x)*(u-x)**2)%p==0:
            return True
    return False

def screen(T):
    M=4*prod(q for q,r in json.loads((SIEVE/"uniform.json").read_text()))
    M5=38*prod(q for q,r in json.loads((SIEVE/"cert.json").read_text()))
    assert M%12==M5%12==M5%30==0
    family=[];fixed=[]
    totals=[0]*6
    support=set.union(*(H.factors(a.numerator*a.denominator) for a in T))
    for p in interval(13,47947):
        if p%3!=1 or pow(p,5,11)!=1:
            continue
        def split(a):
            k=a.numerator*a.denominator*5
            return pow(k,(p-1)//2,p)==1
        units=all(split(a) for a in T)
        cube=pow(3,(p-1)//3,p)==1
        check_order=p<=3853 or units or p in support
        if not check_order:
            continue
        order=len(elliptic(p)[0])
        if p<=3853 and gcd(order,M)==1:
            family.append((p,order))
        if p in support:
            # At a zero or pole, 3(5 or 5+/-1)P=O.
            assert any(k%order==0 for k in (12,15,18)) and gcd(order,M5)>1
            continue
        if not units:
            continue
        fourth=half(p)
        twelfth=fourth and third(p)
        if gcd(order,6)==1:
            assert cube and twelfth
        stages=(True,cube,cube and fourth,twelfth,gcd(order,6)==1,gcd(order,M5)==1)
        assert sorted(stages,reverse=True)==list(stages)
        totals=[x+y for x,y in zip(totals,stages)]
        if p in (67,181,1321):
            print("Example",p,order,stages)
        if stages[-1]:
            fixed.append((p,order))
    assert totals==[141,40,26,19,14,1]
    print("First family order survivor (order test only):",family)
    print("S3457 cumulative screens through 47947 (all entries units):",totals)
    print("S3457 survivors:",fixed)
    assert family==[(3853,313)] and fixed==[(47947,4003)]

if __name__=="__main__":
    seed()
    screen(span())
