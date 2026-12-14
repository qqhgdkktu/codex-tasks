"""Exact residue images at 83^3 and an independent lower bound on three Jacobian ranks."""
from check import T, square, primes
from replay import rows, size, here
from consequences import vp
from itertools import combinations
from math import prod, isqrt
from fractions import Fraction as Q
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")

def red(t,p):
    return t.numerator*pow(t.denominator,-1,p)%p


def rt(t):
    assert t>0 and square(t)
    return Q(isqrt(t.numerator),isqrt(t.denominator))


def residue_images():
    k=83**3
    assert k==571787
    assert (83,42) in [tuple(map(int,l.split())) for l in (here/"periods.txt").read_text().splitlines()]
    assert not square(T[1]/T[2]) and all(not square(1+t*t) for t in T)
    sq={t*t%83 for t in range(83)}
    lifts=[z for z in range(83) if all((1+red(t,83)*z)%83 in sq for t in T)]
    assert lifts==[0,8,19,39,70] and all((1+red(t,83)*z)%83 for z in lifts for t in T)
    print("All local finite abscissae mod 83",lifts)
    assert len({red(z,83) for z in (Q(0),)+T})==7
    assert all(red(1+u*v,83) for u,v in combinations(T,2))
    assert tuple(red(T[i],k) for i in [0,3,5])==(87438,267019,55265)
    for h in (1,2,3):
        M=12*prod(q for q,r in rows(h))
        size(h,M)
        assert M%42==0 and vp(M//42,83)>=2
        for indices in combinations((0,3,5),h):
            active=tuple(T[i] for i in (1,2,4)+indices)
            centers=[Q(0)]+[t for t in T if t not in active]
            assert len(centers)==4-h
            assert len({red(z,k) for z in centers})==len(centers)
            for z in centers:
                for t in active:
                    s=rt(1+t*z)
                    assert red(s,k)**2%k==red(1+t*z,k) and red(s,83)
            print("outer",indices,"x residues",[red(z,k) for z in centers],
                  "signed residues",len(centers)*2**(3+h))


def elliptic(indices):
    # For 4 factors, s=x/(1+t0*x) converts the quartic to a split cubic.
    t0=T[indices[0]] if len(indices)==4 else Q(0)
    ts=[T[i]-t0 for i in indices[-3:]]
    k=prod(ts)
    coeff=[k/t for t in ts]
    points=[]
    for z in [Q(0)]+[t for i,t in enumerate(T) if i not in indices]:
        s=z/(1+t0*z)
        u,v=k*s,k*prod(rt(1+t*s) for t in ts)
        assert v*v==prod(u+t for t in coeff)
        points.append((u,v))
    return coeff,points


def vector(coeff,pts,p,ell):
    if any(t.denominator%p==0 for t in coeff) or any(t.denominator%p==0 for q in pts for t in q):return
    f=[red(t,p) for t in coeff]
    if len(set(f))<3:return
    sq={t*t%p for t in range(1,p)}
    order=1+sum(1 if not y else 2 if y in sq else 0
                for x in range(p) for y in [prod(x+t for t in f)%p])
    if order%ell or order%(ell*ell)==0:return
    A=sum(f)%p
    B=sum(u*v for u,v in combinations(f,2))%p
    def add(P,Q):
        if P is None:return Q
        if Q is None:return P
        x,y=P; z,w=Q
        if x==z:
            if (y+w)%p==0:return None
            m=(3*x*x+2*A*x+B)*pow(2*y,-1,p)%p
        else:m=(w-y)*pow(z-x,-1,p)%p
        x3=(m*m-A-x-z)%p
        return x3,(m*(x-x3)-y)%p
    def mul(n,P):
        Q=None
        while n:
            if n&1:Q=add(Q,P)
            P=add(P,P); n>>=1
        return Q
    images=[mul(order//ell,(red(x,p),red(y,p))) for x,y in pts]
    G=next((P for P in images if P is not None),None)
    if G is None:return
    log={mul(n,G):n for n in range(ell)}
    assert len(log)==ell and mul(ell,G) is None
    return tuple(log[P] for P in images)


def rank_lower(indices,ell=5):
    coeff,pts=elliptic(indices)
    basis={}
    support=[]
    for p in primes:
        if p<13 or p==ell: continue
        row=vector(coeff,pts,p,ell)
        if not row:continue
        v=list(row)
        for col,b in sorted(basis.items()):
            v=[(t-v[col]*s)%ell for t,s in zip(v,b)]
        if any(v):
            i=next(i for i,t in enumerate(v) if t)
            basis[i]=[t*pow(v[i],-1,ell)%ell for t in v]
            support.append((p,row))
        if len(basis)==len(pts):break
    print("elliptic quotient",indices,"rank at least",len(basis),"reductions",support)
    return len(basis)


def ranks():
    bounds={I:rank_lower(I) for m in (3,4) for I in combinations(range(6),m)}
    assert Counter(n for I,n in bounds.items() if len(I)==3)=={1:1,3:9,4:10}
    assert Counter(n for I,n in bounds.items() if len(I)==4)=={2:3,3:12}
    for size0,expected in [(4,{12:3,17:9,19:3}),(5,{44:3,52:3}),(6,{110:1})]:
        hist=Counter()
        for I in combinations(range(6),size0):
            lower=sum(n for J,n in bounds.items() if set(J).issubset(I))
            hist[lower]+=1
            if (size0==4 and set((1,2,4)).issubset(I)):assert lower==12
        assert hist==expected
        print("subset size",size0,"elliptic contribution to the lower bound",dict(hist))
    return bounds


if __name__=="__main__":
    residue_images()
    ranks()
