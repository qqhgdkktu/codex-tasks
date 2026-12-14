"""Exact necessary-condition certificate. Run with sage -python verify.py.

Each factorization is multiplied back. No numerical root finder, modular
completeness assumption or irreducibility test enters the argument.
"""
from functools import lru_cache
from itertools import combinations as pairs, permutations, product
from math import isqrt, gcd
from collections import Counter
import json
from sage.all import QQ, PolynomialRing, matrix, vector, prod

def check(ok, *msg):
    if not ok:
        raise ArithmeticError(msg)

def e(seq, n):
    return sum(prod(v) for v in pairs(seq, n))

def r5(seq):
    return (sum(seq)-prod(seq))**2-4*(1+e(seq, 2)+e(seq, 4))

def r4(seq):
    return 2*sum(v*v for v in seq)-sum(seq)**2-4*prod(seq)-4

def identities():
    A = PolynomialRing(QQ, names='p,q,r,u,v,B,T')
    p,q,r,u,v,B,T = A.gens()
    Y = [p,q,r,u]
    f = (sum(Y)+T*(1-prod(Y)))**2-4*(1+e(Y,2)+prod(Y)+T*(sum(Y)+e(Y,3)))
    check(f == r5(Y+[T]) and f.subs({T:0})==r4(Y))
    check(f.discriminant(T)==16*prod(1+i*j for i,j in pairs(Y,2)))
    def M(d,k,w):
        return matrix([[k*k-4*w,-2*k,1], [-2*k,2*d*k+2-4*w,-2*d], [1,-2*d,d*d]])
    def col(x):
        return vector([1,x,x*x])
    d=p*q*r
    k=2*d+p+q+r
    w=(1+p*q)*(1+q*r)*(1+r*p)
    m=M(d,k,w)
    check(col(u)*m*col(v) == r5(Y+[v]) == (d*u*v+k-u-v)**2-4*w*(1+u*v))
    check(m.det()==-2*prod(b*c*(a*a-a*(b+c)-2)-1 for a,b,c in [(p,q,r),(q,r,p),(r,p,q)]))
    check((d*k-1)**2-4*w*(1+d*d)==d**2*((p+q+r)**2-4*(p*q+p*r+q*r)-12)-6*d*(p+q+r)-4*(p*q+p*r+q*r)-3)
    y=p-(2+1/B)/p
    d=p*B
    w=(B+1)**2*(p**2-1/B)
    check((B+1)*(1+p*y+p*p*B)==w)
    m=M(d,2*d+p+y,w)
    U=m*col(u)
    V=m*col(v)
    check((U[1]*V[2]-U[2]*V[1])/(u-v)==4*(B+1)*(B*p*p-1)/B*(B*B*(1+p*u)*(1+p*v)-(1+B)**2))
    check(r5([p,-1/p,r,u,v])==(p-1/p-r-u-v-r*u*v)**2)
    check(r4([p,-1/p,r,u])==(p-1/p-r-u)**2)
    print("Source identities OK")

R = PolynomialRing(QQ, names=('h','s','t','z'), order='degrevlex')
h,s,t,z=R.gens()
L=h+1
D=L/h
K=(s+1)**2/s
X=h+D*K
ell=(X,D*(s+1)-1,D*(s+1)/s-1,L*t-1,L/t-1,L*z-1,L/z-1)
F=s*(t-1)**2*(z-1)**2-4*t*z*(s+1)**2

def scaled5(v):
    return (X**2*sum(v)-prod(v))**2-4*X**3*(X**2+X*e(v,2)+e(v,4))

def cycle():
    check(ell[1]*ell[2]==X/h and X==(h+s+1)*(h*s+s+1)/(h*s))
    for j,k in product([3,4],[5,6]):
        check(scaled5(ell[:3]+(ell[j],ell[k]))==X**4*L**4*F/(h*h*s*t**(2*(j-3))*z**(2*(k-5))))
    check(F.subs({t:-s})==s*(s+1)**2*(z+1)**2)
    check(F.subs({t:-1/s})==(s+1)**2*(z+1)**2/s)
    check(F.discriminant(z)==16*t*(s+1)**2*(s+t)*(s*t+1))
    print("Cycle identities and guards OK")

def inner(i):
    # The loose entry and both opposite pairs, with z+1/z eliminated.
    A=ell[i]
    U=L*(t+1/t)-2
    W=L*(2+4*K*t/(t-1)**2)-2
    V=h*(h+2)-U
    N=h*(h+2)-W
    e1=U+W+A
    e2=V+N+U*W+A*(U+W)
    e4=V*N+A*(V*W+N*U)
    e5=A*V*N
    w=(X**2*e1-e5)**2-4*X**3*(X**2+X*e2+e4)
    check((w-scaled5((A,)+ell[3:])).numerator()%F==0)
    return w

def star(i,j):
    u,v=[ell[k] for k in range(3) if k!=i]
    w=ell[{3:4,4:3,5:6,6:5}[j]]
    m=u*v*w
    y=u+v+w
    b=u*v+u*w+v*w
    return m*m*(y*y-4*b-12*X)-6*m*y*X**2-4*b*X**3-3*X**4

# All discarded factors are nonzero on the chart.
guards=(h,s,t,z,h+1,h+s+1,h*s+s+1,s+1,s-1,t+1,t-1,s+t,s*t+1)
def split(poly, exclude=guards):
    p=R(poly)
    check(p!=0,"zero projection")
    factors=p.factor()
    check(factors.unit()*prod(a**n for a,n in factors)==p,"bad product")
    return tuple(a for a,n in factors if a not in exclude)

@lru_cache(None)
def constraint(label):
    i,j=map(int,label)
    f=inner(3-i-j) if j<3 else star(i,j)
    check(not split(f.denominator(), (h,s,t,z,t-1)))
    out=set()
    for a in split(f.numerator()):
        if a.degree(z)>0:
            out.update(split(a.resultant(F,z)))
        else:
            out.add(a)
    check(all(a.degree(z)==0 and a.degree(h)>0 for a in out))
    return tuple(sorted(out))

@lru_cache(None)
def projection(i,j):
    out=set()
    for a,b in product(constraint(i),constraint(j)):
        out.update(split(a.resultant(b,h)))
    check(all(f.degree(h)==0 and f.degree(z)==0 for f in out))
    return frozenset(out)

def divisors(n):
    n=abs(int(n))
    check(n>0)
    return {j for i in range(1,isqrt(n)+1) if n%i==0 for j in (i,n//i)}

univariate=set()
@lru_cache(None)
def rational_roots(poly):
    # No assumption of irreducibility. Evaluate all rational-root candidates.
    check(poly.degree(s)>0 and all(poly.degree(x)==0 for x in (h,t,z)))
    univariate.add(poly)
    f=poly.univariate_polynomial()
    check(all(c.denominator()==1 for c in f.list()))
    roots=set()
    while f[0]==0:
        roots.add(QQ(0))
        f=f.shift(-1)
    if f.degree()>0:
        for a,b in product(divisors(f[0]),divisors(f.leading_coefficient())):
            if gcd(a,b)>1:
                continue
            for v in [QQ(a)/b,-QQ(a)/b]:
                if not f(v):
                    roots.add(v)
    return frozenset(roots)

@lru_cache(None)
def project_t(f,g):
    v=f.resultant(g,t)
    return frozenset(x for a in split(v,()) for x in rational_roots(a))

def orbit(edges):
    # Keep the pivot fixed. Interchange q,r and apply the eight symmetries
    # of the fixed four-cycle. Prefer to eliminate z as seldom as possible.
    reps=set()
    for outside in [(0,1,2),(0,2,1)]:
        for perm in permutations((3,4,5,6)):
            if set(perm[:2]) not in ({3,4},{5,6}):
                continue
            p=outside+perm
            reps.add(tuple(sorted(''.join(sorted((str(p[i]),str(p[j])))) for i,j in edges)))
    return min(reps,key=lambda e:(sum(x[1]>'4' for x in e),sum(x[1]=='5' for x in e),sum(x[1]=='3' for x in e),e))

def extensions():
    base={(i,j)for i in [3,4]for j in [5,6]}
    possible=[ij for ij in pairs(range(7),2) if ij[0]<3]
    orbits=Counter()
    for edges in pairs(possible,3):
        g=base|set(edges)
        if not any(set(pairs(v,2))<=g for v in pairs(range(7),3)):
            orbits[orbit(edges)]+=1
    check((sum(orbits.values()),len(orbits))==(298,36))
    return orbits
def dyadic(f):
    check(f.degree(s)==5 and f.degree(t)==8 and len(f.dict())==31)
    g,=constraint("04")
    check(g.degree(h)==2 and g.discriminant(h)==16*(s+1)**2*(s+t)**2*(s*t+1)**2*(s*t*t+s*s+2*s*t-s+1))
    # F has integral coefficients. Each term is an odd unit times 2^v s^i t^j.
    rows=[]
    for (_,i,j,_),c in f.dict().items():
        v=int(c.valuation(2))
        rows.append((int(i),int(j),v,int(c/2**v)))
    def face(sign,b,n0,ends):
        def w(row,n):
            i,j,v,_=row
            return v+2*sign*n*i+b(n)*j
        def gaps(n):
            values=[w(row,n) for row in rows]
            return [x-min(values) for x in values]
        a=gaps(n0)
        slopes=[w(r,n0+1)-w(r,n0) for r in rows]
        ref=min((i for i,x in enumerate(a) if x==0),key=slopes.__getitem__)
        slopes=[d-slopes[ref] for d in slopes]
        check(min(slopes)>=0,"bad affine support")
        js=[r[1] for r,gap,d in zip(rows,a,slopes) if gap==0 and d==0]
        check(min(js)==ends[0] and max(js)==ends[1],js,ends)
        return a,slopes
    # Ties for v(s)=-2n. Endpoints span all exponents of t, hence every
    # other b has a unique minimum (also check uniqueness at each joint).
    neg=[(lambda n:2*n-2,(0,2)),(lambda n:0,(2,4)),(lambda n:1-n,(4,8))]
    pos=[(lambda n:n-2,(0,2)),(lambda n:2-n,(2,4)),(lambda n:-n,(4,8))]
    for sign,faces in [(1,pos),(-1,neg)]:
        for index,(b,ends) in enumerate(faces):
            a,d=face(sign,b,2,ends)
            for j in ends:
                check(sum(row[1]==j and gap==0 for row,gap in zip(rows,a))==1)
            if sign<0:
                if index==1:
                    check(sum(x==0 for x in a)==sum(x==0 and y==0 for x,y in zip(a,d))==3)
                # The two other negative-sign faces are excluded by the
                # cycle equation and the discriminant of the 04 equation.
                continue
            for n in (2,3):
                gaps=[x+(n-2)*y for x,y in zip(a,d)]
                if n==3:
                    check(all(x>=3 or y==0 for x,y in zip(gaps,d)))
                residues={sum(c*u**j*2**gap for (_,j,_,c),gap in zip(rows,gaps) if gap<3)%8
                          for u in (1,3,5,7)}
                check(residues=={((5,5,4) if n==2 else (6,2,4))[index]},residues)
    print("Residual support, residues and discriminant OK")
    print("Residual polynomial",f)

def certify():
    identities()
    cycle()
    reps=extensions()
    surviving=[]
    possible=set()
    for edges,mult in sorted(reps.items()):
        domains=sorted([projection(i,j) for i,j in pairs(edges,2)],key=len)
        common=set.intersection(*map(set,domains))
        rational=set()
        for f in sorted(domains[0]-common):
            other=next(d for d in domains if f not in d)
            for g in sorted(other):
                rational.update(project_t(f,g))
        rational.difference_update([0,-1,1])
        check(not any(x.is_square() and (1+x).is_square() for x in rational),edges,rational)
        possible.update(rational)
        surviving.extend((edges,f) for f in common)
        print(*edges,"multiplicity",mult,"factors",list(map(len,domains)),"shared",len(common),"s",sorted(rational))
    check(len(surviving)==1 and surviving[0][0]==("01","04","16"))
    dyadic(surviving[0][1])
    print("Distinct final resultant calls",project_t.cache_info().misses)
    print("Distinct univariate factors",len(univariate))
    print("Candidates outside {0,1,-1}",sorted(possible))
    print("All",sum(reps.values()),"labelled choices in",len(reps),"orbits excluded.")

if __name__=="__main__":
    certify()
