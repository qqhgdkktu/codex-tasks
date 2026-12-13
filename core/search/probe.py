from common import *
from collections import Counter

def prs(N):
    return [p for p in range(5,N+1,2) if all(p%q for q in range(3,math.isqrt(p)+1,2))]

def mod(x,p):
    return int(x.numerator)%p*pow(int(x.denominator),-1,p)%p

PR=prs(4000)
LEG={p:[0]*p for p in PR}
for p in PR:
    LEG[p]=[-1]*p
    LEG[p][0]=0
    for j in range(1,p):LEG[p][j*j%p]=1

def modular(C,pts,p,l=3):
    try:
        a,b,c=(mod(z,p) for z in C.d)
        pts=[(mod(x,p),mod(y,p)) for x,y in pts]
    except ValueError:return
    if len({a,b,c,0})<4:return
    A=(a+b+c)%p
    B=(a*b+b*c+a*c)%p
    L=LEG[p]
    n=p+1+sum(L[(x+a)*(x+b)*(x+c)%p] for x in range(p))
    if n%l or n%(l*l)==0:return
    def add(P,Q):
        if P is None:return Q
        if Q is None:return P
        x,y=P; u,v=Q
        if x==u:
            if (y+v)%p==0:return
            m=(3*x*x+2*A*x+B)*pow(2*y,-1,p)%p
        else:m=(v-y)*pow(u-x,-1,p)%p
        z=(m*m-A-x-u)%p
        return z,(m*(x-z)-y)%p
    def mul(P,k):
        R=None
        while k:
            if k&1:R=add(R,P)
            k>>=1
            if k:P=add(P,P)
        return R
    vals=[mul(P,n//l) for P in pts]
    G=next((v for v in vals if v is not None),None)
    if G is None:return
    tab={mul(G,i):i for i in range(l)}
    assert len(tab)==l and mul(G,l) is None
    return tuple(tab[v] for v in vals)

def basis_step(b,v,l=3):
    v=list(v)
    for i in range(len(v)):
        x=v[i]
        if x%l==0:continue
        if i not in b:
            b[i]=[(a*pow(x,-1,l))%l for a in v]
            return True
        v=[(a-x*y)%l for a,y in zip(v,b[i])]
    return False

def run(C,pts,l=3,n=16):
    b={}; ps=[]; count=0
    for p in PR:
        v=modular(C,pts,p,l)
        if v:
            if basis_step(b,v,l): ps.append((p,v))
            count+=1
            if count>=n or len(ps)==len(pts):break
    return ps

def rank(rs,l=3):
    b={}
    for v in rs:basis_step(b,v,l)
    return len(b)

def no3(C):
    for p in PR:
        try:a,b,c=(mod(z,p) for z in C.d)
        except ValueError:continue
        if len({a,b,c,0})<4:continue
        L=LEG[p]
        n=p+1+sum(L[(x+a)*(x+b)*(x+c)%p] for x in range(p))
        if n%3:return p
