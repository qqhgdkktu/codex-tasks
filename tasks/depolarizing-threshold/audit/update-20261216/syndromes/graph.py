"""Exact transition eigenvalues at t=1/sqrt(2). Pure arithmetic in Q(sqrt(2))."""
from orbits import orbits,rows
import numpy as np
from functools import lru_cache
from collections import Counter
if not __debug__:raise SystemExit('enable assertions')
def sign(a,b):
    if a==0:return (b>0)-(b<0)
    if a<0:return -sign(-a,-b)
    if b>=0:return 1
    return 1 if a*a>2*b*b else -1
@lru_cache(None)
def tables(n):
    m=1<<n
    Z=np.arange(m,dtype=np.int64)
    w=np.array([i.bit_count() for i in Z.tolist()],dtype=np.int64)
    W=1-2*(w[Z[:,None]&Z]%2)
    return Z,w,W
def coefficients(n,g):
    # integer arrays A,B represent (A+sqrt(2) B) / D
    z,w,W=tables(n)
    adj=rows(n,g)
    L=np.zeros(1<<n,dtype=np.int64)
    for i,r in enumerate(adj):L^=r*((z>>i)&1)
    K=w[z|(L^z[:,None])]
    b=(n+1)//2
    P=1<<(b-(K+1)//2)
    D=1<<(b+n)
    assert D<2**31
    def walsh(X):
        step=1
        while step<len(z):
            C=X.reshape(-1,2,step)
            a=C[:,0].copy()
            C[:,0]+=C[:,1]
            C[:,1]=a-C[:,1]
            step*=2
        return X
    A=walsh(P*(K%2==0))
    B=walsh(P*(K%2))
    assert np.array_equal(A[0],(P[0]*(K[0]%2==0))@W)
    assert np.array_equal(B[0],(P[0]*(K[0]%2))@W)
    assert A[0].sum()==D and B[0].sum()==0
    return A.tolist(),B.tolist(),D
def run(n,g):
    A,B,D=coefficients(n,g)
    p,q=A[0],B[0]
    assert all(sign(x,y)>0 for x,y in zip(p,q))
    out=[]
    for s,(X,Y) in enumerate(zip(A,B)):
        # Aggregate identical denominators first. Python int throughout.
        bins={}
        for j,(x,y) in enumerate(zip(X,Y)):
            d=p[j]+p[j^s],q[j]+q[j^s]
            v,w=bins.get(d,(0,0))
            bins[d]=(v+x*x+2*y*y,w+2*x*y)
        u,v,m=0,0,1
        for (c,d),(a,b) in bins.items():
            r=c*c-2*d*d
            assert r
            u,v,m=u*r+m*(a*c-2*b*d),v*r+m*(b*c-a*d),m*r
        if m<0:u,v,m=-u,-v,-m
        # F_s=(u+sqrt(2)*v)/(m*D). Test against 1/2 without converting to float.
        out.append(sign(2*u-m*D,2*v))
    assert out[0]==0
    return out[1:]
def pieces(n,g):
    a=rows(n,g)
    free=(1<<n)-1;parts=[]
    while free:
        z=free&-free
        while True:
            x=z
            for i,v in enumerate(a):
                if z&(1<<i):x|=v
            if x==z:break
            z=x
        parts.append(z.bit_count())
        free^=z
    return sorted(parts)
def main():
    for n in range(1,8):
        hist=Counter()
        ngraphs=0
        count=0
        conn=0
        for g,k in orbits(n):
            ngraphs+=k;count+=1
            L=run(n,g)
            hist.update(L)
            r=pieces(n,g)
            conn+=len(r)==1
            print('n',n,'rep',g,'orbit',k,'components',r,'equal',L.count(0),'above',L.count(1),flush=True)
        assert ngraphs==1<<(n*(n-1)//2)
        print('TOTAL',n,ngraphs,count,conn,dict(hist),flush=True)
        assert hist[1]==0
    print('GRAPH PASS')
if __name__=='__main__':main()
