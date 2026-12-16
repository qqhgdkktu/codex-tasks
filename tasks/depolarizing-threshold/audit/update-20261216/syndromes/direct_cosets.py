"""Independent exact construction of graph syndromes from individual error probabilities."""
import numpy as np
from itertools import combinations
if not __debug__: raise SystemExit('enable assertions')
def direct(n,g,A,B,D):
    N=1<<n
    x=np.arange(N,dtype=np.int64)
    # Binary matrix action implemented by visiting the two endpoints of every edge.
    y=np.zeros_like(x)
    for k,(i,j) in enumerate(combinations(range(n),2)):
        if g>>k&1:
            y^=((x>>i)&1)<<j
            y^=((x>>j)&1)<<i
    w=np.array([i.bit_count() for i in range(N)])
    # For given x and syndrome j the second Pauli string is z=j xor Gamma x.
    weight=w[x[:,None] | (y[:,None]^x[None,:])]
    va=[];vb=[]
    for r in range(n+1):
        a,b=1,0
        for j in range(n):
            t=-1 if j<r else 3
            a,b=2*a+2*t*b,2*b+t*a
        va.append(a);vb.append(b)
    # A Walsh sum over the error X pattern, instead of the stabilizer label.
    for expected,vs in ((A,va),(B,vb)):
        assert max(map(abs,vs))*N < 2**62 and 8**n%D==0
        H=np.array(vs,dtype=np.int64)[weight]
        for j in range(n):
            m=1<<j
            a=H.reshape(-1,2,m,N)
            x0,x1=a[:,0].copy(),a[:,1].copy()
            a[:,0]=x0+x1
            a[:,1]=x0-x1
        assert np.array_equal(H,np.asarray(expected,dtype=np.int64)*(8**n//D))

