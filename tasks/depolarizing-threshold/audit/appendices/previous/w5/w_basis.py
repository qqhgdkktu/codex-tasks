"""Exact matrices in the computational basis for the W class five occupied sites, no vacuum."""
from fractions import Fraction as F
import numpy as np
site=(1,2,4,8,16)
inds=range(32)
from functools import lru_cache
@lru_cache(None)
def channel(q):
    h=q*2/3
    d=h.denominator;b=h.numerator
    p=d-b;t=d-2*b
    T=np.zeros((32,32,32,32),dtype=object)
    for i in inds:
        for j in inds:
            m=i^j
            for k in inds:
                f=i^k
                if f&m:continue
                T[i,j,k,j^f]=t**m.bit_count()*b**f.bit_count()*p**(5-m.bit_count()-f.bit_count())
    return T,d**5
def pieces(q,m):
    T,s=channel(q)
    ids=[(i,j) for i in inds for j in inds if i.bit_count()-j.bit_count()==m and (i,j)!=(0,0)]
    a,b=np.array(ids).T
    f=[T[a,b,:,i] for i in site]
    parts=[]
    for i in range(5):
        for j in range(i+1):
            rho=T[site[i],site[j]]
            D=(a[:,None]==a[None,:])*rho[np.ix_(b,b)]+(b[:,None]==b[None,:])*rho[np.ix_(a,a)]
            H=s*D-2*(f[i]@f[j].T)
            parts.append(H if i==j else H+H.T)
    return ids,np.array(parts,dtype=object),s
def weights5(x,y):
    return [2*x[i]*y[j] if i==j else x[i]*y[j]+x[j]*y[i] for i in range(5) for j in range(i+1)]
lo=F('.22138994956120')
rootlo=F(22138994956120559608987559,10**26)
roothi=rootlo+F(1,10**26)
assert lo<rootlo<roothi
o5=(1,1,1,0,0)
other5=[(1,0,0,0,0),(1,1,0,0,0),(1,1,1,1,0),(1,1,1,1,1)]
def cut5(r):return [tuple(int(r-1)*x+y for x,y in zip(o5,a)) for a in other5]
