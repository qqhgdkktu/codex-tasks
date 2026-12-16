"""Exact polynomial identity for the phase-sensitive output moment.
At n=6 degrees are at most 18 (cube) and 12 (square).
"""
from fractions import Fraction as F
import numpy as np
if not __debug__:raise SystemExit('enable assertions')
def moments(n,s,i,r):
    x=np.zeros(1<<n,object)
    x[[0,3,12,(1<<n)-16,(1<<n)-1]]=[1,1,1,1,s]
    M=np.outer(x,x)
    # Multiply the one-site channel by 2*r, with t=i/r.
    idx=np.arange(len(x))
    for k in range(n):
        X=idx^(1<<k)
        A=(r+i)*M+(r-i)*M[X,:][:,X]
        M=np.where((idx[:,None]^idx[None,:])&(1<<k),2*i*M,A)
    den=5*(2*r)**n
    assert M.trace()==den and np.array_equal(M,M.T)
    return F((M*M).sum(),den**2),F(((M@M)*M).sum(),den**3)
for n in [5,6]:
    r=3*n
    for i in range(r+1):
        a,b=moments(n,1,i,r);c,d=moments(n,-1,i,r)
        t=F(i,r);ab=(1-t*t)/4
        lhs=b-d
        rhs=F(72,125)*ab**4*t**8 if n==6 else F(24,125)*ab**3*t**6*(1+t*t)
        assert a==c and lhs==rhs,(n,i,lhs,rhs)
    print(n,'sites',r+1,'distinct exact values PASS')
