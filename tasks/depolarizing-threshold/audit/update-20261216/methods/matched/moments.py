"""Exact interpolation of the sign-sensitive moment formula, n = 3 through 6."""
from math import factorial
from flint import fmpz_mat as Z
import numpy as np
if not __debug__:raise SystemExit('enable assertions')
def outputs(n,j,d,s,full=False):
    a=1<<n
    x=np.zeros(a,object)
    if full:
        x[[0,3,12,21,26,31]]=1
        x[3]=s
    else:
        x[[0]+[1<<i for i in range(n)]]=1
        x[-1]=s
    v=np.outer(x,x)
    k=np.arange(a)
    for i in range(n):
        L=1<<i
        v=np.where(((k[:,None]^k)&L)>0,2*j*v,(d+j)*v+(d-j)*v[k^L][:,k^L])
    return Z(v.tolist())
def trace(A):return sum(A[i,i] for i in range(A.nrows()))
def identity(n):
    d=n*n
    for j in range(d+1):
        a,b,t=d+j,d-j,2*j
        x=outputs(n,j,d,1);y=outputs(n,j,d,-1)
        assert trace(x)==trace(y)==(n+2)*(2*d)**n
        z=4*n*factorial(n)*t**(2*n-2)*(a*b)**((n-1)*(n-2)//2+1)*(a**(n-2)+b**(n-2))
        assert trace(x**n)-trace(y**n)==z
        for k in range(2,n):assert trace(x**k)==trace(y**k)
    print(n,d+1,'points, degree at most',d,'PASS')
if __name__=='__main__':
    for n in range(3,7):identity(n)
    x,y=[outputs(5,1,2,s,True) for s in [1,-1]]
    print('full-rank five-site unnormalized moments (t=1/2), differences',[trace(x**k)-trace(y**k) for k in range(1,7)])
    print('moments PASS')
