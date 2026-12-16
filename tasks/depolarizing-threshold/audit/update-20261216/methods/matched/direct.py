"""Independent, integer sign test on a fixed real input with arbitrary complex W.
Float eigenvectors are proposals only. The final signs use exact congruence and exact forms.
"""
import numpy as np
from itertools import product
from fractions import Fraction
from flint import fmpz_mat as Z
from scipy.optimize import brentq
if not __debug__:raise SystemExit("Enable assertions")
def labels(n):
    if n==3:return (0,1,2,4,7)
    if n==4:return (0,1,2,12,15)
    if n==5:return (0,3,12,21,26,31)
    raise ValueError(n)
def forms(n):
    support=labels(n);allbits=(1<<n)-1
    dets=[]
    for mask in range(1,1<<(n-1)):
        rows=[i for i in range(1<<n) if (i&mask)==i]
        cols=[i for i in range(1<<n) if not i&mask]
        if len(rows)>len(cols):rows,cols=cols,rows
        edges={(x&mask,x&(allbits^mask)) for x in support}
        assert len(edges)==len(support)
        while edges:
            leaves=[(i,j) for i,j in edges if sum(a==i for a,b in edges)==1 or sum(b==j for a,b in edges)==1]
            assert leaves
            edges.difference_update(leaves)
        A=Z([[int((i|j) in support) for j in cols] for i in rows])
        dets.append(int((A*A.transpose()).det()))
    print('forests and non-normalized Gram determinants',n,dets)
    if n==5:assert len(dets)==15 and min(dets)>0
def data(n,s,q):
    d=1<<n
    x=np.zeros(d,object)
    x[list(labels(n))]=1
    x[labels(n)[1] if n==5 else d-1]=s
    # A two by two population mix or a coherence multiplier at each site
    p=Fraction(q)
    h,r=2*p.numerator,3*p.denominator
    scale=r**n
    j=np.arange(d)
    C=np.eye(d,dtype=object)[:,:,None]*x
    for bit in range(n):
        k=1<<bit
        C=np.where(((j[:,None]^j)&k)>0,(r-2*h)*C,(r-h)*C+h*C[:,j^k][:,:,j^k])
    C=C.reshape(d,-1)
    rho=(x@C).reshape(d,d)
    assert np.array_equal(rho,rho.T) and np.trace(rho)==scale*len(labels(n))
    return x,scale,C,rho
def score(n,s,q):
    x,r,C,P=data(n,s,str(float(q)))
    # Floating point only. Supply guesses for two rational endpoints.
    C=np.asarray(C/r,float).reshape(-1,len(x),len(x))
    a,V=np.linalg.eigh(np.array(P/r,float))
    Y=V@((V.T@C@V)/(a[:,None]+a[None,:]))@V.T
    z=np.array(x,float)
    return np.linalg.eigvalsh(C.reshape(len(x),-1)@Y.reshape(len(x),-1).T-np.outer(z,z)/(2*z.dot(z)))[-1]-.5
def signs(n,s,q,good):
    x,r,C,P=data(n,s,q);d=len(x)
    # H times r^2. Add a positive scalar-direction projector (with arbitrary scaling).
    I=np.eye(d,dtype=object)
    H=Z(((np.kron(P,I)+np.kron(I,P))*r+np.outer(I.ravel(),I.ravel())*r**2).tolist())
    B=Z(C.tolist())
    H-=2*B.transpose()*B
    assert H==H.transpose()
    Z0=Z([[int(a)] for a in I.ravel()])
    assert H*Z0==Z0*(d*r**2)
    T=np.asarray(H.tolist(),float)/float(r**2)
    if good:
        Y=np.linalg.inv(np.linalg.cholesky(T));Y/=np.max(np.abs(Y))
        K=Z([[round(v*2**56) for v in row] for row in Y])
        G=K*H*K.transpose()
        assert all(2*row[j]>sum(map(abs,row)) for j,row in enumerate(G.tolist()))
    else:
        z=np.linalg.eigh(T)[1][:,0]
        v=Z([[round(a*2**44)] for a in z])
        assert (v.transpose()*H*v)[0,0]<0
    print('integer',n,s,q,'positive' if good else 'violation',flush=True)
if __name__=='__main__':
    for n in (3,4,5):
        forms(n)
        for s in (1,-1):
            t=brentq(lambda q:score(n,s,q),.17,.23,xtol=1.e-15)
            signs(n,s,format(t-8.e-12,'.11f'),False)
            signs(n,s,format(t+8.e-12,'.11f'),True)
    print('DIRECT PASS')
