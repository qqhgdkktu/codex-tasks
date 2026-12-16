"""Independent exact construction on the two critical neighborhoods."""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from pathlib import Path
import numpy as np,ctypes as ct
Q=2**50
def box(k,s=20,d=100,m=0):
    anchor=(k+1)%4
    return [tuple(1000 if j==anchor else (96 if j==k else 1000)+(s if c[j] else -s) for j in range(4))+(y,) for c in product(range(2),repeat=4) if not c[anchor] for y in ([d] if m==0 else [0,d])]
def pieces(last,m,parity):
    site=(0,3,5,6,last)
    h=F('.22139222157712458061741315580171')*2/3
    d=h.denominator;b=h.numerator
    p=d-b;t=d-2*b
    T=np.zeros((32,32,32,32),dtype=object)
    for i in range(32):
        for j in range(32):
            z=i^j
            for k in range(32):
                f=i^k
                if f&z:continue
                T[i,j,k,j^f]=t**z.bit_count()*b**f.bit_count()*p**(5-z.bit_count()-f.bit_count())
    def charge(i):return (i>>3&1)-(i>>4)
    mask=7 if last==24 else 15
    ids=[(i,j) for i in range(32) for j in range(32) if charge(i)-charge(j)==m and (i,j)!=(0,0) and ((i^j)&mask).bit_count()%2==parity]
    a,b=np.array(ids).T
    f=[T[a,b,:,i] for i in site]
    parts=[]
    for i in range(5):
        for j in range(i+1):
            rho=T[site[i],site[j]]
            D=(a[:,None]==a[None,:])*rho[np.ix_(b,b)]+(b[:,None]==b[None,:])*rho[np.ix_(a,a)]
            H=d**5*D-2*(f[i]@f[j].T)
            parts.append(H if i==j else H+H.T)
    if m==0:
        off=((a^b)>>3)!=0
        parts[-1][np.ix_(off,off)]=0
    return ids,np.array(parts,dtype=object),d**5
def compare_pauli(last,m,parity,ids,C):
    from cross import phi
    rng=np.random.default_rng(16+4*last+2*m+parity)
    q=.22139222157712458061741315580171
    a,b=np.array(ids).T
    W=np.zeros((32,32),complex)
    v=rng.normal(size=len(ids))+1j*rng.normal(size=len(ids))
    W[a,b]=v
    x=np.r_[rng.random(4),.15 if not m else .073]
    def defect(W):
        P=phi(W,q)
        return phi(W.conj().T@W+W@W.conj().T,q)-2*P.conj().T@P
    u=np.zeros(32)
    u[[0,3,5,6,last]]=x
    da=defect(W)
    expected=u@da@u
    if not m:
        diag=W.copy()
        diag[a,b]=v*((a^b)>>3==0)
        off=W-diag
        dx=defect(diag)
        dy=defect(off)
        expected-=x[4]**2*dy[last,last]
        lam=.23
        z=u.copy();z[last]=0
        y=u.copy();y[last]*=lam
        partial=defect(lam*diag+off)
        rebuilt=(z@dx@z)*(1-lam**2)+u@partial@u+(y[last]**2-x[4]**2)*dy[last,last]
        assert abs(rebuilt-y@da@y)<1e-11
    w=[x[i]*x[j] for i in range(5) for j in range(i+1)]
    found=v.conj()@((C.reshape(-1,15).astype(float)@w).reshape(len(v),-1)/Q)@v
    err=abs(found-expected)
    assert err<1e-10
    print('independent Pauli difference',float(err))
def verify(last,m,parity):
    lib=ct.CDLL(str(Path(__file__).resolve().with_name('gram.so')))
    ptr=np.ctypeslib.ndpointer(np.int64,flags='C_CONTIGUOUS')
    lib.checkbounds.argtypes=[ptr,ct.c_int];lib.gram.argtypes=[ptr]*3+[ct.c_int]
    ids,parts,s=pieces(last,m,parity);n=len(ids)
    assert parts.shape==(15,n,n) and np.array_equal(parts,parts.transpose(0,2,1))
    C=np.ascontiguousarray((parts*Q//(s*s)).transpose(1,2,0),dtype=np.int64)
    assert lib.checkbounds(C,n)==1
    compare_pauli(last,m,parity,ids,C)
    assert not lib.gram(C,np.zeros(15,np.int64),np.zeros((n,n),np.int64),n)
    count=0
    for k in (0,3):
        for x,y in combinations_with_replacement(box(k,d=150 if m==0 else 100,m=m),2):
            w=[2*x[i]*y[j] if i==j else x[i]*y[j]+x[j]*y[i] for i in range(5) for j in range(i+1)]
            den=2*sum(x)*sum(y)
            assert min(w)>=0 and sum(w)<=den
            A=np.array([a*Q//den for a in w],np.int64)
            H=(C.reshape(-1,15).astype(float)@A.astype(float)).reshape(n,n)/float(Q*Q)
            L=np.linalg.cholesky(H-np.eye(n)*2.**-31)
            B=np.ascontiguousarray(np.rint(L*Q),dtype=np.int64)
            assert lib.gram(C,A,B,n)==1,(x,y,last,m,parity)
            count+=1
    print('PASS',last,m,parity,n,count,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('No -O')
    for last,m,p in product([24,31],[0,1],[0,1]):verify(last,m,p)
