"""Verification of spin blocks with integer and rational arithmetic.
Real elimination proposes columns and a Cholesky inverse proposes an integer witness.
Acceptance is by explicit exact identities, rank and strict dominance.
"""
from local import *
from flint import fmpz_mat as Z
import json,time,sys
if not __debug__:raise RuntimeError('Assertions required')
def forbidden(i):
    j,r,c=zip(*(labels[a] for a in i))
    return any(all(scalar[u][v] for u,v in zip(j,b)) or sum(odd[u][v] for u,v in zip(j,b))%2 for b in (r,c))
def encode(ms):
    A=rawB.reshape(42,-1).astype(object)
    m=np.asarray(ms,dtype=object).reshape(-1,1024)
    d=math.lcm(*map(int,N*ds))
    F0=(m@A.T)*(d//(N*ds)).astype(object)
    assert np.array_equal(F0@A,m*d)
    g=math.gcd(d,*map(int,F0.ravel()))
    return (F0//g).T,d//g
def test_basis():
    assert np.array_equal(rawB.reshape(42,-1)@rawB.reshape(42,-1).T,np.diag(ds*N))
    assert np.array_equal(sum(rawB[i]*(10800//math.isqrt(int(N[i]))) for i,(j,a,b) in enumerate(labels) if a==b),10800*np.eye(32,dtype=int))
    for k,(j,a,b) in enumerate(labels):
        assert np.array_equal(rawB[k].T,rawB[tr[k]])
        assert np.array_equal(S23@rawB[k],(-1)**odd[j][a]*rawB[k])
        assert np.array_equal(swap(0,1)@rawB[k],(-1)**scalar[j][a]*rawB[k])
        for h,(r,c,d) in enumerate(labels):
            m=rawB[k]@rawB[h]
            if j==r and b==c:assert np.array_equal(m,math.isqrt(int(N[labels.index((j,b,b))]))*rawB[labels.index((j,a,d))])
            else:assert not np.any(m)
        # action of 12 is the same at every magnetic index
        V=np.stack(high[j]);w=(V*V).sum(axis=1)
        t=(V@S12@V[a])
        assert np.array_equal(2*S12@rawB[k],sum(int(2*t[r]//w[r])*rawB[labels.index((j,r,b))] for r in range(len(V))))
def localK(q):
    assert isinstance(q,F) and 0<=q<F(3,4)
    h=q*2/3;p=h.numerator;d=h.denominator
    T=lambda X:(d-2*p)*X.astype(object)+p*int(np.trace(X))*I.astype(object)
    matrices=np.zeros((3,8,8),object)
    for a,b,c,f in it.product(range(2),repeat=4):
        i=2*(2*a+b);j=2*(2*c+f)
        matrices[:,i:i+2,j:j+2]=[(a==c)*d*T(E[2*b+f]),(b==f)*d*T(E[2*c+a]),T(E[2*b+a])@T(E[2*c+f])]
    U=kron(I,J,I,I,I).astype(object)
    A,m=encode(U@np.kron(matrices,np.eye(4,dtype=int))@U.T)
    return A.T,m*d*d
