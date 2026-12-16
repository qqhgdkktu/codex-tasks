"""Outer coherence test by exact Pauli sums and rational Sylvester solves."""
from fractions import Fraction
from itertools import combinations
from flint import fmpz_mat as Z,fmpq_mat as R,fmpq
import numpy as np,time
if not __debug__:raise SystemExit('enable assertions')
def cosets(g,q):
    p=Fraction(q);a=p.numerator;v=3*p.denominator
    J=np.arange(64);W=[x.bit_count() for x in range(64)]
    H=np.zeros((64,64),object)
    edges=[e for k,e in enumerate(combinations(range(6),2)) if g>>k&1]
    pw=[(v-3*a)**(6-w)*a**w for w in range(7)]
    for x in range(64):
        w=0
        for i,j in edges:
            w^=(((x>>i)&1)<<j)^(((x>>j)&1)<<i)
        mass=np.array([pw[W[x|(j^w)]] for j in range(64)],object)
        sign=np.array([(-1)**W[x&j] for j in range(64)],object)
        H+=sign[:,None]*mass[None,:]
    assert H[0].sum()==v**6 and min(H[0])>0
    return H,v**6
def embed(a,b,real):
    if real:
        assert not b.any()
        return Z(a.tolist())
    return Z(np.block([[a,-b],[b,a]]).tolist())
def pick(K,L):return R([[K[i,j] for j in L] for i in L])
def pos(K):
    assert K==K.transpose()
    for j in range(1,K.nrows()+1):
        assert pick(K,list(range(j))).det()>0,j
def test(g,J,a,b,q,target,margin=0):
    t0=time.time();a=np.array(a,object);b=np.array(b,object)
    J=np.array(J,int);N=a@a+b@b;d=len(J);real=not b.any()
    S=np.arange(64)
    L=S[np.min(S[:,None]^J,axis=1)==S]
    assert len(L)*d==64 and np.array_equal(J[:,None]^J,J[np.arange(d)[:,None]^np.arange(d)])
    assert np.all(np.isin(L[:,None]^L,L))
    H,D=cosets(g,q)
    def C(r,h):
        i,k=np.indices((d,d));y=i[None]^np.arange(d)[:,None,None]
        U=H[h^J[i^k],r^J[y]]
        return U*a[k^y],-U*b[k^y]
    rho={}
    for r in L:
        P,Q=C(r,0)
        A=np.einsum('i,ijk->jk',a,P)-np.einsum('i,ijk->jk',b,Q)
        B=np.einsum('i,ijk->jk',a,Q)+np.einsum('i,ijk->jk',b,P)
        assert np.array_equal(A,A.T) and np.array_equal(B,-B.T)
        rho[r]=(A,B)
    assert sum(rho[r][0].trace() for r in L)==D*N
    I=np.eye(d,dtype=object)
    assert type(I[0,0]) is int
    count=0
    for h in L:
        F=R(d if real else 2*d,d if real else 2*d)
        for r in L:
            U,V=C(r,h)
            if not (U.any() or V.any()):continue
            A,B=rho[r^h];T,W=rho[r]
            X=embed(np.kron(A,I)+np.kron(I,T.T),np.kron(B,I)+np.kron(I,W.T),real)
            assert X==X.transpose()
            Y=embed(U.reshape(d,-1).T,V.reshape(d,-1).T,real)
            sol=X.solve(Y)
            assert R(X)*sol==R(Y)
            F+=R(Y).transpose()*sol
            count+=1
        D0=F.nrows()
        K=R([[int(i==j)*D for i in range(D0)] for j in range(D0)])-2*F
        assert K==K.transpose()
        if margin:
            assert real
            M=K-(2*D*margin)*R(np.eye(d,dtype=int).tolist())
            if h==0:
                uu=R((a[:,None]*a[None,:]).tolist())
                M+=fmpq(D,N)*uu
            if h==target:
                for j in range(d):pos(pick(M,[i for i in range(d) if i!=j]))
                assert K.det()<0
            else:pos(M)
        elif h==0:
            k0=R(embevec(a,b,real))
            assert (K*k0)==R(D0,k0.ncols()) and a[0]!=0
            pos(pick(K,[i for i in range(D0) if i%d]))
        elif h!=target:pos(K)
        else:
            for j in range(d):
                pos(pick(K,[i for i in range(D0) if i%d!=j]))
            # Add the real part of coordinate zero to the realification of the
            # positive block omitting that coordinate. A negative determinant
            # witnesses a negative direction over the real or complex numbers.
            assert pick(K,[i for i in range(D0) if i!=d]).det()<0
    assert target is None or target in L[1:]
    print('PASS graph',g,'dim',d,'q',q,'negative block',target,'solves',count,'time',round(time.time()-t0,3),flush=True)
def embevec(a,b,real):
    if real:return Z(a[:,None].tolist())
    return Z(np.stack([np.r_[a,b],np.r_[-b,a]],axis=1).tolist())
def four(q,h):test(15,[0,26,36,62],[3,2,0,0],[0,1,1,1],q,h)
if __name__=='__main__':
    four('.2197',4)
    four('.21976825815',4)
    four('.21976825816',None)
