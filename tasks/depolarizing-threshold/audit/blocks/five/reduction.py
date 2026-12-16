"""A small Schur complement for 5 qubits. Diagnostic floating point computations only."""
import numpy as np
from itertools import product,combinations
from functools import reduce
from fractions import Fraction as F
import sys
n=5
d=2**n
q3=0.22139222157712458061741315580171
ad=lambda A:A.conj().swapaxes(-1,-2)
herm=lambda A:(A+ad(A))/2
kron=lambda A:reduce(np.kron,A)
pauli=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])])
basis=np.array([np.eye(d)]+[kron([pauli[k if a==j else 0] for a in range(n)]) for j in range(n) for k in (1,2,3)])/np.sqrt(d)
xy=np.array([3*i+j for i in range(5) for j in (0,1)])
unit=lambda x:x/np.linalg.norm(x)
def phi(A,q=q3):
    B=np.array(A,complex,order='C',copy=True)
    s=q*2/3
    for i in range(n):
        k=2**i
        M=B.reshape(-1,d//(2*k),2,k,d//(2*k),2,k)
        shift=(M[:,:,0,:,:,0,:]+M[:,:,1,:,:,1,:])*s
        B*=1-2*s
        M[:,:,0,:,:,0,:]+=shift
        M[:,:,1,:,:,1,:]+=shift
    return B
def reduced(u,q=q3,ret=False):
    """S on 15 complex Pauli coefficients. Omega gives the exact minimizers in ideal arithmetic."""
    assert u.shape==(32,) and abs(np.vdot(u,u)-1)<1e-10
    rho=phi(np.outer(u,u.conj()),q)
    eig,V=np.linalg.eigh(rho)
    C=phi(np.eye(d)[:,:,None]*u.conj(),q)
    B=np.concatenate((basis,C))
    inv=(V@((ad(V)@B@V)/(eig[:,None]+eig[None,:]))@ad(V)).reshape(len(B),-1).T
    G=herm(B.reshape(len(B),-1).conj()@inv)
    M=G[:16,:16]
    J=np.linalg.inv(M)
    N=G[:16,16:]
    L=herm(.5*np.eye(d)-G[16:,16:]+ad(N)@J@N)
    Y=np.linalg.solve(L,ad(N)@J)
    S=herm(J-J@N@Y)
    assert np.max(abs(S[0]))<1e-10
    if not ret:return S[1:,1:]
    Omega=inv[:,:16]@J+(inv[:,16:]-inv[:,:16]@J@N)@Y
    return S[1:,1:],Omega[:,1:],L
def direct(u,W,q):
    X=phi(W,q)
    return phi(ad(W)@W+W@ad(W),q)-2*ad(X)@X
def loss(x,q=q3):
    v=x.view(complex)
    u=unit(v)
    S,T,_=reduced(u,q,True)
    h,B=np.linalg.eigh(S)
    W=(T@B[:,0]).reshape(d,d)
    D=direct(u,W,q)
    val=np.vdot(u,D@u).real
    assert abs(val-h[0])<1e-10
    return val, np.ascontiguousarray(2*(D@u-val*u)/np.linalg.norm(v)).view(float)
def audit():
    # Sum all partial trace terms directly, avoiding the local update code.
    def formula(A,q):
        s=q*2/3
        R=np.zeros_like(A,dtype=complex)
        for mask in range(d):
            ix=np.array([i for i in range(d) if i&mask==0])
            iy=np.array([j for j in range(d) if j&mask==j])
            M=sum(A[np.ix_(ix+j,ix+j)] for j in iy)
            m=mask.bit_count()
            for j in iy:R[np.ix_(ix+j,ix+j)]+=s**m*(1-2*s)**(n-m)*M
        return R
    r=np.random.default_rng(11616)
    a=unit(np.array([0,1,1,0,1,0,0,.0963962976678705626686338],complex))
    critical=np.kron(a,np.eye(4)[0])
    for q in (q3-.00001,q3,q3+.00001):
        tested=[]
        for u in (critical,unit(r.normal(size=d)+1j*r.normal(size=d)),np.eye(d)[0]):
            S,T,L=reduced(u,q,True)
            assert np.linalg.eigvalsh(L)[0]>0
            assert np.max(abs(basis.reshape(16,-1).conj()@T-np.eye(16)[:,1:]))<1e-10
            W=T.T.reshape(15,d,d)
            X=phi(W,q)
            rho=phi(np.outer(u,u.conj()),q)
            HW=rho@W+W@rho-2*phi((X@u)[:,:,None]*u.conj(),q)
            assert np.max(abs(HW.reshape(15,-1).T-basis[1:].reshape(15,-1).T@S))<1e-10
            y=r.normal(size=15)+1j*r.normal(size=15)
            w=(T@y).reshape(d,d)
            phiw=formula(w,q)
            D=formula(ad(w)@w+w@ad(w),q)-2*ad(phiw)@phiw
            assert abs(np.vdot(u,D@u)-np.vdot(y,S@y))<1e-10
            tested.append(np.linalg.eigvalsh(S)[0])
        print(q,'critical, arbitrary, product',*tested)
        if q<q3:assert tested[0]<-1e-7
        elif q>q3:assert tested[0]>1e-7
        else:assert abs(tested[0])<1e-13
    # Reducing any one-body operator to X,Y on every site by local unitary conjugation.
    a=r.normal(size=(5,3))+1j*r.normal(size=(5,3))
    vec=np.cross(a.real,a.imag)
    rot=kron([ad(np.linalg.eigh(np.einsum('a,ajk->jk',v,pauli[1:]))[1]) for v in vec])
    R=basis[1:].reshape(15,-1).conj()@(rot@basis[1:]@ad(rot)).reshape(15,-1).T
    assert np.max(abs((R@a.ravel())[2::3]))<1e-12
    assert np.max(abs(ad(R)@R-np.eye(15)))<1e-12
    y=unit(r.normal(size=d)+1j*r.normal(size=d))
    assert np.max(abs(reduced(rot@y)-R@reduced(y)@ad(R)))<1e-12
    t=unit(r.normal(size=2*d)); z=y.view(float)
    v,g=loss(z)
    h=1.e-5
    assert abs((loss(z+h*t)[0]-loss(z-h*t)[0])/(2*h)-g@t)<1e-8
    print('Reduction, positive and negative controls, gradient and LU covariance PASS (diagnostic)')
if __name__=='__main__':audit()
