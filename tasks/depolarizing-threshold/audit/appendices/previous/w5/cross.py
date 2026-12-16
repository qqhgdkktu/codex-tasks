"""Numerical independent check of the integer matrix formula, via Pauli words."""
from w_basis import *
from itertools import product
if not __debug__:raise SystemExit('No -O')
q=float(lo)
p=[1-q,q/3,q/3,q/3]
x=np.array([[0,1],[1,0]])
z=np.diag([1,-1]);y=1j*x@z
pauli=[np.eye(2),x,y,z]
ops=[]
for seq in product(range(4),repeat=5):
    M=np.ones((1,1))
    for j in seq:M=np.kron(pauli[j],M)
    ops.append((np.prod([p[j] for j in seq]),M))
def phi(X):return sum(p*(u@X@u.conj().T) for p,u in ops)
rng=np.random.default_rng(20261216)
states=rng.random((4,5))
Ws=rng.normal(size=(4,32,32))+1j*rng.normal(size=(4,32,32))
ps=np.zeros(4,complex)
allids=set()
for m in range(-5,6):
    ids,A,s=pieces(lo,m)
    assert not allids.intersection(ids)
    allids.update(ids)
    a,b=np.array(ids).T
    X=A.astype(float)/float(s*s)
    for k,(u,W) in enumerate(zip(states,Ws)):
        M=np.tensordot(np.array(weights5(u,u))/2,X,axes=1)
        w=W[a,b]-W[0,0]*(a==b)
        ps[k]+=w.conj()@M@w
assert len(allids)==1023
for k,(u,W) in enumerate(zip(states,Ws)):
    v=np.zeros(32);v[list(site)]=u
    out=phi(W)
    val=v@(phi(W@W.conj().T+W.conj().T@W)-2*out.conj().T@out)@v
    err=abs(val-ps[k])/max(abs(val),1)
    assert err<1.e-11
    print('Pauli cross-check',k,'relative error',err)
for q,sign in [(F('.22138'),-1),(F('.2214'),1)]:
    ids,A,s=pieces(q,1)
    M=np.tensordot(np.array(weights5(o5,o5))/2,A.astype(float)/float(s*s),axes=1)
    d=np.linalg.eigvalsh(M)[0]
    assert sign*d>1.e-9
    print('Smallest eigenvalue of sector one',float(q),d)
