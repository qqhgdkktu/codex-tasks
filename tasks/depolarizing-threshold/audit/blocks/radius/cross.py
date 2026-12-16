"""Independent numerical check against Pauli words. No certificate decision here."""
from strong import blocks,slice5,q,a,W,arr,groups
import numpy as np
from itertools import product
rng=np.random.default_rng(349871)
def conv(A):return arr(A).astype(float)
def rand(shape):return rng.normal(size=shape)+1j*rng.normal(size=shape)
J=np.array([[0,1],[-1,0]])
chars=[np.eye(2),np.flipud(np.eye(2)),J,np.diag([1,-1])]
per=[];sg=[];wt=[]
for v in product(range(4),repeat=5):
    U=1
    for i in v:U=np.kron(U,chars[i])
    per.append(np.argmax(abs(U),axis=1));sg.append(U.sum(axis=1))
    wt.append((1-float(q))**v.count(0)*(float(q)/3)**(5-v.count(0)))
i=np.array(per);s=np.array(sg)
def pauli(A):
    return np.einsum('n,nk,nl,nkl->kl',wt,s,s,A[i[:,:,None],i[:,None,:]],optimize=True)
def D(G):
    H=G.conj().T;P=pauli(G)
    return pauli(H@G+G@H)-2*P.conj().T@P
A=conv(W)
err=[];bad=[]
for t in (0,0.371,1):
    u=np.kron(conv(a).ravel(),[1,0,0,t])
    V={k:list(slice5(t,k)) for k in (1,-1)}
    B={key:conv(val) for key,val in blocks(t)}
    for _ in range(5):
        d={k:rng.normal(size=len(V[k])) for k in V}
        z=sum((1 if k==1 else 1j)*b*conv(x).ravel() for k in V for b,(_,x) in zip(d[k],V[k],strict=True))
        X=rand((32,32))
        X-=np.trace(X)/32*np.eye(32)
        X-=np.vdot(A,X)/np.vdot(A,A)*A
        def value(X):
            tot=0
            for sign,f in [(1,np.real),(-1,np.imag)]:
                for k,ids in groups.items():
                    h=np.array([f(X[i,j]) for i,j in ids]+[b for b,(r,x) in zip(d[sign],V[sign],strict=True) if k==r])
                    M=B[(*k,1 if k[1]==2 else sign)]
                    tot+=h@M@h
            return tot
        def ray(b,G):return np.vdot(b,D(G)@b).real
        ref=(ray(u+z,A+X)+ray(u-z,A-X))/2-ray(u,A)-ray(z,X)
        err.append(abs(ref-value(X))/abs(ref));bad.append(abs(ref-value(-X))/abs(ref))
print('15 dense complex perturbations, relative error',max(err),'sign flip',max(bad))
assert max(err)<2e-12 and max(bad)>0.001
