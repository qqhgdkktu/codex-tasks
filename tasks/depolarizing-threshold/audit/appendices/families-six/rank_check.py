"""Independent exact construction of real Gram blocks from elementary channel masks."""
from flint import ctx,arb as R,arb_mat as M
from state import root,orbits
from itertools import product, permutations
import numpy as np,time,sys
if not __debug__:raise SystemExit('enable assertions')
q,z,*w=root();ctx.prec=128
h=2*q/3
weights={(d,r):(1-2*h)**d*h**r*(1-h)**(6-d-r) for d in range(7) for r in range(7-d)}
st=time.time()
def sign(s):return (s//8).bit_count()%2
def charge(s):return (s&1)-((s>>2)&1),((s>>1)&1)-((s>>2)&1)
def side(i,j):
    a,b=charge(i);d,e=charge(j)
    return (a-d,b-e,(sign(i)-sign(j))%2)
def basis(key):
    # Equivalent pairs are recognized by multisets of spectator bit pairs.
    d={}
    for i,j in product(range(64),repeat=2):
        if side(i,j)!=key:continue
        start=key[0]
        rep=(i//8,j//8, (i&1,j&1) if start else (),
             tuple(sorted(((i>>k&1),(j>>k&1)) for k in range(start,3))))
        d.setdefault(rep,[]).append((i,j))
    return list(d.values())
def channels(x):
    Y=M(4096,64)
    for i,j in product(range(64),repeat=2):
        m=i^j
        for b in range(64):
            f=i^b
            if (f&m)==0:Y[i*64+j,b]=weights[m.bit_count(),f.bit_count()]*x[m^b,0]
    return Y
def trans(A):return A.transpose()
def transform(key,V):
    obs=basis(key)
    keep=[k for k in range(64) if (*charge(k),1-sign(k))==key]
    C=[M([[sum(y[i*64+j,b] for i,j in g) for b in keep] for g in obs]) for y in F]
    I=M([[sum(int(i==j) for i,j in g)] for g in obs])
    H={}
    for i in range(len(V)):
        for j in range(i,len(V)):
            rho=M(64,64,(F[i]*V[j]).entries())
            B=M([[sum((rho[b,p] if d==r else 0)+(rho[r,d] if b==p else 0)
                   for b,d in G for p,r in S) for S in obs] for G in obs])
            B-=2*C[i]*trans(C[j])
            if i==j and key==(0,0,0):B+=I*trans(I)/64
            H[i,j]=B
            H[j,i]=trans(B)
    return H
def positive(A,k,flag):
    H=M(A[k:,k:].tolist())
    X=np.array(H.tolist(),float)
    assert np.max(abs(X-X.T))<1e-8
    B=M(np.linalg.inv(np.linalg.cholesky((X+X.T)*.5)).tolist())
    Y=(B*H*trans(B)).tolist()
    d=min(row[i]-sum(abs(v) for j,v in enumerate(row) if i!=j) for i,row in enumerate(Y))
    print(flag,len(X),d.str(9),'seconds',round(time.time()-st,2),flush=True)
    assert d>0
def check(key):
    H=transform(key,V)
    K=(key==(0,0,1))
    nn=len(V)
    data=np.load('rank%d%d.npz'%(key[0],key[2]),allow_pickle=False)
    A=data['X'];n=len(A)
    assert A.shape==(n,n) and data['P'].shape==(n*nn,n*nn)
    X=M(A.tolist())
    if K:
        L=sum((M(B.tolist())*t for B,t in zip(orbits,w)),M(8,8))
        E=[]
        for g in basis(key):
            i,j=g[0]
            E.append(L[i//8,j//8] if i%8==j%8 else R(0))
        v=np.asarray(E,float)
        slope=R(float(A[:,0]@v/(v@v)))
        assert abs(slope)>0
        for k,r in enumerate(E):X[k,0]=r*slope
    G=np.block([[np.array((trans(X)*H[i,j]*X).tolist(),object) for j in range(nn)] for i in range(nn)])
    P=data['P'];P=np.array(M(((P+P.T)/2).tolist()).tolist(),object)
    if K:
        # Zeros follow from the known active kernel and spectator orthogonality.
        assert all(a.contains(0) for a in G[0,:n]) and all(a.contains(0) for a in G[0,::n])
        G[0,:n]=G[:n,0]=R(0)
        G[0,::n]=G[::n,0]=R(0)
        P[0,:]=P[:,0]=R(0)
        for j in range(1,nn):
            P[:n,n*j]=G[:n,n*j]
            P[n*j,:n]=G[n*j,:n]
    Q=(G-P).reshape(nn,n,nn,n).transpose(2,1,0,3).reshape(nn*n,nn*n)
    if K:
        assert all(a.contains(0) for a in Q[0,:])
    positive(P,int(K),'P')
    positive(Q,int(K),'Q')
if __name__=='__main__':
    A=[0,1,1,0,1,0,0,z];B=[0,1,1,0,-2,0,0,0];C=[0,1,-1,0,0,0,0,0]
    V=[M(64,1,[u[i]*(int(j==0)+s*int(j==7)) for i,j in product(range(8),repeat=2)]) for u,s in [(A,1),(B,-1),(C,-1)]]
    F=[channels(x) for x in V]
    for key in [(0,0,1),(0,0,0),(1,0,0),(1,0,1)]:
        print('key',key,flush=True)
        check(key)
    print('FULL COMPLEX SPAN PASS')
