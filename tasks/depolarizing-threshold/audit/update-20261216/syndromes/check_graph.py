"""Numerical cross-check of graph-state coset formula by direct Pauli channels.
All vertex and bit indices start at the least significant bit (vertex 0).
Only NumPy required. Run python -B check_graph.py without -O.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from itertools import combinations
if not __debug__:raise SystemExit('enable assertions')
def channel(Y,q,n):
    # Apply Pauli conjugations X, Z and XZ successively as a local mixture.
    a=np.arange(1<<n)
    for i in range(n):
        xx=a^(1<<i)
        s=1.-2*((a>>i)&1)
        z=s[:,None]*s[None,:]
        flip=Y[...,xx,:][...,xx]
        Y=(1-q)*Y+(q/3)*(flip+Y*z+flip*z)
    return Y
def direct(n,edges,q):
    d=1<<n
    a=np.arange(d)
    ket=np.ones(d)/np.sqrt(d)
    for i,j in edges:
        ket*=1.-2*((a>>i)&(a>>j)&1)
    signs=np.array([[(-1)**((i&j).bit_count()) for j in range(d)] for i in range(d)])
    G=signs*ket[:,None]
    assert np.max(abs(G.T@G-np.eye(d)))<1.e-13
    P=channel(np.outer(ket,ket),q,n)
    # Construct C on each standard basis column without graph syndromes.
    C=channel(np.eye(d)[:,:,None]*ket[None,None,:],q,n)
    l,V=np.linalg.eigh(P)
    assert l[0]>0
    Y=V@((V.T@C@V)/(l[None,:]+l[:,None]))@V.T
    assert np.max(abs(P@Y+Y@P-C))<1.e-12
    F=C.reshape(d,-1)@Y.reshape(d,-1).T
    return G.T@P@G,G.T@F@G,F,G
def by_syndrome(n,edges,q):
    d=1<<n
    A=[0]*n
    for a,b in edges:
        A[a]^=1<<b;A[b]^=1<<a
    signed=np.zeros((d,d))
    for x in range(d):
        gx=sum(((x&ad).bit_count()%2)<<j for j,ad in enumerate(A))
        phase=np.array([(-1)**((x&s).bit_count()) for s in range(d)])
        for z in range(d):
            w=(x|z).bit_count()
            signed[:,z^gx]+=phase*(1-q)**(n-w)*(q/3)**w
    p=signed[0].copy()
    f=np.array([np.sum(c*c/(p+p[np.arange(d)^s])) for s,c in enumerate(signed)])
    return p,f
def examples(n):
    path=[(i,i+1) for i in range(n-1)]
    yield 'empty',[]
    yield 'star',[(0,i) for i in range(1,n)]
    yield 'path',path
    yield 'cycle',path+[(0,n-1)]
    yield 'chord',path+[(0,n-1),(0,2),(1,3)]
    yield 'clique',list(combinations(range(n),2))
    yield 'split',[(0,1),(0,2),(1,2),(3,4)]
    yield 'branch',path[:-1]+[(1,n-1)]
    if n==6:
        yield 'prism',[(0,1),(1,2),(0,2),(3,4),(4,5),(3,5),(0,3),(1,4),(2,5)]
        yield 'wheel',[(i,(i+1)%5) for i in range(5)]+[(i,5) for i in range(5)]
def run():
    worst=np.zeros(4);total=0;count=0
    for n in (5,6):
        for label,edges in examples(n):
            for q in (.18,.22139222157712458,.25,.375,.75):
                R,H,F,G=direct(n,edges,q)
                p,f=by_syndrome(n,edges,q)
                errors=np.array([np.max(abs(R-np.diag(p))),np.max(abs(H-np.diag(f))),np.max(abs(F@G-G*f)),np.max(abs(np.linalg.eigvalsh(F)-np.sort(f)))])
                assert errors.max()<3.e-12 and abs(f[0]-.5)<3.e-13
                if q==.18 and label=='empty':assert f[1]>.5
                if q==.22139222157712458:
                    print(n,label,'max nontrivial',format(max(f[1:]),'.14f'),'s',1+np.argmax(f[1:]))
                    assert max(f[1:])<.5
                if q==.75:assert max(abs(f[1:]))<1e-14
                worst=np.maximum(worst,errors)
                total+=len(f);count+=1
    print('PASS graph-q cases',count,'all directions',total,'max errors P,F,residual,spectrum',worst)
if __name__=='__main__':run()
