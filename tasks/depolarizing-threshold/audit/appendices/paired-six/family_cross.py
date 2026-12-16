"""Independent check of all 38 charge blocks by the tensor-action implementation."""
from family import coefficients,groups,side,root
import certify as ch
from search import phi,unit,np
from flint import ctx
from itertools import product, permutations
from collections import defaultdict
q,z,*w=root();ctx.prec=128;ch.q=q
G=groups()
D={k:[np.array(t.tolist(),complex) for t in (a,b,c)] for k,a,b,c in coefficients(G,z,w)}
T=1-4*float(q)/3
rng=np.random.default_rng(16)
a=np.array([0,1,1,0,1,0,0,float(z)])
c=np.array([0,1,1,0,-2,0,0,0])
def direct(t,W):
    u=np.kron(a,np.eye(8)[0]+np.eye(8)[7])+1j*t*np.kron(c,np.eye(8)[0]-np.eye(8)[7])
    rho=phi(np.outer(u,u.conj()),T)
    return rho@W+W@rho-2*phi(np.outer(phi(W,T)@u,u.conj()),T)
def indexmix(i,p,s):
    return i//8*8+((sum(((i>>k)&1)<<p[k] for k in range(3)))^(s*7))
P=defaultdict(list)
for i,j in product(range(64),repeat=2):P[side(i,j)].append((i,j))
assert len(P)==38 and sum(map(len,P.values()))==4096
links={}
for k,g in G.items():
    for s,p in product((0,1),permutations(range(3))):
        I=[(indexmix(i,p,s),indexmix(j,p,s)) for i,j in g]
        K=side(*I[0])
        assert set(P[K])==set(I)
        links[K]=(k,I,s)
assert len(links)==14
from family import critical_vector
e=unit(np.array(critical_vector(w,G[0,0,1]).entries(),complex))
err=[];bad=[]
for K,base in P.items():
    W=np.zeros((64,64),complex)
    J=tuple(np.array(base).T)
    W[J]=unit(rng.normal(size=len(base))+1j*rng.normal(size=len(base)))
    U=direct(.317,W)
    if K not in links:
        # Sectors for which C has no column.
        u=np.kron(a,np.eye(8)[0]+np.eye(8)[7])+.317j*np.kron(c,np.eye(8)[0]-np.eye(8)[7])
        err.append(np.linalg.norm(phi(W,T)@u))
    U[J]=0
    err.append(np.linalg.norm(U))
for K,(k,I,s) in links.items():
    J=tuple(np.array(I).T)
    A,B,C=D[k]
    for t in [.1,.71,2.4]:
        x=unit(rng.normal(size=len(I))+1j*rng.normal(size=len(I)))
        def expand(y):
            return y+e*np.vdot(e,y)/t if k==(0,0,1) else y
        W=np.zeros((64,64),complex);W[J]=expand(x)
        if s:W=W.conj()
        y=direct(t,W)
        if k==(0,0,0):y+=(1+t*t)*np.eye(64)*np.trace(W)/64
        if s:y=y.conj()
        obs=expand(y[J]);target=(A+t*B+t*t*C)@x
        err.append(np.linalg.norm(obs-target))
        bad.append(np.linalg.norm(obs-(A-t*B+t*t*C)@x))
print('38 charge sectors, 14 linked, 42 polynomial point tests. Max error',max(err),'sign flip',max(bad))
assert max(err)<1e-10 and max(bad)>1e-3
