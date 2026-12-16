"""Re-evaluate saved scores, directional identities and conditioning. Numerical checks only."""
from assault import entropy, five, score, unit, cuts, np
from reduction import direct,phi,ad,pauli,kron,q3
from itertools import product,combinations
from math import comb
if not __debug__:raise SystemExit('enable assertions')
data=np.load('assault.npz',allow_pickle=False)
assert data['u'].shape==(360,32) and data['rows'].shape==(360,7) and data['seed']==161648
for i,(u,r) in enumerate(zip(data['u'],data['rows'],strict=True)):
    assert tuple(r[:2])==divmod(i,3) and abs(np.linalg.norm(u)-1)<1e-12
    J=five(u)[0]
    v=np.array([score(J,.25),score(J,0.),np.linalg.eigvalsh(J)[0],entropy(u)[0].min()])
    assert max(abs(v-r[2:6]))<2e-8
X=data['rows']
print('360 input diagnostics. Shifted maximum, minimum eigenvalue, unshifted failures, converged')
print(X[:,2].max(),X[:,4].min(),sum(X[:,3]>1+1e-8),int(X[:,6].sum()))
print('shifted maximum for min linear entropy > .001',X[X[:,5]>.001,2].max())
rng=np.random.default_rng(216)
def random(shape):return rng.normal(size=shape)+1j*rng.normal(size=shape)
q=.221702
def spin(E):return (1-4*q/3)*E+2*q/3*np.trace(E)*np.eye(2)
# Independently evaluate the swap directions as products of one-site contractions.
for repetition in range(3):
    U=np.array([[unit(random(2)) for j in range(5)] for _ in range(2)])
    u0=sum(kron(row) for row in U)
    U=U/np.linalg.norm(u0)**.2
    u=unit(u0)
    V=np.array([[unit(random((2,2))) for j in range(5)] for _ in range(2)])
    W=sum(kron(row) for row in V)
    rho=phi(np.outer(u,u.conj()),q)
    HW=rho@W+W@rho-2*phi(np.outer(phi(W,q)@u,u.conj()),q)
    D=direct(u,W,q)
    f=np.vdot(u,D@u).real
    assert abs(np.vdot(W,HW)-f)<1e-12
    term=np.zeros(2)
    for k,index in enumerate(cuts):
        m=int(k>=5)
        R=u[index]
        s=R@ad(R)
        du=np.zeros_like(u)
        du[index]=s@R
        term[m]+=(np.vdot(u,D@du).real-np.trace(s@s).real*f)/comb(5,1+m)
    term2=np.zeros(2)
    for a,b in product(range(2),repeat=2):
        A,B=ad(V[a]),V[b]
        local=[[spin(x@y),spin(y@x),spin(x)@spin(y)] for x,y in zip(A,B)]
        for t,sg in enumerate([1,1,-2]):
            z=[]
            for j in range(5):
                G=ad(U[:,j].T)@local[j][t]@U[:,j].T
                M=U[:,j].conj()@U[:,j].T
                z.append([np.kron(np.kron(G,M),M),np.kron(np.kron(G,M),M).reshape([2]*6).swapaxes(3,4).reshape(8,8),np.kron(np.kron(G,M),M).reshape([2]*6).swapaxes(4,5).reshape(8,8)])
            for m in (1,2):
                for sites in combinations(range(5),m):
                    for v in (1,2):
                        val=np.prod([z[i][v if i in sites else 0] for i in range(5)],axis=0).sum()
                        term2[m-1]+=sg*(3-2*v)*val.real/comb(5,m)
    assert max(abs(term2-term))<1e-12
    print('physical swap check',repetition,'max error',max(abs(term2-term)))
# Independent four-use conditional forms on a removed qubit.
def small(Y):
    return phi(np.kron(np.eye(2),Y),q3)[:16,:16]
def defect(X,Y):
    return small(ad(X)@Y+Y@ad(X))-2*ad(small(X))@small(Y)
for _ in range(12):
    u=unit(random(32))
    w=[unit(random((16,16))) for i in range(4)]
    W=sum(np.kron(p,x) for p,x in zip(pauli,w))
    def avg(p,x):return np.vdot(u,np.kron(p,x)@u).real
    a=avg(pauli[0],defect(w[0],w[0]))
    G=np.array([[avg(pauli[0],defect(x,y)) for x in w[1:]] for y in w[1:]])
    B=np.array([[avg(p,defect(w[0],y)) for y in w[1:]] for p in pauli[1:]])
    assert np.linalg.eigvalsh(a*G-B.T@B)[0]>0
    c=avg(pauli[0],np.eye(16))*np.vdot(u,direct(u,W-np.kron(pauli[0],w[0]),q3)@u).real
    assert abs(a+2*(1-4*q3/3)*np.trace(B)+c-np.vdot(u,direct(u,W,q3)@u))<1e-12
print('conditioning identities PASS')
