"""Lower and upper bounds on a fixed state's threshold. First endpoint uses the actual defect."""
import numpy as np
from flint import acb_mat as M,arb as R,ctx
from search import phi,exact,unit,perms,ent
from certify import adj
import certify as ch
if not __debug__:raise SystemExit('enable assertions')
def entropy(u):
    v=u.entries()
    n=(adj(u)*u)[0,0].real
    def cut(p):
        L=M([[v[x] for x in row] for row in p])
        rho=L*adj(L)
        return 1-sum(abs(y)**2 for y in rho.entries())/n**2
    vals=[cut(p) for p in perms]
    assert len(vals)==31
    return min(vals)
def check(u,level,lo,hi):
    x=np.array(u.entries(),complex)
    e=entropy(u)
    print('entropy',e.str(18))
    assert e>R(level)
    assert abs(float(e)-min(ent(unit(x))[0]))<1e-12
    ch.q=R(lo)
    t=1-4*float(ch.q)/3
    loss,v,_=exact(unit(x),t)
    rho=phi(np.outer(x,x.conj()),t)
    l,P=np.linalg.eigh(rho);Pt=P.T.conj()
    S=phi(np.outer(v,x.conj()),t)
    W=P@((Pt@S@P)/(l[:,None]+l[None,:]))@Pt
    C=ch.adj_phi_stack(u)
    rho=M(64,64,(C*u).entries())
    A=ch.mat(W)
    y=adj(C)*M(4096,1,A.entries())
    F=(adj(A)*A+A*adj(A))*rho
    val=sum(F[i,i] for i in range(64))-2*(adj(y)*y)[0,0]
    print('lo',lo,'direct D',val.real.str(15),flush=True)
    assert val.real<0 and val.imag.contains(0)
    ch.q=R(hi)
    print('hi',hi,'bound on all W')
    ch.verify(x,'0.5',u)

ctx.prec=160
def audit():
    f=np.load('evolve.npz',allow_pickle=False)
    A,X=f['rows'],f['u']
    assert X.shape==(420,64) and A.shape==(420,7) and f['seed']==161606
    for i,(r,u) in enumerate(zip(A,X,strict=True)):
        assert tuple(r[:3])==(i//60,(i//3)%20,i%3)
        assert abs(np.linalg.norm(u)-1)<1e-13
        gap,v,e=exact(u)
        assert abs(gap-r[3])+abs(ent(u)[0].min()-r[4])<1e-12
    print('all 420 checked, min gap',A[:,3].min(),'min at',A[:,3].argmin(),'success',int(A[:,5].sum()),flush=True)
    for h in [.001,.10,.20,.40]:
        rows=np.flatnonzero(A[:,4]>h)
        i=rows[A[rows,3].argmin()]
        print(h,len(rows),i,A[i],flush=True)
    # Use the exact decimal endpoints printed in Section 9, independent of BLAS.
    for j,level,lo,hi in [(327,'0.10','0.22106013315','0.22106013321'),
                          (30,'0.20','0.22067342354','0.22067342360'),
                          (326,'0.44','0.22056522390','0.22056522396')]:
        print('candidate',j,flush=True)
        check(ch.mat(X[j,:,None]),level,lo,hi)
    print('fixed candidates PASS')
if __name__=='__main__':audit()
