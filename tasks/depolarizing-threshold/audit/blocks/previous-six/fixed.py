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
    f=np.load('branch.npz')
    R0,X=f['rows'],f['u']
    assert X.shape==(480,64) and R0.shape==(480,7) and f['seed']==161328
    for i,(r,u) in enumerate(zip(R0,X,strict=True)):
        assert (r[0],r[1])==divmod(i,4)
        assert abs(np.linalg.norm(u)-1)<1e-13
        gap,v,e=exact(u)
        assert abs(gap-r[2])+abs(.5-e[-2]-r[3])+abs(ent(u)[0].min()-r[4])<1e-12
    print('all 480 checked, min gap',R0[:,2].min(), 'min sum',min(R0[:,2]+R0[:,3]),flush=True)
    for h in [-1,.001,.01,.04,.10]:
        t=np.where(R0[:,4]>h)[0]
        j=t[np.argmin(R0[t,2])]
        print('h>',h,len(t),j,R0[j],flush=True)
    for j,level in [(302,'0.01'),(204,'0.04'),(423,'0.10')]:
        x=np.rint(X[j].view(float)*2**36).view(complex)/2**36
        print('candidate',j,flush=True)
        a,b=.18,.23
        for _ in range(35):
            q=(a+b)/2
            if exact(unit(x),1-4*q/3)[0]<0:a=q
            else:b=q
        check(ch.mat(x[:,None]),level,format(a-3e-11,'.11f'),format(b+3e-11,'.11f'))
    print('fixed candidates PASS')
if __name__=='__main__':audit()
