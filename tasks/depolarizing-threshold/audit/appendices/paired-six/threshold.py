"""Lower and upper bounds on a fixed state's threshold. First endpoint uses the actual defect."""
import numpy as np
from flint import acb_mat as M,arb as R,ctx
from search import phi,exact,unit,perms,ent
from state import root
from family import vector,adj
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
q,z,*w=root();ctx.prec=160
for i,j,h,lo,hi in [(1,19,'.01','0.22136325411','0.22136325412'),(11,64,'.1','0.22107690152','0.22107690153'),(1,4,'.19','0.22071872316','0.22071872317')]:
    print('t',i,j)
    check(vector(z,R(i)/j),h,lo,hi)
print('THRESHOLD CHECKS PASS')
