"""Lower and upper bounds on a fixed state's threshold. First endpoint uses the actual defect."""
import numpy as np
from flint import acb_mat as M,arb as R,ctx
from search import phi,exact,unit,perms,ent
from state import root
from family_base import adj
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
def dyads(row):
    x=np.zeros((8,8),complex)
    x[[1,2,4,7],0]=[complex(i,j)/2**36 for i,j in [row[0],*row]]
    x[:,7]=x[:,0].conj()
    return ch.mat(x.reshape(64,1))
def fixed():
    rows=[
      [(27932807483,1406960890),(27953447379,-2811865019),(2727432944,214670)],
      [(27121933504,4599668381),(27502632310,-9073283170),(2991888668,11822277)],
      [(25888787368,6889340177),(27278413314,-13083582256),(3240887186,57403576)]]
    check(dyads(rows[0]),'.01','.22136574097','.22136574098')
    check(dyads(rows[1]),'.1','.22109477294','.22109477295')
    check(dyads(rows[2]),'.2','.22071141775','.22071141776')
    x=np.load('candidates.npz',allow_pickle=False)['u']
    check(ch.mat(x[0,:,None]),'.2','.22072649816','.22072649817')
    check(ch.mat(x[1,:,None]),'.45','.22029424177','.22029424178')
    y=M(64,1,[10000000 if k in (7,56) else 5197471 if k.bit_count()==3 else 0 for k in range(64)])
    check(y,'.49999999999','.21962429059','.21962429060')
    assert all(2*sum(int(float(abs(y[k,0].real)))**2 for k in range(64) if k>>j&1)==sum(int(float(abs(y[k,0].real)))**2 for k in range(64)) for j in range(6))
    print('FIXED CANDIDATES PASS')
if __name__=='__main__':fixed()
