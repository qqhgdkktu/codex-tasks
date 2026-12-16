"""Verify the whole family a GHZ+ + it c GHZ- at the exact threshold."""
from state import root,orbits
import certify as ch
from flint import arb as R, acb_mat as M, acb as C, ctx
from itertools import product
import numpy as np,sys,time
if not __debug__:raise SystemExit('Enable assertions')
clock=time.time()
def sign(s):return (s//8).bit_count()%2
def charge(s):
    k=s%8
    return (k&1)-(k>>2),((k>>1)&1)-(k>>2)
def side(i,j):
    a,b=charge(i);d,e=charge(j)
    return (a-d,b-e,(sign(i)-sign(j))%2)
def groups():
    reps=[(0,0,0),(0,0,1),(1,0,0),(1,0,1)]
    blocks={k:[] for k in reps}
    for i,j in product(range(64),repeat=2):
        k=side(i,j)
        if k in blocks:blocks[k].append((i,j))
    return blocks
def vector(z,t=0):
    a=[0,1,1,0,1,0,0,z]
    c=[0,1,1,0,-2,0,0,0]
    return M(64,1,[C(a[i]*int(j in (0,7)),c[i]*t*(int(j==0)-int(j==7))) for i,j in product(range(8),repeat=2)])
def adj(A):return A.transpose().conjugate()
def build(G,u):
    C0=ch.adj_phi_stack(u)
    rho=M(64,64,(C0*u).entries())
    Z=[]
    for key,ids in G.items():
        valid=[v for v in range(64) if (*charge(v),1-sign(v))==key]
        B=M([[C0[64*i+j,v] for v in valid] for i,j in ids])
        H=M([[(rho[i,k] if j==l else 0)+(rho[l,j] if i==k else 0) for k,l in ids] for i,j in ids])
        Z.append(H-2*B*adj(B))
    return Z
def critical_vector(w,idx):
    L=sum((M(orb.tolist())*t for orb,t in zip(orbits,w)),M(8,8))
    return M(len(idx),1,[L[i//8,j//8] if i%8==j%8 else 0 for i,j in idx])
def coefficients(G,z,w):
    u=vector(z)
    v=vector(z,1)-u
    H0=build(G,u);H2=build(G,v);H=build(G,u+v)
    for (key,idx),A,B,C0 in zip(G.items(),H0,H2,H):
        D=C0-A-B
        if key==(0,0,0):
            e=M(len(idx),1,[int(i==j) for i,j in idx])
            K=e*adj(e)/64
            A+=K;B+=K
        if key==(0,0,1):
            e=critical_vector(w,idx)
            d=(adj(e)*e)[0,0]
            assert d.real>0
            f=D*e
            assert all(x.contains(0) for x in (A*e).entries()) and (adj(e)*f)[0,0].contains(0)
            F=f*adj(e)/d
            g=B*e;J=g*adj(e)/d
            T=e*adj(e)*((adj(e)*g)[0,0]/(d*d))
            # Apply I + ee*/(t d) on each side.
            A,D,B=A+F+adj(F)+T,D+J+adj(J),B
        yield key,A,D,B
def pd(A,real):
    a=np.array(A.tolist(),complex)
    assert np.max(abs(a-a.conj().T))<1e-10
    try:B=np.linalg.inv(np.linalg.cholesky((a+a.conj().T)/2))
    except np.linalg.LinAlgError:return False
    if real:
        B=M(B.tolist())
        Y=(B*A*adj(B)).tolist()
        assert all(Y[i][i].real>sum(abs(v) for j,v in enumerate(row) if i!=j) for i,row in enumerate(Y))
    return True
def cover(k,A,D,B,p):
    ok=set()
    def attempt(x,y):
        if (x,y) in ok:return True
        x1=R(x);y1=R(y)
        H=A*((1-x1)*(1-y1))+D*((x1+y1)/2-x1*y1)+B*(x1*y1)
        if not pd(H,p):return False
        ok.add((x,y));return True
    def branch(a,b,lv):
        if lv>16:raise ValueError('incomplete')
        if attempt(a,b):
            assert attempt(a,a) and attempt(b,b)
            return [(a,b)]
        m=(a+b)/2
        return branch(a,m,lv+1)+branch(m,b,lv+1)
    result=branch(0,1,0)
    assert len(ok)==2*len(result)+1
    print(k,A.nrows(),len(ok),'controls',result,'sec',round(time.time()-clock,2),flush=True)
if __name__=='__main__':
    q,z,*w=root();ctx.prec=128
    ch.q=q
    for args in coefficients(groups(),z,w):
        cover(*args,'--probe' not in sys.argv)
    if '--probe' not in sys.argv:print('CONTINUUM PASS')
