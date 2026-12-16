"""Reduce from 15 to 5 degrees of freedom by the one-site commutator. Numerical tests only."""
from reduction import *
def local(u):
    block=np.zeros((15,15),complex)
    plus=[]; rest=[]
    for i in range(5):
        a=u.reshape((2,)*5).swapaxes(i,0).reshape(2,-1)
        rho=a@ad(a)
        R=np.array([[np.trace(rho@(p@t-t@p))/2 for t in pauli[1:]] for p in pauli[1:]])
        j=slice(3*i,3*i+3)
        block[j,j]=R
        e,V=np.linalg.eigh(R)
        assert np.allclose(e,[-np.linalg.norm(rho*2-np.eye(2))/np.sqrt(2),0,np.linalg.norm(rho*2-np.eye(2))/np.sqrt(2)],atol=1.e-13,rtol=0.)
        V1=np.zeros((15,3),complex)
        V1[j]=V
        plus.append(V1[:,2])
        rest.extend([V1[:,0],V1[:,1]])
    return block,np.stack(plus+rest,axis=1)
def five(u,q=q3):
    S=reduced(u,q)
    B,U=local(u)
    V=ad(U)@S@U
    rem=V[5:,5:]
    R=np.linalg.solve(rem,V[5:,:5])
    return herm(V[:5,:5]-V[:5,5:]@R),U[:,:5]-U[:,5:]@R,rem,S,B
def tests():
    A=np.load('reduced-samples.npz',allow_pickle=False)
    r=np.random.default_rng(140)
    p=unit(np.array([0,1,1,0,1,0,0,.0963962976678705626686338],complex))
    v=np.kron(p,np.eye(4)[0])
    for q in [q3-.00001,q3,q3+.00001]:
        J,Y,M,S,B=five(v,q)
        h=np.linalg.eigvalsh(J)[0]
        print('control',q,h)
        assert (h<-1.e-7 if q<q3 else h>1.e-7 if q>q3 else abs(h)<1.e-13)
    rows=[]
    for x in A['u']:
        J,Y,M,S,B=five(x)
        assert np.max(abs(J-ad(Y)@S@Y))<1e-12
        z=r.normal(size=15)+1j*r.normal(size=15)
        # Reconstruct the local commutator directly at dimension 32.
        val=0.
        for i in range(5):
            W=np.einsum('a,ajk->jk',z[3*i:3*i+3],basis[3*i+1:3*i+4])
            val+=16*np.vdot(x,(ad(W)@W-W@ad(W))@x)
        assert abs(val-np.vdot(z,B@z))<2.e-12
        cmp=2*np.diag(np.diag(J).real)-np.abs(J)
        rows.append((np.linalg.eigvalsh(J)[0],np.linalg.eigvalsh(M)[0],
                     np.linalg.eigvalsh(cmp)[0],np.min(cmp.sum(axis=1))))
    a=np.array(rows)
    print('sample size',len(a),'min eigen, min complement, comparison, row slack',a.min(axis=0))
    assert a[:,1].min()>15.e-6
    print('index attaining min row margin',a[:,3].argmin())
    print('five-dimensional diagnostic PASS')
if __name__=='__main__':tests()
