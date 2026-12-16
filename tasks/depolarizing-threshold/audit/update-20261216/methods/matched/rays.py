from certify import np,phi,arb,mat,adj
import certify
from scipy.optimize import brentq
import itertools
def modes(x,q):
    t=1.-4*q/3
    P=phi(np.outer(x,x.conj()),t)
    m=np.eye(len(x))
    C=phi(m[:,:,None]*x.conj(),t)
    a,U=np.linalg.eigh(P)
    X=U@((U.conj().T@C@U)/(a[:,None]+a[None,:]))@U.conj().T
    G=C.reshape(len(x),-1).conj()@X.reshape(len(x),-1).T
    eig,V=np.linalg.eigh(G-np.outer(x,x.conj())/(2*np.vdot(x,x)))
    return eig[-1]-.5,np.einsum('a,aij->ij',V[:,-1],X)
def check(x,lo,hi):
    u=mat(x[:,None])
    certify.q=arb(lo)
    _,W=modes(x,float(lo))
    C=certify.adj_phi_stack(u)
    rho=certify.acb_mat(32,32,(C*u).entries())
    L=mat(W)
    y=adj(C)*certify.acb_mat(1024,1,L.entries())
    F=(adj(L)*L+L*adj(L))*rho
    val=sum(F[i,i] for i in range(32))-2*(adj(y)*y)[0,0]
    print('negative',lo,val.real.str(10))
    assert val.real<0 and val.imag.contains(0)
    certify.q=arb(hi)
    certify.verify(x,'0.5',u)
    print('positive',hi)
def example(s,case):
    x=np.zeros(32,complex)
    x[[0,3,12,21,26,31] if case==0 else [0,3,12,16,31]]=[1,s,1,1,1,1] if case==0 else [1,1,1,1,s]
    return x
def graphs(support):
    # Every bipartition flattening is a forest.
    forms=[]
    for mask in range(1,16):
        edges={(x&mask,x&~mask) for x in support}
        assert len(edges)==len(support)
        while edges:
            found=[(i,j) for i,j in edges if sum(a==i for a,b in edges)==1 or sum(b==j for a,b in edges)==1]
            assert found
            edges.difference_update(found)
        if mask.bit_count()==2 or mask.bit_count()==3:
            left=[x for x in range(32) if x&mask==x]
            right=[x for x in range(32) if x&mask==0]
            A=np.array([[int(a|b in support) for a in left] for b in right])
            from flint import fmpz_mat
            Y=fmpz_mat(A.tolist())
            if Y.nrows()>Y.ncols():Y=Y.transpose()
            forms.append(int((Y*Y.transpose()).det()))
    print('determinants',forms)
    return forms
if __name__=='__main__':
    for case in range(2):
        print('case',case)
        det=graphs(set(np.flatnonzero(example(1,case)).tolist()))
        for s in [1,-1,1j]:
            x=example(s,case)
            q=brentq(lambda z:modes(x,z)[0],.195,.25,xtol=5.e-15)
            print(s,q)
            check(x,format(q-8.e-12,'.11f'),format(q+8.e-12,'.11f'))
