"""Recompute five-site rays by a bit-mask channel, enclosing all W."""
from reduction import phi as channel, np, sys
import time
def phi(A,t):return channel(A,(1-t)*.75)
from flint import ctx, arb, acb, acb_mat
ctx.prec=160
d=32
q=arb('0.22139222157712458061741315580171').union(arb('0.22139222157712458061741315580172'))
def adj(M):return M.transpose().conjugate()
def mat(X):
    return acb_mat(*X.shape,[acb(float(z.real),float(z.imag)) for z in X.ravel()])
def adj_phi_stack(u): # column k is vec Phi(|k><u|)
    h=2*q/3
    c={(n,a):(1-2*h)**n*h**a*(1-h)**(5-n-a) for n in range(6) for a in range(6-n)}
    Y=acb_mat(d*d,d)
    for i in range(d):
        for j in range(d):
            m=i^j
            for k in range(d):
                f=i^k
                if f&m:continue
                Y[d*i+j,k]=u[m^k,0].conjugate()*c[m.bit_count(),f.bit_count()]
    return Y
def verify(x,bound,u=None):
    if u is None:u=mat(x[:,None])
    n=(adj(u)*u)[0,0].real
    assert n>0
    C=adj_phi_stack(u)
    rho=acb_mat(d,d,(C*u).entries())
    t=1-4*float(q)/3
    l,P=np.linalg.eigh(phi(np.outer(x,x.conj()),t))
    M=phi(np.einsum('ki,j->kij',np.eye(d),x.conj()),t)
    W=P@((P.T.conj()@M@P)/(l[:,None]+l[None,:]))@P.T.conj()
    trial=[mat(R) for R in W]
    Y=acb_mat(d,d*d,[z for m in trial for z in m.entries()]).transpose()
    E=C-acb_mat(d,d*d,[z for m in trial for z in (rho*m+m*rho).entries()]).transpose()
    U=adj(C)*Y+adj(Y)*E-u*adj(u)/(2*n)+adj(E)*E/(2*(2*q/3)**5*n)
    H=mat(np.eye(d))*arb(bound)-U
    A=np.array(H.tolist(),complex)
    if np.linalg.eigvalsh(A)[0]<1e-10:
        V=mat(np.linalg.eigh((A+A.conj().T)/2)[1])
        G=adj(V)*H*V
        tail=acb_mat([[G[i,j] for j in range(2,d)] for i in range(2,d)])
        D=acb_mat([[G[i,j] for j in range(2)] for i in range(2,d)])
        L=np.linalg.cholesky(np.array(tail.tolist(),complex))
        B=mat(np.linalg.inv(L))
        F=B*tail*adj(B)
        margin=min(F[i,i].real-sum(abs(F[i,j]) for j in range(d-2) if i!=j) for i in range(d-2))
        assert margin>0
        S=acb_mat([[G[i,j] for j in range(2)] for i in range(2)])-adj(D)*tail.solve(D)
        print('two lowest modes: Schur 11, determinant',S[0,0].real.str(13),S.det().real.str(13),flush=True)
        assert S[0,0].real>0 and S.det().real>0
        return
    L=np.linalg.cholesky((A+A.T.conj())/2)
    B=mat(np.linalg.inv(L))
    # Nonsingular B follows from strict positivity of B H B*.
    F=B*H*adj(B)
    margin=min(F[i,i].real-sum(abs(F[i,j]) for j in range(d) if i!=j) for i in range(d))
    print('strict diagonal dominance',margin,flush=True)
    assert margin>0
