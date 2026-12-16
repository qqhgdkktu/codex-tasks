"""Numerical exploratory check of unsymmetrised weight-three family."""
from full import *
from scipy.optimize import minimize
def solve_u(H,x):
    n=len(H)//4
    a=x.view(complex)
    v=a/np.linalg.norm(a)
    M=np.einsum('ijkl,i,k->jl',H.reshape(4,n,4,n),v.conj(),v)
    val,W=np.linalg.eigh(M)
    D=np.einsum('ijkl,j,l->ik',H.reshape(4,n,4,n),W[:,0].conj(),W[:,0])
    g=(D@v-val[0]*v)*2/np.linalg.norm(a)
    return val[0],g.view(float)
if __name__=='__main__':
    r=np.random.default_rng(16)
    V=np.array([[int(k.bit_count()==3 and (k//8).bit_count()==j) for k in range(64)] for j in range(4)])
    V=V/np.linalg.norm(V,axis=1)[:,None]
    for q in [.21962429060,.22139222158]:
        model=base(V,1-4*q/3)
        for key in keys():
            H,X,e=build(key,V,model)
            best=min((minimize(lambda x:solve_u(H,x),r.normal(size=8),method='BFGS',jac=True,options=dict(gtol=1.e-7,maxiter=45)) for j in range(3)),key=lambda y:y.fun)
            print(q,key,best.fun,best.x.view(complex)/np.linalg.norm(best.x),flush=True)
