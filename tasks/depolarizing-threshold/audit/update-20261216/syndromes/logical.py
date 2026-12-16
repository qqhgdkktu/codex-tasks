"""Numerical cross-check of the two-axis syndrome reduction for all n=5/6 toy graphs."""
from check_graph import *
def from_cosets(n,ed,q):
    # Collect unnormalized logical I,Z,X,Y probabilities after choosing
    # a correction Z^j on unordered syndrome pairs {j,j xor s}.
    d=1<<n
    U=np.arange(d)
    x,z=np.indices((d,d)).reshape(2,-1)
    j=z.copy()
    for l,k in ed:
        j^=((x>>k)&1)<<l
        j^=((x>>l)&1)<<k
    wt=np.array([i.bit_count() for i in range(d)])
    prob=(1-q)**(n-wt[x|z])*(q/3)**wt[x|z]
    out=[]
    for s in range(1,d):
        a=np.minimum(j,j^s)
        logical=(j!=a).astype(int)*2+(wt[x&s]%2)
        A=np.bincount(a*4+logical,weights=prob,minlength=4*d).reshape(d,4)
        A=A[U<(U^s)]
        P=A.sum(axis=1)
        assert np.all(P>0) and abs(P.sum()-1)<2e-13
        lx=(A@[1.,-1.,1.,-1.])/P
        ly=(A@[1.,-1.,-1.,1.])/P
        out.append(.5*P@(lx*lx+ly*ly))
    return np.array(out)
if __name__=='__main__':
    err=0.;count=0
    for n in [5,6]:
        for label,edges in examples(n):
            for q in [.18,.22139222157712458,.25,.375,.75]:
                f=by_syndrome(n,edges,q)[1][1:]
                c=from_cosets(n,edges,q)
                err=max(err,np.max(abs(c-f)))
                count+=len(c)
    assert err<2.e-12
    print('PASS logical two-axis test',count,'nontrivial directions, discrepancy',err)
