"""Outer transitions in 4- and 8-dimensional graph-label spaces."""
from blocks import *
def direction(g,A,u):
    J,R=span(A)
    out=[(blocks(g,A,h,u),h) for h in R[1:]]
    (score,v,F),h=min(out,key=lambda a:a[0][0])
    return score,h,v
def one(g,A,u,floor,iterations=95):
    score,h,v=direction(g,A,u)
    B=Block(g,A,h)
    x=np.stack([u,v]).ravel().view(float)
    z=minimize(B.loss,x,args=(floor,.25),method='L-BFGS-B',jac=True,options=dict(ftol=5.e-15,gtol=4e-10,maxiter=iterations,maxcor=14))
    u=unit(z.x.view(complex)[:len(u)])
    gap,h,v=direction(g,A,u)
    H=ent(B.G@u)[0]
    return u,[gap,h,H.min(),(abs(u)>1.e-5).sum(),int(z.success),z.nit]
def runs(seed=166229,rounds=15):
    r=np.random.default_rng(seed)
    t0=time.time();rec=[];U=[]
    for rep in range(rounds):
        for k in [2,3]:
            for g in GIDS:
                while True:
                    A=r.choice(np.arange(1,64),size=k,replace=False)
                    J=generate(A)
                    if len(J)==2**k:break
                u=unit(r.normal(size=2**k)+1j*r.normal(size=2**k))
                for stage,floor in enumerate([r.choice([.017,.11,.21,.35,.42]),0.]):
                    u,row=one(g,A,u,floor)
                    rec.append([rep,g,k,*list(A),*([0]*(3-k)),stage,floor,*row])
                    U.append(np.pad(u,(0,8-len(u))))
        np.savez('states.npz',rows=rec,u=U,seed=seed)
        Z=np.array(rec)
        keep=(Z[:,11]>=3)
        print(rep,'min',Z[:,8].min(),'min k>=3 h>.001,.01,.1,.2',*[np.min(Z[keep&(Z[:,10]>h),8],initial=np.inf) for h in [.001,.01,.1,.2]],'n',len(U),'ok',int(Z[:,12].sum()),'sec',round(time.time()-t0,2),flush=True)
if __name__=='__main__':runs(*map(int,sys.argv[1:]))
