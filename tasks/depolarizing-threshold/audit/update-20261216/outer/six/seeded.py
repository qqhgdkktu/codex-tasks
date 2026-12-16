"""Perturb padded critical states in all spectator directions up to the spectator graph representatives."""
from rank import *
def ls(g,A,U):
 J,R=span(A)
 return np.array([U[j] for j in J])
def second(seed=688161):
 r=np.random.default_rng(seed)
 V=unit(np.array([1.,1.,1.,.09639629766787056]))
 U=[];rec=[];ts=time.time()
 # A base {0,3,5,6} gives the critical triple after a local X (in graph coordinates).
 # Partition spectator states by their three connected-component graphs.
 for g in (0,1<<12,3<<12):
    for s in range(1,8):
        for off in [0,1]:
            A=[3,5,(8*s)^off]
            z=np.r_[V,np.zeros(4)]
            assert abs(blocks(g,A,1,z)[0])<2.e-12
            for j in range(4):
                t=[.08,.23,.49,.8][j]
                u=unit(np.r_[V+.02*unit(r.normal(size=4)+1j*r.normal(size=4)),t*unit(r.normal(size=4)+1j*r.normal(size=4))])
                for stage,floor in enumerate([[.012,.11,.21,.38][j],0.]):
                    u,row=one(g,A,u,floor,130)
                    rec.append([j,g,3,*A,stage,floor,*row]);U.append(u)
        np.savez('seeded.npz',u=U,rows=rec,seed=seed)
        Z=np.array(rec)
        keep=(Z[:,11]>=3)
        print(g,s,'min',Z[:,8].min(),'min h>.001,.01,.1,.2',*[np.min(Z[keep&(Z[:,10]>h),8],initial=np.inf) for h in [.001,.01,.1,.2]],'n',len(U),'ok',int(Z[:,12].sum()),'sec',round(time.time()-ts,2),flush=True)
if __name__=='__main__':second()
