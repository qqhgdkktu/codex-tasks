"""Recompute optimized outer scores and search for violations in any syndrome."""
from rank import *
def verify(name):
    f=np.load(name+'.npz',allow_pickle=False)
    A,U=f['rows'],f['u'];worst=0.;out=[]
    assert len(A)==(1560 if name=='states' else 336)
    for i,row in enumerate(A):
        g,B,u=get(f,i);J,R=span(B);h=int(row[9])
        assert h in R[1:] and abs(np.linalg.norm(u)-1)<1.e-12
        val,v,_=blocks(g,B,h,u)
        G=graph(g)[0];X=G[:,J]@u;Y=G[:,J^h]@v
        own=objective(np.stack([X,Y]).ravel().view(float))[0]
        worst=max(worst,abs(val-own),abs(val-row[8]))
        hmin=ent(X)[0].min()
        assert abs(hmin-row[10])<1e-12
        gap,V,e=exact(X)
        assert gap<=val+1e-12
        out.append([i,g,len(B),h,hmin,val,gap,abs(np.vdot(X,V))])
    assert worst<1e-12
    T=np.array(out)
    print(name,len(A),'success',int(A[:,12].sum()),'max disagreement',worst,flush=True)
    for floor in [-1,1e-10,.001,.01,.1,.2]:
        V=T[(T[:,4]>floor)&(A[:,11]>=3)]
        if len(V)>0:
            print('active>=3 h>',floor,'n',len(V),'min outer, full',V[:,5].min(),V[:,6].min(),'at',int(V[np.argmin(V[:,6]),0]))
    print('overall min full',T[:,6].min(),'lowest h>1e-10',np.min(T[T[:,4]>1e-10,6]),flush=True)
    assert np.min(T[:,6])>-2.e-12
    np.savez(name+'-direct.npz',rows=T)
if __name__=='__main__':
    verify('states');verify('seeded')
    print('physical cross-checks PASS')
