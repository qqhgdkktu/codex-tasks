"""Augmented Lagrange iterations on all complex amplitudes with 31 cuts. Release the constraints at q3."""
from search import *
from scipy.optimize import brentq
def root(u):
    return brentq(lambda q:exact(u,1-4*q/3)[0],.17,.23,xtol=1.e-13)
def merit(x,q,rho,mu,level):
    val,grad=objective(x,t=1-4*q/3)
    (u,v),norms=unpack(x)
    h,D=ent(u)
    g=(mu+rho*(level-h)).clip(0)
    y=g@D
    grad[:128]-=np.ascontiguousarray((y-u*np.vdot(u,y).real)/norms[0,0]).view(float)
    return val+(g@g)/(2*rho),grad
def steps(u,level):
    mu=np.zeros(31);q=Q
    for j,rho in enumerate([.06,.12,.32,.6,1.2,2.,5.,12.]):
        y=np.stack([u,exact(u,1-4*q/3)[1]])
        sol=minimize(merit,y.ravel().view(float),args=(q,rho,mu,level+3e-8),jac=True,method='L-BFGS-B',options=dict(maxiter=120,maxcor=25,ftol=1.e-15,gtol=4e-10))
        u=unpack(sol.x)[0][0]
        h=ent(u)[0]
        mu=(mu+rho*(level+3e-8-h)).clip(0.)
        q=root(u)
    return u,q
def seeds(level):
    x=np.load('branch.npz');R=x['rows'];v=x['u']
    choose=np.argsort(R[:,2]+.006*abs(R[:,4]-level)+.01*(R[:,4]<.75*level))
    for j in [0,2,7]:yield v[choose[j]]
    yield from np.load('candidates.npz')['u']
    for row in [[(27932807483,1406960890),(27953447379,-2811865019),(2727432944,214670)],[(27121933504,4599668381),(27502632310,-9073283170),(2991888668,11822277)]]:
        X=np.zeros((8,8),complex);X[[1,2,4,7],0]=[complex(i,j)/2**36 for i,j in [row[0],*row]]
        X[:,7]=X[:,0].conj()
        yield unit(X.ravel())
def run():
    r=np.random.default_rng(11623)
    out=[];rows=[]
    st=time.time()
    for level in [.01,.1,.2,.4,.45]:
        for j,u in enumerate(seeds(level)):
            u=unit(u+(0. if j in [3,4] else .002)*unit(r.normal(size=64)+1j*r.normal(size=64)))
            u,q=steps(u,level)
            h=ent(u)[0].min()
            y=np.stack([u,exact(u)[1]])
            (v,_),it,done=fit(y,0.,160)
            m=exact(v)[0]
            print(level,j,h,format(q,'.13f'),m,done,round(time.time()-st,2),flush=True)
            out.append([u,v]);rows.append([level,j,h,q,m,done])
            np.savez('refined.npz',u=out,rows=rows)
if __name__=='__main__':run()
