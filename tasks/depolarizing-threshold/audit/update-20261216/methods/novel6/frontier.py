"""Refine diverse six-qubit rays subject to cut floors, then release them."""
from peek import *
def merit(x,q,rho,mu,level):
    val,grad=objective(x,t=1-4*q/3)
    (u,v),norms=unpack(x)
    h,D=ent(u)
    g=(mu+rho*(level-h)).clip(0)
    y=g@D
    grad[:128]-=np.ascontiguousarray((y-u*np.vdot(u,y).real)/norms[0,0]).view(float)
    return val+(g@g)/(2*rho),grad
def walk(x,level):
    u=x;mu=np.zeros(31);q=Q
    for j,rho in enumerate((.045,.09,.18,.4,.85,1.9,5.,13.,30.)):
        y=np.stack([u,exact(u,1-4*q/3)[1]])
        sol=minimize(merit,y.ravel().view(float),args=(q,rho,mu,level+2.e-7),jac=True,
                    method='L-BFGS-B',options=dict(maxiter=120,maxcor=25,ftol=3.e-15,gtol=4e-10))
        u=unpack(sol.x)[0][0]
        h=ent(u)[0]
        mu=(mu+rho*(level+2.e-7-h)).clip(0.)
        q=root(u)
    return u,q
def release(u):
    r=np.random.default_rng(676)
    start=unit(u+1.e-5*unit(r.normal(size=64)+1j*r.normal(size=64)))
    y=np.stack([start,exact(start)[1]])
    sol=minimize(objective,y.ravel().view(float),jac=True,method='L-BFGS-B',options=dict(
        maxiter=300,maxcor=25,ftol=2.e-15,gtol=4e-10))
    z=unpack(sol.x)[0][0]
    return z,exact(z)[0],ent(z)[0].min(),sol.success
def rank(u,A,S,h,k):
    pool=np.flatnonzero(A[:,4]>.81*h)
    val=A[:,3]+np.abs(A[:,4]-h)*.004
    chosen=[]
    for i in pool[np.argsort(val[pool])]:
        if all(np.linalg.norm(S[j]-S[i])>.035 for j in chosen):chosen.append(i)
        if len(chosen)>=k:break
    return chosen
def compute(name,k,levels):
    f=np.load('islands.npz');x=f['u'];z=f['rows'];D=f['desc'];print(len(z))
    st=time.time();rec=[];U=[]
    for a0 in levels:
        for i in rank(x,z,D,a0,k):
            if a0==.50:
                y=unit(inv(x[i])); q=root(y)
            else:y,q=walk(x[i],a0)
            h=ent(y)[0]
            print(len(U),i,a0,np.min(h),q,abs(np.vdot(y,twist(y))),flush=True)
            v,g,p,ok=release(y)
            print('released',g,p,ok,round(time.time()-st,2),flush=True)
            rec.append([i,a0,np.min(h),q,g,p,ok]);U.append([y,v])
            np.savez(name+'.npz',u=U,rows=rec)
if __name__=='__main__':compute(sys.argv[1],int(sys.argv[2]),list(map(float,sys.argv[3:])))
