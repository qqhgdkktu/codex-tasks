"""Population search in six-qubit pure states with independent pair matchings and phases."""
from search import *
from itertools import permutations
def val(y,p,level):
    f,g=objective(y)
    (u,v),n=unpack(y)
    h,D=ent(u)
    e=np.maximum(0.,level-h)
    b=h+.0001
    z=np.sum(b**-5)**(-.2)
    a=(.1/z)**p
    E=a*f+e@e
    g*=a
    vec=(-p*f*a/z*(z/b)**6-2*e)@D
    g[:128]+=np.ascontiguousarray((vec-u*np.vdot(u,vec).real)/n[0,0]).view(float)
    return E,g
bits=np.arange(64)[:,None]>>np.arange(6)&1
def rvec(n):return unit(r.normal(size=n)+1j*r.normal(size=n))
def paired():
    p=r.permutation(6)
    return np.kron(np.kron(rvec(4),rvec(4)),rvec(4)).reshape([2]*6).transpose(p).ravel()
def phases(u):
    Q=np.triu(r.normal(size=(6,6)),1)
    w=bits@r.normal(size=6)+((bits@Q)*bits).sum(axis=1)
    return u*np.exp(1j*w*r.uniform(.02,2.4))
def fresh(j):
    if j%4==0:return unit(paired()+rvec(1)[0]*paired()+r.uniform(.1,.8)*paired())
    if j%4==1:
        x=rvec(64); weights=bits.sum(axis=1)
        return unit(x*np.isin(weights,r.choice(range(7),size=3,replace=False)))
    if j%4==2:return phases(paired()+paired()+paired())
    return phases(unit(np.kron(a,rvec(8))+np.kron(rvec(8),a)+r.uniform(0.,.9)*paired()))
def mutate(U,j):
    x=U[r.integers(len(U))]
    y=U[r.integers(len(U))].reshape([2]*6).transpose(r.permutation(6)).ravel()
    if j%5==0:return unit(phases(x)+r.uniform(.03,1.)*rvec(1)[0]*y)
    if j%5==1:return unit(x+r.uniform(.005,.4)*phases(paired()))
    if j%5==2:
        mask=bits@r.integers(2,size=6)%2
        return unit(x*(1-mask)+rvec(1)[0]*y*mask)
    if j%5==3:
        # coherent mixture, followed by a random two-site unitary
        p=perms[r.integers(10,25)]
        W=np.linalg.qr(np.stack([rvec(4) for _ in range(4)]))[0]
        u=unit(x+r.uniform(.05,.3)*y)
        u[p]=W@u[p]
        return u
    return unit(fresh(j//5))
def run(seed,gens,count):
    global r
    r=np.random.default_rng(seed)
    tt=time.time();rec=[];U=[];pool=[]
    y=np.array([rvec(64),rvec(64)]).ravel().view(float)
    t=rvec(128).view(float)
    for p,l in [(1.07,.26),(.5,.015),(0.,0.)]:
        assert abs((val(y+1.e-6*t,p,l)[0]-val(y-1.e-6*t,p,l)[0])/2e-6-val(y,p,l)[1]@t)<1e-7
    print('gradient pass',flush=True)
    for k in range(gens):
        children=[]
        for j in range(count):
            u=fresh(j) if not pool else mutate(pool,j)
            u=unit(u+1.e-4*rvec(64))
            for stage,(p,l,nit) in enumerate([(1.07,[.015,.08,.20,.35][j%4],90),(.45,.004,60),(0.,0.,120)]):
                v=exact(u)[1]
                sol=minimize(val,np.array([u,v]).ravel().view(float),args=(p,l),method='L-BFGS-B',jac=True,options=dict(ftol=5e-15,gtol=4e-10,maxiter=nit,maxcor=20))
                u=unpack(sol.x)[0][0]
                h=ent(u)[0].min()
                gap=exact(u)[0]
                rec.append([k,j,stage,gap,h,sol.success,sol.nit]);U.append(u.copy())
                if stage==0:children.append((gap/max(h,1.e-9),u.copy()))
        # Stratify parents by minimum cut entropy. Keep distinct basins when possible.
        rank=sorted(children,key=lambda t:t[0])
        pool=[u for _,u in rank[:5]]
        for x,y in [(0.,.05),(.05,.18),(.18,.37),(.37,1.)]:
            pool+=[u for _,u in rank if x<ent(u)[0].min()<=y][:2]
        np.savez('evolve.npz',u=U,rows=rec,seed=seed)
        Z=np.array(rec)
        print(k,'min',np.min(Z[:,3]),'min h>.001',np.min(Z[Z[:,4]>.001,3]),'near-zero',sum(Z[:,3]<1.e-12),'sec',round(time.time()-tt,2),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
