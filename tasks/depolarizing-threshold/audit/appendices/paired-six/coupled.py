"""Constrained and unconstrained complex variational search with deliberately connected seeds."""
from search import a,phi,exact,unit,unpack,parts,perms,ent,objective,Q,T,D,np,sys,time,itertools,minimize
from scipy.optimize import brentq
def value(x,target,k,t=T):
    f,g=objective(x,0.,t)
    if k:
        y,n=unpack(x)
        h,d=ent(y[0])
        s=(target-h).clip(0)
        grad=2*k*(-s)@d
        grad-=y[0]*np.vdot(y[0],grad).real
        g=g.copy()
        g[:128]+=grad.view(float)/n[0,0]
        f+=k*(s@s)
    return f,g
def runfit(y,target,k,nit,t=T):
    sol=minimize(value,y.ravel().view(float),args=(target,k,t),jac=True,method='L-BFGS-B',options=dict(maxiter=nit,ftol=1.e-15,gtol=4e-10,maxcor=35))
    return unpack(sol.x)[0],sol.nit,sol.success
def random(rng,n):
    return unit(rng.normal(size=n)+1j*rng.normal(size=n))
def start(rng,group,i):
    b=exact(a)[1]
    u=np.zeros(D,complex)
    if group==0:
        g=np.roll(a,1)
        for j in range(3):
            s=np.arange(8)^2**j
            u+=np.exp(1j*rng.uniform(0,6.284))*np.kron(a[s],a[s])
        u+=rng.uniform(1,4)*np.kron(a,a)
    elif group==1:
        # Fixed excitation subsector, with complex phases and free release.
        idc=[k for k in range(64) if k.bit_count()==2+i%2]
        u[idc]=random(rng,len(idc))
    elif group==2:
        # Product of crossed Bell pairs, then add a second matching
        for perm in rng.permutation(10)[:rng.integers(2,6)]:
            st=np.eye(8,dtype=complex)[rng.permutation(8)]*np.exp(1j*rng.uniform(0,6.283,size=8))
            u[perms[perm]]+=st
    elif group==3:
        # Spectator near GHZ, tightly coupled via a variable Schmidt component
        d=np.zeros(8,complex);d[[0,7]]=[1.,np.exp(1j*rng.uniform(0,6.283))]
        d=unit(d)
        e=np.zeros(8,complex);e[[0,7]]=[d[0],-d[-1]]
        u=np.kron(a,d)+rng.uniform(.15,1)*np.kron(b,e)
    elif group==4:
        # Logical mixing of fully symmetric excitation modes
        A=np.array([unit(np.array([float(i.bit_count()==k) for i in range(8)])) for k in range(4)])
        u=(A.T@random(rng,16).reshape(4,4)@A).ravel()
    elif group==5:
        # Ring in the computational basis
        u[0]=1.
        for k in range(6):
            u[2**k+2**((k+1)%6)]=rng.uniform(.5,2.)
            u[2**k+2**((k+2)%6)]=rng.uniform(.1,.5)*rng.choice([-1,1])
    elif group==6:
        u=random(rng,D)
    else:
        d=unit(np.array([1.,0.,0.,0.,0.,0.,0.,1.]))
        coeff=(np.arange(8)[:,None]>>np.arange(3)[None,:])&1
        phase=coeff@rng.uniform(-np.pi,np.pi,(3,3))@coeff.T
        u=(np.outer(a,unit(a+.7*d))*np.exp(1j*phase)).ravel()
    return unit(unit(u)+.015*random(rng,D))
def check():
    rng=np.random.default_rng(358)
    x=random(rng,128).view(float)
    z=random(rng,128).view(float)
    f=lambda h:value(x+h*z,.61,1.3)
    err=abs((f(1e-6)[0]-f(-1e-6)[0])/2e-6-f(0)[1]@z)
    print('gradient check',err,flush=True)
    assert err<2e-7
    z=np.kron(a,a)
    for dq in (-1.e-6,1.e-6):
        s=exact(z,T-4*dq/3)[0];print('calibration',dq,s,flush=True)
        assert s*dq>0
def run(n,seed):
    check();rng=np.random.default_rng(seed);st=time.time();records=[]
    for i in range(n):
        group=i%8
        u=start(rng,group,i//8)
        target=[.015,.05,.101,.201,.301,.401,.446,.475][(i//8+group*3)%8]
        y=np.array([u,exact(u)[1]])
        for k,nit in [(.05,130),(.5,110),(5.,70),(0.,155)]:
            y,it,ok=runfit(y,target,k,nit)
            if k not in (0.,5.):continue
            u=y[0].copy()
            f,v,e=exact(u)
            h=ent(u)[0]
            records.append((i,group,target,k,it,ok,u,v,f,h))
            if f< -1.e-10:print('NEGATIVE',i,k,f,h.min(),flush=True)
        if i%8==7 or i==n-1:
            t={k:np.array(v) for k,v in zip('id group target k it ok u v f h'.split(),zip(*records))}
            np.savez('coupled%d.npz'%seed,**t)
            f=t['f'];h=t['h'].min(axis=1)
            print(i+1,round(time.time()-st,2),*(f[h>=z].min(initial=1) for z in [0,.01,.05,.1,.2,.3,.4,.44]),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))
