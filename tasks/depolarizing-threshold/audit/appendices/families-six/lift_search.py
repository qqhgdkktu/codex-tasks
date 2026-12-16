"""Complex global search. Divide out the distance to the product locus and enforce a floor."""
from search import phi,exact,ent,unit,unpack,parts,perms,objective,Q,T,a,np,sys,time,itertools,minimize
from scipy.linalg import expm
def value(x,power,floor,mu):
    f,g=objective(x);y,n=unpack(x)
    u,v=y;h,d=ent(u)
    # Negative power mean distance to the nearest low-entanglement cut.
    b=h+1.e-6
    m=np.sum(b**-10)**(-.1)
    w=(m/b)**11
    r=(floor-h).clip(0)
    tax=(.8+r*0).dot(r*r)
    fac=(.3/m)**power
    grad=(-power*f*fac*w/m-1.6*r)
    # Entropic force from the test mode too, for one exploratory stage.
    Hv,Dv=ent(v)
    score=f*fac+tax
    G=np.zeros_like(y)
    if mu:
        t=(.28-Hv).clip(0)
        G[1]=(-2*mu*t)@Dv
        score+=mu*(t@t)
    G[0]=grad@d
    G-=y*np.sum(y.conj()*G,axis=1).real[:,None]
    return score,g*fac+(G/n).ravel().view(float)
def fit(y,power,floor,mu,cap):
    sol=minimize(value,y.ravel().view(float),args=(power,floor,mu),jac=True,method='L-BFGS-B',options=dict(maxiter=cap,maxcor=25,ftol=1.e-14,gtol=4.e-10))
    return unpack(sol.x)[0],sol.nit,sol.success
def rand(r,n):return unit(r.normal(size=n)+1j*r.normal(size=n))
def start(r,g,k):
    bits=(np.arange(64)[:,None]>>np.arange(6))&1
    if g==0:
        u=np.zeros(64,complex)
        for t in range(r.integers(3,10)):
            terms=r.integers(0,2,size=(6,r.integers(1,5)))
            mix=((bits@terms)%2).prod(axis=1)
            u+=np.exp(1j*np.pi*mix)*np.exp(1j*r.uniform(0,6.28))
    elif g==1:
        # arbitrary rows of the two-branch repetition and their independent rotations
        u=np.zeros(64,complex)
        for word in (0,7):
            x=unit(a+r.uniform(0,.3)*rand(r,8))
            U=np.eye(1)
            for _ in range(3):U=np.kron(U,np.linalg.qr(rand(r,4).reshape(2,2))[0])
            u[word::8]=U@x*np.exp(1j*r.uniform(0,6.28))
    elif g==2:
        # Wavefunctions with fixed charge under arbitrary local phase rotations.
        charge=r.choice([-2,-1,1,2],size=6)
        levels=bits@charge
        level=r.choice(levels)
        u=rand(r,64)*(levels==level)
    elif g==3:
        # Coherent sums of incompatible product factorizations
        u=np.zeros(64,complex)
        for cut in r.choice(10,size=r.integers(2,7),replace=False):
            b=unit(a+.08*rand(r,8))
            c=rand(r,8)
            u[perms[cut]]+=np.outer(b,c)*np.exp(1j*r.uniform(0,6.28))
    elif g==4:
        # Chord phases and interactions of three or four bits
        base=rand(r,64)
        u=unit(np.kron(a,a)+r.uniform(0,.5)*base)
        for j in range(14):
            S=r.choice(6,size=r.integers(2,5),replace=False)
            u*=np.exp(1j*r.uniform(0,6.28)*bits[:,S].prod(axis=1))
    elif g==5:
        u=rand(r,64)
        for j in range(r.integers(2,7)):
            W=r.integers(0,64)
            u+=r.uniform(0,2)*u[np.arange(64)^W]*r.choice([1,-1,1j,-1j])
    elif g==6:
        # Rank-two/three paired Schmidt initializations with a prescribed tail
        ga=np.linalg.qr(rand(r,64).reshape(8,8))[0]
        gb=np.linalg.qr(rand(r,64).reshape(8,8))[0]
        vals=np.zeros(8);vals[0]=1;vals[1]=r.uniform(.35,1);vals[2]=r.uniform(0,vals[1])
        u=((ga*vals)@gb.T).ravel()
    else:
        u=rand(r,64)
    return unit(unit(u)+.025*rand(r,64))
def check(r):
    for power in [.45,1.]:
        y=np.array([unit(np.kron(a,a)+.32*rand(r,64)),rand(r,64)])
        x=y.ravel().view(float);z=rand(r,128).view(float)
        f=lambda t:value(x+t*z,power,.3,.001)
        err=abs((f(5.e-6)[0]-f(-5.e-6)[0])/1.e-5-f(0)[1]@z)
        assert err<1.e-6
        print('gradient err',err)
    for dq in (-1e-6,1.e-6):
        f=exact(np.kron(a,a),T-4*dq/3)[0]
        print('calibration',dq,f)
        assert dq*f>0
def run(n,seed):
    r=np.random.default_rng(seed)
    check(r);starttime=time.time()
    records=[]
    for i in range(n):
        group=i%8
        u=start(r,group,i//8)
        f,v,e=exact(u)
        if i%3==2:v=unit(.5*v+rand(r,64))
        y=np.array([u,v])
        floor=[.011,.101,.201,.301,.401,.445,.459,.480][(i//8+group*3)%8]
        power=[.4,.75,.9,1.05][(i//8+group)%4]
        for j,(p,level,mu,nit) in enumerate([(power,floor,.0015,115),(power,floor,0.,125),(0.,floor,0.,145)]):
            y,num,ok=fit(y,p,level,mu,nit)
            f,v,e=exact(y[0]);h=ent(y[0])[0]
            records.append((i,group,j,y[0],v,f,h,p,floor,num,ok))
            if f< -1.e-9:print('NEGATIVE',i,j,f,h.min(),flush=True)
        if (i+1)%8==0 or i+1==n:
            t={k:np.array(x) for k,x in zip('id group stage u v f h power floor num ok'.split(),zip(*records))}
            np.savez('lift%d.npz'%seed,**t)
            f=t['f'];h=t['h'].min(axis=1)
            print(i+1,round(time.time()-starttime,1),*(f[h>=cut].min(initial=1) for cut in [0,.01,.1,.2,.3,.4,.45]),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))
