"""Six-site novelty/quality islands. Numerical exploration. Run python -B islands.py."""
from search import *
from scipy.spatial.distance import cdist
sign=np.array([(-1)**k.bit_count() for k in range(64)])
def twist(a): return a[...,::-1].conj()*sign
def inv(a): return (a+twist(a))/2

def signatures(u):
    h,_=ent(u)
    # Local-unitary and permutation invariants. Sort the three sizes separately.
    s=abs(np.vdot(u,twist(u)))
    return np.r_[np.sort(h[:10])/np.sqrt(10),np.sort(h[10:25])/np.sqrt(15),np.sort(h[25:])/np.sqrt(6),s*.25]

def loss(x,flip,h0,lam,level):
    y=x.view(complex).reshape(2,64)
    if flip: y=inv(y)
    z=y.ravel().view(float)
    f,g=objective(z)
    h,D=ent(unit(y[0]))
    e=(level-h).clip(0)
    # Keep part of the cut profile rather than penalize every low entropy without distinction.
    psi=h-h0
    f+=.5*lam*np.dot(psi,psi)+.25*np.dot(e,e)
    v=(lam*psi-.5*e)@D
    u=unit(y[0])
    G=g.view(complex).reshape(2,64)
    G[0]+=(v-u*np.vdot(u,v).real)/np.linalg.norm(y[0])
    if flip:G=inv(G)
    return f,G.ravel().view(float)

B=np.arange(64)[:,None]>>np.arange(6)&1
def run(seed=163760,gens=9,size=20):
    r=np.random.default_rng(seed)
    def rand(n=64):return unit(r.normal(size=n)+1j*r.normal(size=n))
    def fresh(j):
        if j%4==0:
            # Weighted graph states and parity projection.
            phi=(2*B-1)@r.normal(size=(6,6))
            y=np.exp(1j*np.sum(phi*B,axis=1))*np.exp(r.normal(size=64)*.4)
            return unit(y*(B.sum(1)%2==j//4%2))
        if j%4==1:
            # Tensor network with a random two-edge gate; rank-two spectator subspaces.
            A=np.linalg.qr(np.stack([rand(8),rand(8)]).T)[0]
            x=np.kron(a,A[:,0])+r.uniform(.05,1.)*np.kron(rand(8),A[:,1])
            return unit(x)
        if j%4==2:
            # Three cat overlaps with random sign frustration.
            x=rand();p=np.zeros(64,complex)
            for k in r.choice(10,size=3,replace=False):
                p[perms[k]]+=np.outer(rand(8),rand(8))
            return unit(p+x*.05)
        return rand()
    def vary(x,y,j):
        z=x.copy()
        p=perms[r.integers(10,25)]
        if j%5==0:
            z=unit(z+r.uniform(-.7,.7)*rand(1)[0]*y)
        if j%5==1:
            # Exchange the leading Schmidt vector of a two-site marginal.
            U,s,V=np.linalg.svd(z[p],full_matrices=False)
            U0=np.linalg.svd(y[p],full_matrices=False)[0]
            z[p]=U0@(s[:,None]*V)
        if j%5==2:
            # Filter by a two-site rank-one projector.
            v=rand(4);z[p]+=r.uniform(-1.,1.)*np.outer(v,v.conj()@z[p])
        if j%5==3:
            # Coherent Pauli rotation across 3, 4, or 5 sites.
            k=r.choice(6,size=r.integers(3,6),replace=False);P=r.integers(1,4,size=len(k))
            y=z.copy()
            for l,b in zip(k,P):
                if b&1:y=y[np.arange(64)^(1<<l)]
                if b&2:y*=1.-2*B[:,l]
                if b==3:y*=-1j
            t=r.uniform(-.8,.8)
            z=np.cos(t)*z+1j*np.sin(t)*y
        if j%5==4:
            z+=r.uniform(-.8,.8)*twist(z)
        return unit(z+r.uniform(.001,.12)*rand())
    for flip in [False,True]:
        y=rand(128).view(float)
        v=rand(128).view(float);eps=2.e-6
        args=(flip,ent(rand())[0],.02,.45)
        A=(loss(y+eps*v,*args)[0]-loss(y-eps*v,*args)[0])/(2*eps)
        assert abs(A-loss(y,*args)[1]@v)<2e-8
    print('gradient tests PASS at both spin regimes',flush=True)
    U=[];rec=[];H=[];desc=[];archive=[];pool=[];t0=time.time()
    for k in range(gens):
        children=[]
        for j in range(size):
            flip=(j%5==2)
            if not k or j<3:u=fresh(k+j)
            else:
                x,y=r.choice(pool,2)
                u=vary(U[x],U[y],j+k)
            if flip:u=unit(inv(u))
            h0=ent(u)[0]
            level=r.choice([.016,.107,.215,.34,.45,.48]) if not flip else .5
            v=exact(u)[1]
            if flip:v=unit(inv(v if np.linalg.norm(inv(v))>.01 else 1j*v))
            for stage,(lam,hmin,keep,nit) in enumerate([(r.choice([.001,.005,.03]),level,flip,72),(0.,level,flip,100),(0.,0.,False,135)]):
                if stage==2:
                    u=unit(u+1.e-5*rand())
                    v=exact(u)[1]
                x=np.stack([u,v]).ravel().view(float)
                sol=minimize(loss,x,method='L-BFGS-B',args=(keep,h0,lam,hmin),jac=True,
                    options=dict(ftol=5.e-15,gtol=4.e-10,maxiter=nit,maxcor=20))
                y=sol.x.view(complex).reshape(2,64)
                if keep:y=inv(y)
                u,v=map(unit,y)
                gap,v,e=exact(u)
                if keep:v=unit(inv(v if np.linalg.norm(inv(v))>.01 else 1j*v))
                h=ent(u)[0]
                rec.append([k,j,stage,gap,h.min(),flip,level,lam,sol.nit,sol.success,.5-e[-2],abs(np.vdot(u,twist(u)))])
                U.append(u.copy());H.append(h);desc.append(signatures(u))
                if stage!=2:children.append(len(U)-1)
        # k-nearest distances to this batch and a growing novelty archive.
        ids=children+archive
        d=cdist(np.array(desc)[children],np.array(desc)[ids])
        np.fill_diagonal(d,np.inf)
        novelty=np.sort(d,axis=1)[:,:5].mean(axis=1)
        # Half the parents selected on novelty alone. Others on gap stratified by cut.
        pool=[children[i] for i in np.argsort(-novelty)[:8]]
        archive+=pool[:5]
        for lo,hi in zip((.0001,.05,.15,.25,.4,.45,.49),(.05,.15,.25,.4,.45,.49,.501)):
            group=[i for i in children if lo<rec[i][4]<=hi]
            if group:pool.append(min(group,key=lambda i:rec[i][3]))
        np.savez('islands.npz',u=U,rows=rec,h=H,desc=desc,archive=archive,seed=seed)
        Z=np.array(rec)
        print(k,'min',Z[:,3].min(),'min h>.1, .2, .45, .49999',*[np.min(Z[Z[:,4]>cut,3],initial=np.inf) for cut in (.1,.2,.45,.49999)],'speeds',int(np.sum(Z[:,9])),len(U),round(time.time()-t0,1),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
