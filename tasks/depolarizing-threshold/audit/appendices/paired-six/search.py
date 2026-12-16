"""Six-site direct two-ray search. Real gradients on pairs of complex spheres."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import numpy as np,sys,itertools,time
from scipy.optimize import minimize
Q=.22139222157712458061741315580171
T=1-4*Q/3
D=64
sites=tuple(range(6))
parts=[c for k in (3,2,1) for c in itertools.combinations(sites,k) if k<3 or c[0]==0]
perms=[np.arange(D).reshape((2,)*6).transpose(c+tuple(i for i in sites if i not in c)).reshape(2**len(c),-1) for c in parts]
def unit(x):return x/np.linalg.norm(x)
a=unit(np.array([0,1,1,0,1,0,0,.0963962976678705626686338],complex))
def phi(A,t=T):
    D=A.shape[-1]
    A=A.copy(order='C')
    for s in range(D.bit_length()-1):
        k=1<<s;b=D//(2*k)
        M=A.reshape(-1,b,2,k,b,2,k)
        tr=(M[:,:,0,:,:,0,:]+M[:,:,1,:,:,1,:])*((1-t)*.5)
        A*=t
        M[:,:,0,:,:,0,:]+=tr
        M[:,:,1,:,:,1,:]+=tr
    return A
def exact(u,t=T):
    d=len(u)
    l,P=np.linalg.eigh(phi(np.outer(u,u.conj()),t))
    M=phi(np.einsum('ki,j->kij',np.eye(d),u.conj()),t)
    K=((P.T.conj()@M@P)/np.sqrt(l[:,None]+l[None,:])).reshape(d,-1).T
    e,V=np.linalg.eigh(K.T.conj()@K-.5*np.outer(u,u.conj()))
    return .5-e[-1],V[:,-1],e
def ent(u):
    h=[];gr=np.zeros((len(parts),D),complex)
    for n,ids in enumerate(perms):
        L=u[ids]
        R=L@L.T.conj()
        h.append(1.-np.vdot(R,R).real)
        gr[n,ids]=-4*(R@L)
    return np.array(h),gr
def unpack(x):
    Y=x.view(np.complex128).reshape(2,-1)
    norms=np.linalg.norm(Y,axis=1)[:,None]
    return Y/norms,norms
def objective(x,level=0.,t=T):
    y,norms=unpack(x)
    u,v=y
    rho,S=phi(np.array([np.outer(u,u.conj()),np.outer(v,u.conj())]),t)
    l,P=np.linalg.eigh(rho);Pt=P.conj().T
    W=P@((Pt@S@P)/(l[:,None]+l[None,:]))@Pt
    H=W.conj().T
    F,B=phi(np.array([W@H+H@W,W]),t)
    z=np.vdot(u,v)
    score=.5-np.vdot(S,W).real+.5*abs(z)**2
    g=np.array([2*(F@u-B.conj().T@v)+v*z.conjugate(),-2*B@u+u*z])
    if level:
        h,d=ent(u)
        r=(level-h).clip(0)
        score+=.05*(r@r)
        g[0]-=.1*r@d
    g-=y*np.sum(y.conj()*g,axis=1).real[:,None]
    return score,(g/norms).ravel().view(float)
def fit(y,level,nit):
    sol=minimize(objective,y.ravel().view(float),args=(level,),jac=True,method='L-BFGS-B',options=dict(maxiter=nit,ftol=1.e-15,gtol=4e-10,maxcor=18))
    return unpack(sol.x)[0],sol.nit,sol.success
def rand(n):return unit(rng.normal(size=n)+1j*rng.normal(size=n))
def start(group,i):
    b=exact(a)[1]
    if group==0:
        # coherent logical coupling via a rotated Schmidt basis
        c=unit((1-rng.random())*b+rng.random()*rand(8));c=unit(c-a*np.vdot(a,c))
        d=unit((1-rng.random())*b+rng.random()*rand(8));d=unit(d-a*np.vdot(a,d))
        return unit(np.kron(a,a)+rng.uniform(.03,1)*np.exp(1j*rng.uniform(0,6.28))*np.kron(c,d))
    if group==1:
        u=np.zeros(D,complex)
        for k in rng.choice(10,size=rng.integers(2,11),replace=False):
            u[perms[k]]+=np.exp(1j*rng.uniform(0,6.28))*np.outer(a,a)
        return unit(u+.01*rand(D))
    if group==2:
        bits=(np.arange(64)[:,None]>>np.arange(6))&1
        g=np.triu(rng.choice([0,np.pi],(6,6))+rng.normal(0,.5,(6,6)),1)
        return unit(np.kron(a,a)*np.exp(1j*np.einsum('ki,ij,kj->k',bits,g,bits))+.05*rand(D))
    if group==3:
        u=np.zeros(D,complex)
        for k in rng.choice(10,size=rng.integers(2,11),replace=False):
            u[perms[k]]+=np.exp(1j*rng.uniform(0,6.28))*np.outer(a[np.arange(8)^rng.integers(8)],a[np.arange(8)^rng.integers(8)])
        return unit(u+.03*rand(D))
    if group==4:
        u=rand(D);u[rng.choice(D,size=rng.integers(8,60),replace=False)]=0
        return unit(u+.01*rand(D))
    return rand(D)
def controls():
    u=np.kron(a,a)
    for dq in (-1e-6,0.,1e-6):
        val,v,e=exact(u,T-4*dq/3)
        print('control',dq,val,e[-4:])
        assert abs(val)<1e-12 if dq==0 else dq*val>0
    x=np.array([rand(D),rand(D)]).ravel().view(float)
    for level in (0.,.75):
        d=rand(128).view(float)
        f=lambda r:objective(x+r*d,level)
        err=abs((f(1e-5)[0]-f(-1e-5)[0])/2e-5-f(0)[1]@d)
        print('grad err',level,err)
        assert err<1e-7
def run(n,seed):
    global rng
    rng=np.random.default_rng(seed)
    controls()
    rows=[];st=time.time()
    for i in range(n):
        group=i%6
        level=[.05,.15,.3,.43,.01,.23][(i//6+group)%6]
        u=start(group,i)
        v=exact(u)[1]
        y,nit,ok=fit(np.array([u,v]),level,100)
        z,nz,oz=fit(y,0.,145)
        for k,Y,it,o in [(0,y,nit,ok),(1,z,nz,oz)]:
            s,v,e=exact(Y[0]);h=ent(Y[0])[0]
            rows.append((i,group,level,k,Y[0],v,s,h,it,o))
            if s<-2e-11:print('POSSIBLE',i,k,s,flush=True)
        if i%6==5 or i+1==n:
            ds={k:np.array(v) for k,v in zip('id group level release u v deficit h nit success'.split(),zip(*rows))}
            np.savez('six%d.npz'%seed,**ds)
            h=ds['h'];s=ds['deficit']
            print(i+1,round(time.time()-st,2),s.min(),*[s[h.min(axis=1)>v].min(initial=1) for v in [.01,.1,.2,.4]],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))
