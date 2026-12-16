"""Two orthogonal modes, followed by symmetry release. Diagnostics, not an upper bound."""
from search import phi,exact,unit,ent,parts,perms,a,Q,T
import numpy as np
from scipy.optimize import minimize
import time,sys
def loss(x,dbl=1.,floor=0.,scale=0.):
    y=x.view(complex).reshape(3,-1)
    n=np.linalg.norm(y,axis=1)[:,None]
    u,v,w=y/n
    h,U=np.linalg.eigh(phi(np.outer(u,u.conj())))
    V=U.T.conj()
    r=np.array([v,w])
    S=phi(r[:,:,None]*u.conj())
    W=U@((V@S@U)/(h[:,None]+h[None,:]))@V
    Z=W.conj().transpose(0,2,1)
    D=phi(W@Z+Z@W)
    B=phi(W)
    b=r@u.conj()
    f=.5-np.sum(S.conj()*W,axis=(1,2)).real+.5*abs(b)**2
    gu=2*(D@u-(B.conj().transpose(0,2,1)@r[:,:,None])[:,:,0])+r*b.conj()[:,None]
    gr=-2*(B@u)+b[:,None]*u
    g=np.array([gu[0]+dbl*gu[1],gr[0],dbl*gr[1]])
    E=f[0]+dbl*f[1]
    if floor or scale:
        H,d=ent(u)
        t=(floor-H).clip(0)
        b=H+.003
        z=np.sum(b**-5)**(-.2)
        fac=(.15/z)**scale
        g*=fac
        g[0]+=(-scale*fac*E/z*(z/b)**6-2*t)@d
        E=fac*E+t@t
    z=np.vdot(v,w)
    E+=.7*dbl*abs(z)**2
    g[1]+=1.4*dbl*w*z.conjugate()
    g[2]+=1.4*dbl*v*z
    g-=(y/n)*np.sum((y/n).conj()*g,axis=1).real[:,None]
    return E,(g/n).ravel().view(float)
def init(r,j):
    rand=lambda n:unit(r.normal(size=n)+1j*r.normal(size=n))
    g=j%6
    m=np.arange(64)
    def orbit(y):return np.roll(y.reshape([2]*6).transpose((5,0,1,2,3,4)).ravel(),0)
    if g in (0,1):
        # momentum on 6-cycle or alternating halves, broken by a small perturbation below
        y=np.zeros(64,complex)
        y[(np.array([k.bit_count() for k in range(64)])==3) if g==0 else (m%3==0)]=1
        L=y*rand(64);u=0.
        for h in range(6):
            u+=L*np.exp(2j*np.pi*h*((j//6)%6)/6)
            L=orbit(L)
    if g==2:
        # kinetic coupling between the two low modes
        A=np.kron(a,a);p=exact(a)[1]
        u=A+np.exp(1j*r.uniform(0,6.28))*np.kron(p,p)*r.uniform(.1,.8)
        u+=np.exp(1j*r.uniform(0,6.28))*A[m^r.integers(1,64)]*r.uniform(.1,.8)
    if g==3:
        u=np.zeros(64,complex)
        for k in range(3):
            s=r.integers(0,10)
            u[perms[s]]+=np.outer(a,rand(8))*np.exp(1j*r.uniform(0,6.28))
    if g==4:
        # arbitrary states with three simultaneous sign/phase checks
        b=m[:,None]>>np.arange(6)&1
        u=rand(64)*(np.all((b@r.integers(0,2,(6,3)))%2==0,axis=1))
    if g==5:u=rand(64)
    if np.linalg.norm(u)<1e-8:u=rand(64)
    u=unit(u+r.uniform(.001,.08)*rand(64))
    v=exact(u)[1]
    w=unit(rand(64)+.5*exact(u[m^r.integers(1,64)])[1])
    return np.array([u,v,unit(w-v*np.vdot(v,w))])
def run(count,seed):
    r=np.random.default_rng(seed)
    t0=time.time();rows=[];us=[]
    y=init(r,5).ravel().view(float)
    z=unit(r.normal(size=y.shape))
    for p in [(1.,.45,.3),(.25,.1,.25),(0.,0.,0.)]:
        h=2e-6
        assert abs((loss(y+h*z,*p)[0]-loss(y-h*z,*p)[0])/(2*h)-loss(y,*p)[1]@z)<5e-8
    for j in range(count):
        y=init(r,j).ravel().view(float)
        for k,params in enumerate([(1.,.08,.1),(.1,.04,.3),(0.,.015,.15),(0.,0.,0.)]):
            sol=minimize(loss,y,method='L-BFGS-B',jac=True,args=params,options={'maxiter':110,'ftol':3e-15,'gtol':3e-10,'maxcor':25})
            Y=sol.x.view(complex).reshape(3,-1)
            Y=Y/np.linalg.norm(Y,axis=1)[:,None]
            u=Y[0]
            m,u1,e=exact(u)
            y=Y.ravel().view(float)
            if k>=1:Y[1]=u1
            r0=ent(u)[0].min()
            rows.append([j,k,m,.5-e[-2],r0,sol.nit,sol.success])
            us.append(u.copy())
            if m<-1e-10 or j%4==3 and k==3:
                np.savez('branch.npz',rows=np.array(rows),u=us,seed=seed)
                print(j,k,'gap',m,'h',r0,'minimum',np.min(np.array(rows)[:,2]),'sec',round(time.time()-t0,1),flush=True)
    np.savez('branch.npz',rows=np.array(rows),u=us,seed=seed)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))
