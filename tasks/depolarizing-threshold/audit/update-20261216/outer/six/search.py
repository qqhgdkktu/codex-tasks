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
