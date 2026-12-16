"""Conjugate branches with independently shaped shoulders on a fixed entropy shell."""
from search import phi,exact,unit,ent,np,sys,time
from scipy.optimize import brentq,minimize
def ray(shape,h):
    d,z,t=shape
    a=unit(np.array([0,1,1,0,d,0,0,z]))
    b=unit(np.array([0,1,1,0,-(2+z*t)/d,0,0,t]))
    p=(1-np.sqrt(1-2*h))/2
    branches=np.zeros((8,8),complex)
    branches[:,0]=np.sqrt(1-p)*a+1j*np.sqrt(p)*b
    branches[:,7]=branches[:,0].conj()
    return unit(branches.ravel())
def deficit(u,q):
    # The dominant critical mode in this family has even first charge
    # and spectator word 000 or 111. Direct full eigensystem tested after fitting.
    l,P=np.linalg.eigh(phi(np.outer(u,u.conj()),1-4*q/3))
    ids=np.array([8*i+j for i in [0,3,5,6] for j in [0,7]])
    C=phi(np.einsum('ki,j->kij',np.eye(64)[ids],u.conj()),1-4*q/3)
    J=((P.T.conj()@C@P)/np.sqrt(l[:,None]+l[None,:])).reshape(len(ids),-1)
    return .5-np.linalg.eigvalsh(J.conj()@J.T)[-1]
def fit(h):
    x=[1.,.096,0.]
    q=.2213922
    for _ in range(3):
        sol=minimize(lambda x:deficit(ray(x,h),q),x,method='Nelder-Mead',
            options=dict(xatol=5.e-7,fatol=4.e-15,maxiter=180))
        x=sol.x
        w=ray(x,h)
        q=brentq(lambda z:deficit(w,z),.19,.223,xtol=5.e-15)
    u=np.round(w*2**36)/2**36
    q=brentq(lambda z:exact(unit(u),1-4*z/3)[0],.19,.224,xtol=5.e-15)
    print(h,x,'q',q,'entropy',ent(unit(u))[0].min(),flush=True)
    return u,q
if __name__=='__main__':
    levels=[.0100001,.1000001,.2000001]
    result=[fit(h) for h in levels]
    np.savez('shaped.npz',u=np.stack([r[0] for r in result]),q=np.array([r[1] for r in result]),levels=levels)
