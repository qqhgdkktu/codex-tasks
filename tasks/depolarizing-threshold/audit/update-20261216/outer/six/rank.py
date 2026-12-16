from islands import *
from scipy.optimize import brentq
def root(g,A,u):
    fn=lambda q:min(blocks(g,A,h,u,q)[0] for h in span(A)[1])
    return brentq(fn,.115,.25,xtol=2.e-14)
def get(f,i):
 z=f['rows'][i];k=int(z[2]);return int(z[1]),z[3:3+k].astype(int).tolist(),f['u'][i,:1<<k]
if __name__=='__main__':
 f=np.load(sys.argv[1]+'.npz')
 z=f['rows']
 for k in (2,3):
  for floor in [1e-4,.01,.1,.2,.4]:
    J=np.flatnonzero((z[:,2]==k)&(z[:,10]>floor)&(z[:,11]>=3))
    if not len(J):continue
    i=J[np.argmin(z[J,8])]
    g,A,u=get(f,i);u=u*np.exp(-1j*np.angle(u[0]))
    print('best',k,floor,i,g,A,z[i,10],root(g,A,u),'h',int(z[i,9]),'u',np.round(u,5),flush=True)
