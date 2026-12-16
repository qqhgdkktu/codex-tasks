from islands import *
from scipy.optimize import brentq
def root(u):
 return brentq(lambda q:exact(unit(u),1-4*q/3)[0],.17,.23,xtol=1.e-14)
def read():
 f=np.load('islands.npz');x=f['u'];z=f['rows'];print(len(z))
 for e in [0.,.01,.1,.2,.4,.45,.48,.49999,.499999999999]:
  ids=np.flatnonzero(z[:,4]>=e)
  if len(ids):
   i=ids[np.argmin(z[ids,3])]
   print(e,i, np.round(z[i,[3,4,11]],12),root(x[i]),np.round(np.sort(f["h"][i])[:8],5))
if __name__=='__main__':read()
