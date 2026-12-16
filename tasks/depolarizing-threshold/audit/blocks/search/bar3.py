"""Numerical block extraction. Floating point proposals only."""
from model import *
def blocks(cfg,s):
 off=0
 for a in cfg:
    n=int(a[s])
    if not n:continue
    i,j,k=triangle(n)
    idx=np.zeros((n,n),int)
    idx[i,j]=idx[j,i]=np.arange(len(i))
    sl=slice(off,off+len(i)); off+=len(i)
    yield sl,idx,1/k[idx],i,j,k
def extract(x,b):
 sl,idx,v,i,j,k=b
 return x[sl][idx]*v
def contract(H,b):
 sl,idx,v,i,j,k=b
 return H[i,j]*k
