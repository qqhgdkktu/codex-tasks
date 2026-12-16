"""Numerical bridge from archived state 207 to the small three-mode ansatz."""
from frontier import *
from chiral import ray
if not __debug__:raise SystemExit('enable assertions')
U=np.load('islands.npz',allow_pickle=False)['u']
x,q=walk(U[207],.2)
H=ent(x)[0]
k=int(np.argmin(H[:10]))
s=np.linalg.svd(x[perms[k]],compute_uv=False)
print('threshold and entropy',q,H.min(),'weakest triple',parts[k],'Schmidt values',s)
A=ray(.1250172,.26789711,.38782525,-.05632668)
print('Schmidt values in interpolated family',np.linalg.svd(A.reshape(8,8),compute_uv=False))
print('threshold and entropy in family',root(A),ent(A)[0].min())
print('distance between sorted descriptors',np.linalg.norm(signatures(A)-signatures(x)))
