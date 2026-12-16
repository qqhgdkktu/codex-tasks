"""Stationary tangent rank from permutations of five binary slots.

Usage: python -B swap_rank.py <directory containing the endpoint checker>
Only root enclosures are read from the previous calculation.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='1'
import sys, random, itertools
from pathlib import Path
import numpy as np
from flint import arb_mat as Mat, arb as R
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from state import root
if not __debug__: raise RuntimeError("Enable assertions")
q,z,*w = root()
# Sparse computational-basis decomposition. Each triple of local indices
# determines (row, column, 3 inputs), so there are no repeated positions.
terms={}
for i,j in itertools.product(range(8),repeat=2):
    if (i^j).bit_count()%2==0: continue
    orbit = (i.bit_count(), j.bit_count(), (i&j).bit_count())
    terms.setdefault(orbit,[]).append((i,j))
assert len(terms)==10
L0=[]; wt=[]; idx=[]
for k,positions in enumerate(terms.values()):
    for i,j in positions:
        for inputs in itertools.product((1,2,4,7),repeat=3):
            loc=[sum(((x>>h)&1)<<(4-p) for p,x in enumerate((i,j^7,*inputs))) for h in range(3)]
            L0.append(loc)
            wt.append((-1)**(3-j.bit_count()))
            idx.append(4*k+inputs.count(7))
assert len(set(map(tuple,L0)))==len(L0)==2048
a,b,c=np.array(L0).T
wt=np.array(wt); idx=np.array(idx)
pair=40*idx[:,None]+idx[None,:]
sign=wt[:,None]*wt[None,:]
# A sum of permutation matrices lies in the commutant. Symmetrize explicitly.
perms=list(itertools.permutations(range(5)))
rng=random.Random(16122026)
def test():
    L=np.zeros((32,32),dtype=np.int64)
    for perm in perms:
        r=rng.randint(-3,3)
        for i in range(32):
            j=sum(((i>>pos)&1)<<col for col,pos in enumerate(perm))
            L[i,j]+=r
    L+=L.T.copy()
    # Coefficient of z^d w_i z^e w_j in the pairing on the three active sites.
    m=int(np.max(abs(L)))
    assert m**3*len(a)**2<2**53
    D=sign.copy()
    for pos in (a,b,c): D*=L[pos[:,None],pos[None,:]]
    H=np.bincount(pair.ravel(),weights=D.ravel(),minlength=1600).astype(np.int64).reshape(40,40)
    assert np.array_equal(H,H.T)
    v=Mat([[w0*z**d] for w0 in w for d in range(4)])
    r=Mat(H.tolist())*v
    ds=[sum(z**d*r[4*k+d,0] for d in range(4)) for k in range(10)]
    dz=sum(w[k]*d*z**(d-1)*r[4*k+d,0] for k in range(10) for d in range(1,4))
    # The spectator is (|01> - |10>)|000>, changed to the plus sign by Z.
    val=int(L[8,8]-2*L[8,16]+L[16,16])
    deriv=int(L[8,8]-L[16,16])
    return [val*u for u in ds]+[deriv*u for u in ds]+[val*dz]
rows=[test() for _ in range(21)]
det=Mat(rows).det()
print('interval determinant',det.str(24))
assert abs(det)>0
broken=[r[:10]+r[:10]+[r[-1]] for r in rows]
assert Mat(broken).det().contains(0)
print('PASS: 21 independent tangents, replacing Z by I destroys full rank')
