"""Verification in integer arithmetic for selected six-word supports on five qubits."""
import numpy as np
from flint import fmpz_mat
import sys
from itertools import product,combinations_with_replacement
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction
from classes import C
from pathlib import Path
gap=45
q=Fraction('0.22139222')
p,r=(q*2/3).as_integer_ratio()
def pd(A):
    assert np.array_equal(A,A.T)
    if len(A)==1:
        assert A[0,0]>0
        return
    F=fmpz_mat(A.tolist())
    X=np.asarray(A,float)
    U=np.linalg.inv(np.linalg.cholesky(X/np.max(np.diag(X))))
    Y=fmpz_mat([[round(float(u)*2**48) for u in row] for row in U])
    G=Y*F*Y.transpose()
    assert all(2*row[i]>sum(map(abs,row)) for i,row in enumerate(G.tolist()))
@lru_cache(None)
def t(a,b,i):
    v=1
    for bit in (1,2,4,8,16):
        if (a^b)&bit:v*=0 if (b^i)&bit else r-2*p
        else:v*=p if (b^i)&bit else r-p
    return v
def h(a,b,i,c,d,j):
    assert a^b^i==c^d^j
    return r**5*((a==c)*t(b,d,j)+(b==d)*t(c,a,j))-2*t(a,b,i)*t(c,d,j)
def blocks(states,active,sgn):
    groups=defaultdict(list)
    pairs=[(i,j) for i,j in combinations_with_replacement(states,2) if i in active or j in active]
    if not active:pairs=[(i,0) for i in states]
    for a,b in product(range(32),repeat=2):
        if a==b==0:continue
        for i,j in pairs:
            key=tuple(int(bool(a&m))-int(bool(b&m))+sgn*(int(bool(i&m))+int(bool(j&m))) for m in (1,2,4,8,16))
            groups[key].append((a,b,i,j))
    assert sum(map(len,groups.values()))==1023*len(pairs)
    yield from sorted(groups.values(),key=len)
def check(case,mutation=False,directory="sol"):
    states=C[case]
    data=np.load(Path(directory)/('c%i.npz'%case),allow_pickle=False)
    active=data['active'].tolist()
    assert len(set(active))==len(active) and set(active)<=set(states)
    P=data['P']
    assert P.dtype==np.int64 and P.ndim==1
    if mutation:P[0]=-abs(P[0])
    coef={};n=0;counts=[]
    for group in blocks(states,active,1):
        m=len(group);counts.append(m)
        A=P[n:n+m*m].reshape(m,m).astype(object)
        A=(A+A.T)//2
        pd(A-(1<<(50-gap))*np.eye(m,dtype=object))
        for x,row in zip(group,A.tolist()):
            for y,v in zip(group,row):coef[x,y]=int(v)
        n+=m*m
    assert n==len(coef)==len(P)
    other=[]
    for group in blocks(states,active,-1):
        other.append(len(group))
        def val(x,y):
            a,b,i,j=x;c,d,k,l=y
            v=coef.pop(((a,b,k,l),(c,d,i,j)))
            g=0 if active else h(a,b,k,c,d,i)
            for z in active:
                if z in (k,l) and z in (i,j):
                    g+=h(a,b,k+l-z,c,d,i+j-z)
            return (g<<50)-r**10*v
        pd(np.array([[val(x,y) for y in group] for x in group],object)-r**10*(1<<(50-gap))*np.eye(len(group),dtype=object))
    assert not coef
    print('PASS',case,states,active,'dimension',sum(counts),'blocks',len(counts),len(other),'max',max(counts+other),'entries',n,flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('No -O')
    indices=sorted(int(p.stem[1:]) for p in Path('sol').glob('c*.npz')) if len(sys.argv)==1 else list(map(int,sys.argv[1:]))
    for k in indices:
        check(k)
        try:check(k,True)
        except AssertionError:pass
        else:raise ArithmeticError('mutation accepted')
    print('All negative diagonal mutations rejected.',len(indices))
