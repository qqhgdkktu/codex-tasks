"""Verify one index exclusion for all odd-index orbits on the S3457 curve.
Run after verify.py. Uses only Python's standard library and the integral model.
"""
from math import lcm
import json
from pathlib import Path
import sys
from verify import field

def projective(p,r):
    Pp,Sp,_,add,mul=field(p)
    assert r>0 and mul(r,Pp) is None and mul(3,Sp) is None
    def coords(Q):
        return (Q[0],1) if Q is not None else (1,0)
    # A finite X corresponds to X/1485. At a pole the leading unit of X
    # is a square. Thus 1485^2 v1 v2 + u1 u2 must be a square modulo p.
    squares={i*i%p for i in range(p)}
    def compatible(t,u):
        return (1485**2*t[1]*u[1]+t[0]*u[0])%p in squares
    def triple(i):
        T=mul(i,Pp)
        U=add(T,Sp)
        return tuple(map(coords,(T,U,add(U,Sp))))
    return [triple(i)for i in range(r)],compatible

def main(path):
    orbits,edge=projective(103,4)
    seed=[(n,m,j)for n in (1,3)for m in (1,3) for j in range(3)
          if all(edge(x,orbits[m][j]) for x in orbits[n])]
    assert seed==[(1,1,0),(1,3,0),(3,1,0),(3,3,0)]
    print('seed',seed)
    data=json.loads(path.read_text())
    M=4
    tests=0
    for q,conditions in data:
        assert q>=2
        # For each possible lift of m maintain possible n residues.
        L=2
        remainders={i:[1] for i in range(1,q)}
        for p,r in conditions:
            assert M*q%r==0
            orbits,edge=projective(p,r)
            next_L=lcm(L,r)
            next_left={}
            for j,allowed in remainders.items():
                target=orbits[(1+j*M)%r][0]
                survivors=[]
                for b in allowed:
                    for n in range(b,next_L,L):
                        x,y,z=orbits[n%r]
                        if edge(x,target) and edge(y,target) and edge(z,target):
                            survivors.append(n)
                if survivors:next_left[j]=survivors
            remainders=next_left
            L=next_L
            tests+=1
        assert not remainders
        M*=q
    print('steps',len(data),'checks',tests,'M',M)
    s=len(str((6*(M-1)**2-42)//20))-1
    assert 6*(M-1)**2>42+20*10**s
    print('every odd orbit index n with |n| >= 3 has abs(N) > 10^(10^'+str(s)+') for a nonzero extension')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled.')
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('uniform.json'))
