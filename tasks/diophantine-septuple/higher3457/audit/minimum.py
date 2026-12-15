"""Minimum cardinality lower bound for a simultaneous norm representation of delta_112.
Use Python >=3.10, passing the septuple task root. Only original certificates are read.
"""
from fractions import Fraction
from itertools import combinations
from math import prod, isqrt
from pathlib import Path
import json
import sys
if not __debug__:
    raise SystemExit("Assertions required")
P=(6469,133271,223,67993,1680421,1619,47,13859)
def unit(z,p):
    assert z
    v=0
    while z%p==0:
        v+=1
        z//=p
    return v,z%p
def bit(z,p):
    v,u=unit(z,p)
    return 2*(v%2)+int(pow(u,(p-1)//2,p)!=1)
def embedding(a,b,k,t,p):
    A=a.numerator*b.denominator
    B=b.numerator*a.denominator
    D=a.denominator*b.denominator
    v,_=unit(A*A-k*B*B,p)
    mod=p
    while mod<=p**v:
        mod*=mod
        t=(t-(t*t-k)*pow(2*t,-1,mod))%mod
    assert (t*t-k)%mod==0 and (A+B*t)%mod
    return bit((A+B*t)*D,p)
def run(T):
    basis=json.loads((T/'unbounded/genus2/certificates/fast_cert.json').read_text())['selmer']['basis']
    assert [r['label'] for r in basis]==['T1','T2','T3','T4','D0','eps_1','eps_2']
    tw=json.loads((T/'rank3457/quadratic/twistpt.json').read_text())
    rows=[]
    for p in P:
        assert all(p%q for q in range(2,isqrt(p)+1))
        def delta(m):
            return [bit(prod(int(b['coords'][i]) for j,b in enumerate(basis) if m>>j&1),p) for i in range(4)]
        assert any(z>=2 for z in delta(112))
        bits=0
        for l,obj in enumerate(tw):
            k=int(obj['d'])
            assert k%p
            if pow(k,(p-1)//2,p)!=1:continue
            u=next(x for x in range(1,p) if (x*x-k)%p==0)
            for t in (u,-u):
                A=[embedding(Fraction(a),Fraction(b),k,t,p) for a,b in obj['alpha']]
                for m in range(32,64):
                    # An odd residue degree requires the nontrivial unit class
                    # to be absent in the generated subspace of Q_p*/squares.
                    span={0}
                    for a,b in zip(A,delta(m)):
                        span|={x^a^b for x in span}
                    if 1 not in span:bits|=1<<(32*l+m-32)
        rows.append(bits)
        print(p,format(bits,'016x'))
    assert all(0<u<2**32 for u in rows[:3])
    assert all(u and u%(2**32)==0 for u in rows[3:])
    assert all(not rows[i]&rows[j] for i,j in combinations(range(8),2) if i<5)
    assert not rows[5]&rows[6]&rows[7]
    print('At least three fields for chart 0 and four fields for chart 1.')
if __name__=='__main__':run(Path(sys.argv[1]))
