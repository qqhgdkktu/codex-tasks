"""Odd local obstruction to using the natural degree-32 fields for corestriction.
Python >=3.10, no dependencies. Invoke with path to the septuple task root.
"""
import json
from itertools import product
from math import isqrt,prod
from fractions import Fraction as Q
from pathlib import Path
import sys
if not __debug__: raise SystemExit("Assertions required.")
BASE=(107,137,223,283,967,4051,1056169)
SHIFT=(13,283,383,1777,4051,106207,4919737)
def v(n,p):
    assert n
    t=0
    while n%p==0:n//=p;t+=1
    return t,n
def cls(n,p):
    # bit 1 is valuation parity, bit 0 is the nonsquare unit bit.
    x=Q(n)
    t,y=v(x.numerator*x.denominator,p)
    return 2*(t%2)+int(pow(y,(p-1)//2,p)!=1)
def embedding(a,b,k,t,p):
    # Evaluate a+b sqrt(k).  val(norm) is an upper bound after clearing denominators.
    A=a.numerator*b.denominator; B=b.numerator*a.denominator; D=a.denominator*b.denominator
    h,_=v(A*A-k*B*B,p)
    u=p
    for _ in range(h):
        t-=((t*t-k)//u)*pow(2*t,-1,p)*u
        u*=p
        t%=u
    assert (t*t-k)%u==0
    assert (A+B*t)%u!=0
    return cls(Q(A+B*t,D),p)
def combine(v,m):
    r=0
    for j,x in enumerate(v):
        if m>>j&1:r^=x
    return r
def run(root):
    data=json.loads((root/'unbounded/genus2/certificates/fast_cert.json').read_text())
    points=json.loads((root/'rank3457/quadratic/twistpt.json').read_text())
    basis=[[Q(x) for x in t['coords'][:4]] for t in data['selmer']['basis']]
    assert len(basis)==7
    for shift,primes in [(0,BASE),(32,SHIFT)]:
        rows=[]
        for p in primes:
            assert p>2 and all(p%q for q in range(2,isqrt(p)+1))
            table=[[cls(a,p) for a in v] for v in basis]
            for pt in points:
                k=int(pt['d'])
                assert k%p
                if pow(k,(p-1)//2,p)==p-1:
                    # An inert quadratic subfield already forces even residue degree.
                    continue
                t=next(i for i in range(1,p) if (i*i-k)%p==0)
                for rootp in [t,-t]:
                    A=[embedding(Q(a),Q(b),k,rootp,p) for a,b in pt['alpha']]
                    for m in range(32):
                        for e in [0,64]:
                            V=[a^combine(col,m^shift^e) for a,col in zip(A,zip(*table))]
                            # The unramified quadratic extension is present.
                            assert 1 in [combine(V,j) for j in range(16)],(p,k,rootp,m,e)
            masks=[sum((x//2)<<i for i,x in enumerate(col)) for col in zip(*table)]
            rows.extend(masks)
            print("shift",shift,"p",p,"valuation masks",masks)
        kernel=[m for m in range(128) if all((t&m).bit_count()%2==0 for t in rows)]
        print("kernel",kernel)
        assert kernel==([0] if not shift else [0,112])
if __name__=="__main__":run(Path(sys.argv[1]))
