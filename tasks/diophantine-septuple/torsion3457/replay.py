"""Independent Python replay in Dujella's coordinates. No C++ output is trusted.
Run 'python3 replay.py 1 2 3'. gmpy2 is optional. No external data or network.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
import csv
import sys
try:
    from gmpy2 import legendre
except ImportError:
    def legendre(x,p):
        y = pow(x,(p-1)//2,p)
        return -1 if y == p-1 else y

if not __debug__:
    raise RuntimeError("Enable assertions")

here = Path(__file__).resolve().parent
with (here/"S3457.csv").open(newline="") as stream:
    row, = csv.reader(stream)
T = tuple(map(Q,row[1].split()))
a,b,c = T[1],T[2],T[4]
d = T[0],T[3],T[5]
k = a*b*c
A,B = a*b+b*c+c*a,k*(a+b+c)
assert k == Q(55,48) and k*1296 == 1485
assert (1296*A,1296**2*B,1296**3*k*k)==(601,-4469256,2857971600)
seed = [(13,6),(17,4),(19,12),(23,12),(73,12),(103,4),(199,3),(211,12),(337,6)]


def local(p,r):
    assert 13 <= p <= 2000000 and all(p%q for q in range(2,isqrt(p)+1))
    def red(v):
        return v.numerator*pow(v.denominator,-1,p)%p
    AA,BB = red(A),red(B)
    P = (0,red(k))
    S = (1,red(Q(49,144)))
    assert len({red(a*b),red(a*c),red(b*c)})==3
    for x,y in (P,S):
        assert (y*y-(x+red(a*b))*(x+red(a*c))*(x+red(b*c)))%p==0
    def add(u,v):
        if u is None:return v
        if v is None:return u
        x,y=u
        z,w=v
        if x!=z:
            slope=(w-y)*pow(z-x,-1,p)%p
        elif (w+y)%p==0:
            return None
        else:
            slope=(3*x*x+2*AA*x+BB)*pow(2*y,-1,p)%p
        f=(slope*slope-AA-x-z)%p
        return f,(slope*(x-f)-y)%p
    def mul(n,u):
        t=None
        for bit in bin(n)[2:]:
            t=add(t,t)
            if bit=="1":t=add(t,u)
        return t
    assert 0<r<=4000000 and mul(r,P) is None and mul(3,S) is None
    # In the normalized model the square test is 1+(d_i/k) Z.
    coeff=tuple(red(t/k) if t.denominator%p else None for t in d)
    for j in range(3):
        q=add(mul(5,P),mul(j,S))
        assert coeff[j]==(None if q is None else q[0]*pow(red(k*k),-1,p)%p)
    def keep(q,choices):
        z=q[0] if q is not None else None
        def ok(b):
            if z is None: return b is None or legendre(b,p)!=-1
            if b is None: return legendre(z,p)!=-1
            return legendre(1+b*z,p)!=-1
        return tuple(j for j in choices if ok(coeff[j]))
    return P,S,add,mul,keep


def check_seed():
    retained={(m,j):(0,1,2) for m in range(1,12,2) for j in range(3)}
    for p,r in seed:
        P,S,add,mul,keep=local(p,r)
        assert 12%r==0
        for m,j in list(retained):
            z=keep(add(mul(m,P),mul(j,S)),retained[m,j])
            if z:retained[m,j]=z
            else:del retained[m,j]
    assert retained=={(1,0):(0,1,2),(11,0):(0,1,2),
                      (5,0):(1,2),(5,1):(0,2),(5,2):(0,1),
                      (7,0):(1,2),(7,1):(0,1),(7,2):(0,2)}
    return {i:J for i,J in retained.items() if i[0]<6}


def rows(h):
    lines=(here/f"lift{h}.txt").read_text().splitlines()
    assert h in (1,2,3) and list(map(int,lines[0].split()))==[h,len(lines)-1]
    for line in lines[1:]:
        q,n,*v=map(int,line.split())
        assert q>=2 and len(v)==2*n and n>=1
        yield q,list(zip(v[::2],v[1::2]))


def size(h,M):
    exponent=(5189,5281,10446)[h-1]
    assert 10**(2594,2640,5223)[h-1] <= M < 10**(2595,2641,5224)[h-1]
    assert 10**3<2**10 and 6*(M-5)**2>42+20*10**exponent
    return exponent


def replay(h):
    M=12
    start=check_seed()
    checks=steps=0
    for q,tests in rows(h):
        possible={i:{mj:J for mj,J in start.items() if len(J)>=h} for i in range(1,q)}
        for p,r in tests:
            assert r>0 and (q*M)%r==0
            P,S,add,mul,keep=local(p,r)
            first={mj:add(mul(mj[0],P),mul(mj[1],S)) for mj in start}
            step=mul(M%r,P)
            last=0
            delta=None
            for i in tuple(possible):
                delta=add(delta,step if i-last==1 else mul(i-last,step))
                last=i
                live=possible[i]
                for mj in tuple(live):
                    z=keep(add(first[mj],delta),live[mj])
                    if len(z)<h:del live[mj]
                    else:live[mj]=z
                if not live:del possible[i]
            checks+=1
        assert not possible, (h,q,steps,len(possible))
        M*=q
        steps+=1
        if steps%250==0:print("verified",h,steps,flush=True)
    print("h",h,"steps",steps,"tests",checks,"exponent",size(h,M),flush=True)
    return M


if __name__=="__main__":
    for h in (list(map(int,sys.argv[1:])) or [1,2,3]):
        replay(h)
