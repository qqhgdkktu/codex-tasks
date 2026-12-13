"""Portable check of the 2-power implication using the published elliptic sieve and Selmer basis.
Place beside divisors.py. Run after elliptic/verify.py and the genus-two certificate verification.
"""
from divisors import basis,primes,d,n,src,prod,xor,normalize
import json
from math import isqrt
M=38*prod(q for q,r in json.load(open(src/'elliptic/cert.json')))
def epi(p,r):
    assert p>5 and all(p%q for q in range(2,isqrt(p)+1))
    assert p not in primes and 1485%p and all(t%p for t in d)
    assert len({normalize(i,p)for i in range(6)})==6
    assert M%r==0 and len({u%p for u in (-2673,972,1100)})==3
    P=(0,53460%p)
    assert P[1]**2%p==(2673*972*1100)%p
    X=None
    for _ in range(r):
        if X is None:
            X=P
            continue
        x,y=X
        if not x:
            if (P[1]+y)%p==0:
                X=None
                continue
            lam=-4469256*pow(2*y,-1,p)%p
        else:lam=(y-P[1])*pow(x,-1,p)%p
        t=(lam*lam-x-601)%p
        X=t,(lam*(x-t)-y)%p
    assert X is None
    cols=[]
    for row in basis:
        assert all(t%p for t in row)
        cols.append(sum((pow(t,(p-1)//2,p)==p-1)<<j for j,t in enumerate(row)))
    chars=[xor(t for j,t in enumerate(cols)if k>>j&1)for k in range(128)]
    print('p',p,'r',r,'columns',cols)
    return chars

def main():
    allowed=set(range(128))
    for p,r in [(139,24),(149,78)]:
        chars=epi(p,r)
        local=set(chars[:32])
        allowed={j for j in allowed if chars[j]in local}
        print('span size',len(local),'remaining',len(allowed))
    assert allowed==set(range(32))
    print('only the known subspace is possible for a half of [Q-P0]')

def jacorder(p):
    chi=[-1]*p
    chi[0]=0
    for i in range(1,p):chi[i*i%p]=1
    a=[normalize(i,p) for i in range(6)]
    C1=2+sum(1+chi[prod(x-t for t in a)%p]for x in range(p))
    w=chi.index(-1)
    ns=[w*y*y%p for y in range(1,(p+1)//2)]
    total=0
    for x in range(p):
        a1,a2,a3,a4,a5,a6=((x-j)**2%p for j in a)
        total+=sum(chi[((a1-v)*(a2-v)*(a3-v)*(a4-v)*(a5-v)*(a6-v))%p]for v in ns)
    # Over F_{p^2} the character is the character of the norm over F_p.
    # For y=0 all p-6 nonzero values are squares. The rest occur in pairs.
    C2=p*p+2+2*total+p-6
    return (C1*C1+C2)//2-p

def check_rows(rows,level,counter):
    allowed=set(range(128))
    for p,r,N in rows:
        z=epi(p,r)
        assert N==counter(p)
        tors=set(z[:16])
        assert len(tors)==8 and z[16]not in tors
        B=(N&-N).bit_length()-1-3
        assert B>=level
        allowed={j for j in allowed if z[j]in tors}
        print('order',N,'B',B,'outside torsion',[i for i in (16,32,64) if z[i]not in tors],'remaining',len(allowed))
    assert allowed==set(range(16))
    print('all oriented candidates differ from P0 by a multiple of',2**level)


def low(F,p):
    # g=F^((p-1)/2). Use F g' = ((p-1)/2) F' g for 1 <= j < p.
    assert F[0]%p
    g=[pow(F[0],(p-1)//2,p)]
    for j in range(1,p):
        w=sum((a*((p+1)//2)-j)*F[a]*g[j-a]for a in range(1,min(6,j)+1))
        g.append(w*pow(j*F[0],-1,p)%p)
    return g[p-1],g[p-2]

def fast_order(p):
    chi=[-1]*p
    chi[0]=0
    for i in range(1,p):chi[i*i%p]=1
    a=[normalize(i,p) for i in range(6)]
    C1=p+2+sum(chi[prod(x-t for t in a)%p]for x in range(p))
    F=[1]
    for t in a:
        F=[(x-t*y)%p for x,y in zip([0]+F,F+[0])]
    u,v=low(F,p)
    w,z=low(F[::-1],p)
    assert C1%p==(1-u-w)%p
    C2mod=(1-u*u-w*w-2*v*z)%p
    residue=(C1*C1+C2mod)*pow(2,-1,p)%p
    # Weil: C2 lies within 4p of p²+1. Split 2-torsion gives 16 | N.
    a=(C1*C1+p*p+1-4*p)//2-p
    N=residue+p*((a-residue+p-1)//p)
    N+=p*((-N*pow(p,-1,16))%16)
    assert a<=N<=a+4*p and N%16==0
    return N

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    main()
    for p in (139,149,431,631,739):
        assert fast_order(p)==jacorder(p)
    check_rows([(4799,268,22937600),
                (111821,9328,12500303872),
                (172969,43326,29934682112)],12,fast_order)
