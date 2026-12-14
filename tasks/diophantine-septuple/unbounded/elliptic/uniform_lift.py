"""Grow a rank-one index modulus uniformly in the source orbit index."""
from sieve import *
from functools import lru_cache
from math import gcd,lcm
from collections import defaultdict
orders=[tuple(map(int,s.split()))for s in open('orders.txt')]
@lru_cache(maxsize=60)
def table(p,r):
    P,S,add,mul,gg=curve(p)
    assert mul(r,P) is None
    npts=[];x=None
    Sp=(S[0],p-S[1])
    for n in range(r):
        npts.append(tuple(T[0] if T else None for T in (x,add(x,S),add(x,Sp))))
        x=add(x,P)
    sq={x*x%p for x in range(p)}
    k2=mod(k*k,p)
    def good(A,B):
        if A is None:return B is None or B in sq
        if B is None:return A in sq
        return (k2+A*B)%p in sq
    return npts,good

def lift(M,q,choices,Lcap):
    # m=1+M*t, t=1..q-1, all odd n.
    u={i:2 for i in range(1,q)}
    L=2;used=[]
    for p,r in choices:
        N=lcm(L,r)
        if N>Lcap:continue
        npts,good=table(p,r)
        rep=((1<<N)-1)//((1<<L)-1)
        rep2=((1<<N)-1)//((1<<r)-1)
        new={}
        changed=False
        for t,old in u.items():
            B=npts[(1+M*t)%r][0]
            cand=sum(1<<j for j in range(r) if all(good(A,B) for A in npts[j]))
            mask=old*rep & (cand*rep2)
            if mask!=old*rep:changed=True
            if mask:new[t]=mask
        if changed:
            u=new;L=N;used.append([p,r])
        if not u:break
    return u,used,L
def run0():
    M=4
    for p,r in orders:
        if r!=4:continue
        points,g=table(p,r)
        valid={(n,m,j)for n in (1,3)for m in(1,3) for j in range(3) if all(g(X,points[m][j]) for X in points[n])}
        print(p,valid)
    qs=list(primes(int(sys.argv[1])))
    failed=set()
    data=[];usedp=set()
    while True:
        success=False
        for q in qs:
            choices=sorted([(p,r)for p,r in orders if (q*M)%r==0 and M%r and r<=3000],key=lambda t:(t[1],t[0]))
            tag=(q,M%lcm(*(r for _,r in choices)),tuple(choices))
            if len(choices)<2 or tag in failed:continue
            u,used,L=lift(M,q,choices,1000000)
            if u:failed.add(tag)
            if not u:
                M*=q;data.append([q,used]);success=True
                with open('uniform.json','w') as f:json.dump(data,f)
                print('step',len(data),'M',M,'q',q,'checks',len(used),'L',L,flush=True)
                break
        if not success:break
    print('M',M,'primes',sum(len(t) for q,t in data))
    with open('uniform.json','w') as f:json.dump(data,f)
if __name__=='__main__':run0()
