import os,json,sys
from itertools import combinations
from functools import reduce
from operator import xor
from sage.all import ZZ,QQ,Qp,RealIntervalField
T=os.environ['T']
def read(p):return json.load(open(p))
cert=read(T+'/unbounded/genus2/certificates/fast_cert.json')
tw=read(T+'/rank3457/quadratic/twistpt.json')
opt=read(T+'/higher3457/optimum.json')
S=cert['selmer']['support']+[317,353,433,887]
bas=[list(map(ZZ,t['coords'][:4])) for t in cert['selmer']['basis']]
k=[ZZ(t['d']) for t in tw]
def rp(x):
    v=int(x<0)
    x=abs(x)
    for i,p in enumerate(S):
        while x%p==0:
            x//=p;v ^= 2<<i
    assert x.is_square(),x
    return v
def rank(V):
    t={}
    for x in V:
        while x:
            m=x.bit_length()-1
            if m not in t:t[m]=x;break
            x^=t[m]
    return len(t)
def span(L):
    r={0}
    for x in L:r|={x^y for y in r}
    return r
def choose(L,m):return reduce(xor,(v for j,v in enumerate(L) if m>>j&1),0)
def delta(B,m):return [choose(c,m) for c in zip(*B)]
def prod(U,m):
    r=ZZ(1)
    for j,z in enumerate(U):
        if m>>j&1:r*=z
    return r
def hsym(x,y,p):
    if p==0:return x*y
    if p==2:return ((x&1)*(y&1) ^ (x>>2)*((y>>1)&1) ^ (y>>2)*((x>>1)&1))
    return ((x>>1)*(y&1) ^ (y>>1)*(x&1) ^ ((x>>1)*(y>>1)*(p%4==3)))
def cls(x,p):
    assert x
    if not p:return int(x<0)
    assert x.precision_relative()>9
    u=x.unit_part()
    if p==2:return 4*(int(x.valuation())%2)+[1,7,5,3].index(int(u.residue(3)))
    return 2*(int(x.valuation())%2)+int(pow(int(u.residue(1)),(p-1)//2,p)!=1)
def combine(A,k):
    L=[(QQ(1),QQ(0))]
    for a,b in A:
        L.extend([(x*a+k*y*b,x*b+a*y) for x,y in L])
    return L
A=[combine([list(map(QQ,v)) for v in x['alpha']],k[l]) for l,x in enumerate(tw)]
def preimage(a,b,k,p,F):
    # N is square precisely when the class is rational.  Use the identity
    # (a+b sqrt(k)+sqrt(N))^2 = (a+b sqrt(k)) * 2*(a+sqrt(N)).
    x=F(a*a-b*b*k); assert x and x.precision_relative()>20
    if not x.is_square():return set()
    y=x.sqrt()
    s=max([F(a)+y,F(a)-y],key=lambda z:z.precision_relative())
    c=cls(2*s,p)
    return {c,c^cls(F(k),p)}
def loc(p):
    F=Qp(p,150) if p else RealIntervalField(2000)
    B=[[cls(F(x),p) for x in v] for v in bas]
    target=delta(B,112)
    dim=1 if not p else 3 if p==2 else 2
    T0=set(range(1<<dim))
    V={}
    for l,a in enumerate(A):
        if cls(F(k[l]),p)==0:
            r=F(k[l]).sqrt()
            H=[[cls(F(x)+y*z,p) for x,y in a] for z in [r,-r]]
        else:
            H0=[preimage(x,y,k[l],p,F) for x,y in a]
            H=None
        for m in range(128):
            v=delta(B,m)
            if H:
                U=[span([h[1<<j]^v[j] for j in range(4)]) for h in H]
                V[l,m]=U[0]&U[1]
            else:V[l,m]={j^choose(v,t) for t,X in enumerate(H0) for j in X}
    H=set.intersection(*(V[tuple(t)] for t in opt["chosen"]))
    assert all(not hsym(x,y,p) for x in H for y in target),(p,H,target)
    rows=[]
    for x in sorted(T0):
        if any(hsym(x,y,p) for y in target):
            bit=sum(1<<j for j,t in enumerate(opt['fields']) if x not in V[tuple(t)])
            rows.append([p,x,bit])
    return rows,V,B
BASE=(107,137,223,283,967,4051,1056169)
SHIFT=(13,283,383,1777,4051,106207,4919737)
def main():
    assert k[0].gcd(k[1])==1
    B=[[rp(x) for x in r] for r in bas]
    # d and e have independent fresh prime support outside S.
    for l,x in enumerate(k):
        assert x.is_squarefree() and any(p not in S for p in x.prime_divisors())
        print('outside S',l,[p for p in x.prime_divisors() if p not in S])
        for i,col in enumerate(zip(*bas)):
            a,b=A[l][1<<i]
            assert ((a*a-x*b*b)/prod(col,64+l)).is_square()
        assert rank(delta(B,64+l))==4
        X=[m for t,m in opt['chosen'] if t==l]
        X += [m^(64+l) for m in X]
        num=0
        for i,j,z in combinations(X,3):
            assert rank(delta(B,i^j)+delta(B,i^z))==8
            num+=1
        print('triples',X,num)
    assert rank(delta(B,47^50)+delta(B,34^37))==8
    print('cross 47,50,34,37 passed')
    rows=[];obs=[{},{}]
    for p in [0]+S:
        R,V,B=loc(p);rows+=R
        for l,G in enumerate([BASE,SHIFT]):
            if p in G:
                assert all(1 in V[i,m^(l*32)^s] for i in [0,1] for m in range(32) for s in [0,64])
                obs[l][p]=[sum((int(z)>>1)<<j for j,z in enumerate(c)) for c in zip(*B)]
    assert rows==opt['rows'],[(r,p) for r,p in zip(rows,opt['rows']) if r!=p][:3]
    assert len(rows)==182 and len(set(u[2] for u in rows))==106
    print('local coverage',len(rows),'distinct',len(set(u[2] for u in rows)))
    for l,O in enumerate(obs):
        r=[x for y in O.values() for x in y if x]
        print('masks',l, O, rank(r),[m for m in range(128) if all((t&m).bit_count()%2==0 for t in r)])
if __name__=='__main__':main()
