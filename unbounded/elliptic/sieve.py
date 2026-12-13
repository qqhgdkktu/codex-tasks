"""One-dimensional Mordell-Weil sieve. This file only uses Python integers."""
from fractions import Fraction as Q
from math import gcd,isqrt,lcm,prod
import sys,json,time
v=tuple(map(Q,('-181808800736923360/103234096766200689 -55/36 -27/20 '
 '1472041960599823717/3004892616524890580 5/9 '
 '16496323485300585792/29072855521122340205').split()))
a,b,c=v[1],v[2],v[4]
k=a*b*c
A=a*b+b*c+a*c
B=k*(a+b+c)
D=(a*b,b*c,c*a)
def mod(q,p):return q.numerator*pow(q.denominator,-1,p)%p
def curve(p):
    u=mod(A,p);b1=mod(B,p)
    P=(0,mod(k,p));S=(1,mod(Q(49,144),p))
    coeff=[mod(t/k,p) for t in v]
    if len(set(mod(t,p) for t in D))<3 or P[1]==0:raise ValueError
    def add(P,Q):
        if P is None:return Q
        if Q is None:return P
        x,y=P;w,z=Q
        if x==w:
            if not (y+z)%p:return None
            m=(3*x*x+2*u*x+b1)*pow(2*y,-1,p)%p
        else:m=(y-z)*pow(x-w,-1,p)%p
        r=(m*m-u-x-w)%p
        return r,(m*(x-r)-y)%p
    def mul(n,R):
        T=None
        while n:
            if n&1:T=add(T,R)
            n>>=1
            if n:R=add(R,R)
        return T
    def good(R):
        if R is None:
            return all(pow(t,(p-1)//2,p)!=p-1 for t in coeff)
        return all(pow(1+t*R[0],(p-1)//2,p)!=p-1 for t in coeff[::3]+coeff[5:])
    return P,S,add,mul,good

def order(p):
    P,_,add,_,_=curve(p)
    h=isqrt(p)+2
    table={}
    X=None
    for i in range(h):
        if i and X is None:return i
        table[X]=i
        X=add(X,P)
    Y=X
    for j in range(1,h+1):
        if Y in table:return j*h-table[Y]
        Y=add(Y,X)
    raise ArithmeticError(p)

def primes(B):
    good=[True]*(B+1)
    for i in range(2,B+1):
        if good[i]:
            yield i
            for j in range(i*i,B+1,i):good[j]=False

def order_table(B):
    with open('orders.txt','w') as f:
        for p in primes(B):
            if p<=5:continue
            try:r=order(p)
            except ValueError:continue
            print(p,r,file=f)

def seed():
    p=239
    P,S,add,mul,good=curve(p)
    assert mul(38,P) is None and mul(3,S) is None
    valid=[(i,j)for i in range(1,38,2)for j in range(3) if good(add(mul(i,P),mul(j,S)))]
    print('seed',valid,flush=True)
    assert valid==[(1,0),(37,0)]

def stage(M,q,choices):
    left=list(range(1,q));cert=[]
    for p,r in choices:
        P,_,add,mul,good=curve(p)
        assert mul(r,P) is None and (M*q)%r==0
        X=mul(M%r,P)
        if len(left)>q//10:
            test=set(left)
            R=P
            keep=[]
            for j in range(1,q):
                R=add(R,X)
                if j in test and good(R):keep.append(j)
        else:
            keep=[j for j in left if good(mul((1+j*(M%r))%r,P))]
        if len(keep)!=len(left):cert.append([p,r])
        left=keep
        if not left:break
    return left,cert

def solve(B,cap):
    raw=[tuple(map(int,s.split()))for s in open('orders.txt')]
    raw=[(p,r)for p,r in raw if p<=B]
    seed()
    M=38;done=[];start=time.monotonic()
    pool=set(primes(cap))
    while True:
        candidates={}
        for p,r in raw:
            q=r//gcd(r,M)
            if q in pool:candidates.setdefault(q,[]).append((p,r))
        hit=False
        for q in sorted(candidates):
            choices=candidates[q]
            if len(choices)<=1 and q>9:continue
            left,cert=stage(M,q,choices)
            if not left:
                M*=q;done.append([q,cert]);hit=True
                if len(done)<15 or len(done)%25==0:print('step',len(done),q,'digits',len(str(M)),round(time.monotonic()-start,1),flush=True)
                break
        if not hit:break
    print('M',M,'digits',len(str(M)),'steps',len(done),'primes',sum(len(r) for q,r in done),flush=True)
    print('factors',*[q for q,cs in done],flush=True)
    with open('cert.json','w') as f:json.dump(done,f)

if __name__=='__main__':
    if sys.argv[1]=='table':order_table(int(sys.argv[2]))
    else:solve(int(sys.argv[2]),int(sys.argv[3]))
