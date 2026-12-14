"""Remaining ratios. Run under Sage. Results are minimal certificates for replay."""
from sage.all import pari,QQ
from twists import *
from progressions import test

def ellrank(e):
    A,B,C=map(QQ,e)
    a=[0,-A-B-C,0,A*B+A*C+B*C,-A*B*C]
    E=pari.ellinit(a).ellminimalmodel()[0]
    interval=E.ellrank(0)
    return int(interval[0]),int(interval[1])

def local_obstruction(q,D):
    for p in primes(500):
        if p==2 or q.numerator*q.denominator*D%p==0 or D%p in square_set(p):continue
        r=q.numerator*pow(q.denominator,-1,p)%p
        if not any(all(D*(1+a*pow(r,k,p))%p in square_set(p)for k in range(-5,6))
                   for a in square_set(p)):return p

def narrow(e,count):
    g=0
    for p in primes(131):
        if p==2 or any(x.denominator%p==0 for x in e):continue
        pts=[x.numerator*pow(x.denominator,-1,p)%p for x in e]
        if len(set(pts))!=3:continue
        a,b,c=pts
        sq=square_set(p)
        npts=1
        for t in range(p):
            x=(t-a)*(t-b)*(t-c)%p
            npts+=int(x==0)+2*int(x!=0 and x in sq)
        g=gcd(g,npts)
        if g<4*(1+2*count):return p

def handle(q,D):
    p=local_obstruction(q,D)
    if p:return ['local',p]
    for h in range(1,11):
        for i in [0,1]:
            if not test(q,i,h):continue
            e=(Q(0),-q**i,-q**(i+h))
            if ellrank(e)==(0,0):return ['pair-pari',i,h]
    for h in range(2,11):
        for j in range(1,h):
            for i in (0,1):
                count=sum((n-i)%2==0 for n in range(-5,6-h))
                if not count:continue
                e=tuple(-D*q**l for l in [i,i+j,i+h])
                p=narrow(e,count)
                if p and ellrank(e)==(0,0):return ['triple-pari',i,j,h,p]
    return None

if __name__=='__main__':
    pari.setrand(38081)
    pari.allocatemem(128*1024**2,silent=True)
    records=json.loads(Path(sys.argv[1]).read_text())
    out={}
    for s,R in records.items():
        for ds,r in R.items():
            if r:continue
            hit=handle(Q(s),int(ds))
            out.setdefault(s,{})[ds]=hit
            print(s,ds,hit,flush=True)
            Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+'\n')
