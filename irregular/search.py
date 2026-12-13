"""Replay finite regular, elliptic and half-point searches over six-set seeds.

Run with a Python interpreter providing gmpy2. Both signs are retained.
The source bank is authenticated separately before any candidates are computed.
"""
from pathlib import Path
import sys,json,time
from collections import Counter,defaultdict
from itertools import combinations as choose,product
from math import prod
from gmpy2 import mpq as Q,is_square,isqrt

def require(test,tag):
    if not test: raise ArithmeticError(tag)

def root(z):
    if z<0 or not is_square(z.numerator) or not is_square(z.denominator):return None
    return Q(isqrt(z.numerator),isqrt(z.denominator))

def qr(z):
    return z>=0 and is_square(z.numerator) and is_square(z.denominator)

def canonical(xs):
    a=tuple(sorted(xs))
    return min(a,tuple(-u for u in reversed(a)))

def enc(xs):return ' '.join(map(str,xs))

def reg4(q):
    return 2*sum(x*x for x in q)-sum(q)**2-4*prod(q)-4

def reg5(q):
    return (sum(q)-prod(q))**2-4*(1+sum(prod(t)for j in (2,4)for t in choose(q,j)))

def roots2(a,b,c):
    if not a:
        require(b or c,'zero polynomial')
        return (-c/b,) if b else ()
    d=root(b*b-4*a*c)
    if d is None:return ()
    return ((-b+d)/(2*a),(-b-d)/(2*a)) if d else (-b/(2*a),)

def regular(t):
    for a,b in choose(t,2):
        v=2*root(1+a*b)
        yield 'r3',a+b+v
        yield 'r3',a+b-v
    for a,b,c in choose(t,3):
        v=2*root((1+a*b)*(1+a*c)*(1+b*c))
        u=a+b+c+2*a*b*c
        yield 'r4',u+v
        yield 'r4',u-v
    for q in choose(t,4):
        s,p=sum(q),prod(q)
        for z in roots2((1-p)**2,-2*(1+p)*s-4*sum(prod(v) for v in choose(q,3)),reg4(q)):
            yield 'r5',z

def signed(P,k):
    return P if k==1 or P is None else (P[0],-P[1])

class Cubic:
    """Y^2=(X+bc)(X+ac)(X+ab), coordinates X=abc*t."""
    def __init__(self,a,b,c):
        self.xyz=(a,b,c)
        self.m=a*b*c
        self.e=(b*c,a*c,a*b)
        self.A=sum(self.e)
        self.B=(a+b+c)*self.m
        self.P=(Q(0),self.m)
        self.S=(Q(1),root(prod(1+e for e in self.e)))
        if self.S[1] is None:self.S=None

    def point(self,z):
        x=self.m*z
        y=root(prod(x+e for e in self.e))
        require(y is not None, 'point off cubic')
        return (x,y)

    def add(self,P,R):
        if P is None:return R
        if R is None:return P
        x,y=P; u,v=R
        if x!=u:
            d=(y-v)/(x-u)
        elif y+v==0:
            return None
        else:
            require(y==v,'not a point')
            d=(3*x*x+2*self.A*x+self.B)/(2*y)
        z=d*d-self.A-x-u
        return (z,d*(x-z)-y)

    def halfx(self,P):
        if P is None:
            yield from (-e for e in self.e)
            return
        x,y=P
        rr=[root(x+e) for e in self.e]
        if None in rr:return
        a,b,c=rr
        for sign,t in product((1,-1),repeat=2):
            yield x+sign*a*b+t*a*c+sign*t*b*c

    def t(self,P):
        return P[0]/self.m if P is not None else None

def cubic(t,methods):
    for triple in choose(t,3):
        E=Cubic(*triple)
        Y=[E.point(y) for y in t if y not in triple]
        if 'four' in methods:
            for u,v in choose(Y,2):
                for i in [1,-1]:
                    p=E.add(E.P,signed(u,i))
                    for j in [1,-1]:
                        yield 'four',E.t(E.add(p,signed(v,j)))
        if 'sum' in methods or 'half' in methods:
            d,e,f=Y
            for i,j in product((1,-1),repeat=2):
                p=E.add(E.add(d,signed(e,i)),signed(f,j))
                if 'sum' in methods:yield 'sum',E.t(p)
                if 'half' in methods:
                    for k in [1,-1]:
                        q=E.add(p,signed(E.P,k))
                        for h in E.halfx(q):
                            yield 'half',h/E.m
        if 'quartic' in methods:
            for i,d in enumerate(t):
                if d in triple:continue
                if d!=max(triple+(d,)):continue
                other=[x for x in t if x not in triple+(d,)]
                F=Cubic(*(a-d for a in triple))
                u,v=(F.point(t0/(1+d*t0)) if d*t0!=-1 else None for t0 in other)
                for j,k in product((1,-1),repeat=2):
                    q=F.add(F.add(F.P,signed(u,j)),signed(v,k))
                    if q is None:
                        yield 'quartic',-1/d
                    else:
                        x=F.t(q)
                        yield 'quartic',x/(1-d*x) if 1!=d*x else None

def scan(t,methods):
    if 'regular' in methods:yield from regular(t)
    if any(v in methods for v in ['four','sum','half','quartic']):yield from cubic(t,methods)

def run(seeds,methods,progress=False):
    counts=defaultdict(Counter)
    totals=Counter()
    near=defaultdict(dict)
    perfect={}
    recovered=Counter()
    for pos,t in enumerate(seeds):
        routes=defaultdict(set)
        for name,z in scan(t,methods):
            totals[name]+=1
            if z and z not in t:routes[z].add(name)
        seen=set()
        for z,names in routes.items():
            n=sum(qr(1+z*x)for x in t)
            if n==6:
                q=enc(canonical(t+(z,)))
                perfect[q]=[enc(t),str(z)]
                print('CHECK',q,flush=True)
            if n==5:
                q=enc(canonical(t+(z,)))
                for name in sorted(names):
                    near[name].setdefault(q,[enc(t),str(z)])
                    seen.add(name)
            counts['any'][n]+=1
            for name in names:counts[name][n]+=1
        for name in seen:recovered[name]+=1
        if progress and (pos+1)%500==0:print(pos+1,len(near),len(perfect),flush=True)
    return dict(counts=counts,totals=totals,near=near,perfect=perfect,seeds=len(seeds),productive=recovered)

def read(path):
    out=[]
    for s in Path(path).read_text().splitlines():
        t=tuple(map(Q,s.split()))
        require(len(t)==6==len(set(t)) and 0 not in t and all(qr(1+x*y) for x,y in choose(t,2)),s)
        out.append(t)
    return out

if __name__=='__main__':
    seeds=read(sys.argv[1])
    if len(sys.argv)>4:seeds=seeds[:int(sys.argv[4])]
    for k in sys.argv[2].split(','):
        t0=time.process_time()
        out=run(seeds,k.split('+'),True)
        print(k,out['totals'],out['counts'],{k:len(v)for k,v in out['near'].items()},out['productive'],len(out['perfect']),round(time.process_time()-t0,3),'CPU seconds',flush=True)
        Path(sys.argv[3]+'/'+k+'.json').write_text(json.dumps(out,sort_keys=True,indent=1)+'\n')
