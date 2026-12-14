"""Independent finite-field and constraint implementation for the mod-8 sieve.

Use the 2-primary subgroup instead of building cosets of the whole group.
No calls to the primary sieve. The inputs shared with it are the rational
factor formulae, points, the elementary rank verification and its local maps.
"""
from factors import *
from descent import bound
from math import gcd

def select(file):
    records=json.loads(Path(file).read_text())
    for name,e,pts in curves():
        if name in '+-':continue
        row=records[name]
        r=bound(e)
        chosen=[]
        for pt in pts+[tuple(map(Q,t)) for t in reversed(row['witnesses'])]:
            if dimension(e,chosen+[pt])>dimension(e,chosen):chosen.append(pt)
        require(dimension(e,chosen)==r+2,'missing generator')
        s=[t for j,t in enumerate(core) if int(name)>>j&1]
        d=s[-1] if len(s)==4 else Q(0)
        yield name,e,pts[0],chosen,prod(x-d for x in s[:3]),d

def support(p,sqrt,ts,e,origin,points,c,d):
    def mod(q):
        return q.numerator*pow(q.denominator,p-2,p)%p
    a,b0,g=map(mod,e)
    h=a+b0+g
    def add(P,Q):
        if not P:return Q
        if not Q:return P
        x,y=P;u,v=Q
        if x==u and y!=v or x==u and y==0:return ()
        if x==u:
            slope=((x-a)*(x-b0)+(x-a)*(x-g)+(x-b0)*(x-g))*pow(2*y,-1,p)
        else:slope=(v-y)*pow(u-x,-1,p)
        z=(slope*slope+h-u-x)%p
        return z,((u-z)*slope-v)%p
    def multiplication(P,k):
        R=()
        for bit in bin(k)[2:]:
            R=add(R,R)
            if bit=='1':R=add(R,P)
        return R
    roots=[sqrt.get((x-a)*(x-b0)*(x-g)%p) for x in range(p)]
    n=1+sum(0 if y is None else 1+(y!=0) for y in roots)
    primary=n&-n
    odd=n//primary
    subgroup={()}
    for x,y in enumerate(roots):
        if y is None:continue
        P=multiplication((x,y),odd)
        if P in subgroup:continue
        C=P
        old=set(subgroup)
        while C not in old:
            subgroup.update(add(R,C) for R in old)
            C=add(C,P)
            require(len(subgroup)<=primary,'primary group')
        if len(subgroup)==primary:break
    require(len(subgroup)==primary,'primary order')
    kernel={multiplication(T,8) for T in subgroup}
    bucket={P:min(add(P,S) for S in kernel) for P in subgroup}
    def canonical(P):
        return min(bucket[P],bucket[(P[0],(-P[1])%p)] if P else ())
    def project(R):
        if R[0].denominator%p==0:return ()
        return multiplication((mod(R[0]),mod(R[1])),odd)
    # Use all 4 choices for every generator, including rational torsion.
    points4=[project(origin)]
    for R in points:
        G=multiplication(project(R),2)
        shift={t:tuple(add(t,multiplication(G,j)) for j in range(4)) for t in set(points4)}
        points4=[X for t in points4 for X in shift[t]]
    masks={}
    for i,T in enumerate(points4):
        k=canonical(T)
        masks[k]=masks.get(k,0)|(1<<i)
    result=[]
    c,d=mod(c),mod(d)
    for t in ts:
        if t==p:x=c*pow(d,-1,p)%p if d else p
        elif (1+t*d)%p==0:x=p
        else:x=c*t*pow(1+t*d,-1,p)%p
        if x==p:P=()
        else:
            require(roots[x] is not None,'nonpoint')
            P=multiplication((x,roots[x]),odd)
        result.append(masks.get(canonical(P),0))
    return result

def records(cap,ms):
    for p in primes(cap+1):
        if p==2 or any(x.numerator%p==0 or x.denominator%p==0 for x in values):continue
        f=[x.numerator*pow(x.denominator,-1,p)%p for x in core]
        if len(set(f))<5:continue
        roots={k*k%p:k for k in range(p)}
        ts=[(r-1)*pow(f[0],-1,p)%p for r in roots]
        ts=[t for t in ts if all((t*q+1)%p in roots for q in f)]
        if all((q*pow(f[-1],-1,p))%p in roots for q in f):ts.append(p)
        yield p,ts,[support(p,roots,ts,*m[1:]) for m in ms]

def constrain(tables,ms,split=None):
    domain=[(1<<(4**len(m[3])))-1 for m in ms]
    live={p:set(range(len(ts))) for p,ts,t in tables}
    if split:
        p0,c=split
        for p,ts,rows in tables:
            if p==p0:live[p]={ts.index(c)}
    while True:
        new=domain[:]
        for p,ts,rows in reversed(tables):
            indexes={k for k in live[p] if all(domain[j]&row[k] for j,row in enumerate(rows))}
            require(indexes,'inconsistent reduction')
            live[p]=indexes
            for j,row in enumerate(rows):
                mask=0
                for k in indexes:mask |= row[k]
                new[j]&=mask
        if new==domain:break
        domain=new
    return {p:{ts[i] for i in live[p]} for p,ts,rows in tables}

def verify(path,reference):
    transcript=json.loads(Path(reference).read_text())
    require(transcript['level']==8,'expected modulus eight')
    ms=list(select(path))
    require(len(ms)==15 and [m[0] for m in ms]==transcript['masks'],'models')
    tables=list(records(transcript['cap'],ms))
    require([p for p,_,_ in tables]==transcript['primes'],'prime set')
    initial=constrain(tables,ms)
    branches=transcript['branches']
    pivot,=set(t['pivot'] for t in branches)
    require(initial[pivot]=={0,b.numerator*pow(b.denominator,-1,pivot)%pivot},'not exhaustive')
    require([Q(t['z']) for t in branches]==[0,b] and len(initial[pivot])==2,'split')
    require(transcript['pivots']==[p for p,S in initial.items() if len(S)==2],'pivots')
    print(len(tables),'good primes, pivot',pivot,sorted(initial[pivot]))
    for branch in branches:
        z=Q(branch['z'])
        c=z.numerator*pow(z.denominator,-1,pivot)%pivot
        coords=constrain(tables,ms,(pivot,c))
        fixed=[]
        for p,S in coords.items():
            require(z.numerator*pow(z.denominator,-1,p)%p in S,'lost known point')
            if len(S)==1:fixed.append(p)
        L=prod(fixed)
        require(fixed==branch['forced'] and str(L)==branch['modulus'],'mismatch')
        limit=Q(L,z.denominator)/max(abs(core[0]-z),abs(core[1]-z))
        print(z,'forced primes',len(fixed),'Q >',int(limit))
        require(limit>10**872,'denominator bound')
if __name__=='__main__':verify(*sys.argv[1:])
