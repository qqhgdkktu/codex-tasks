"""Verify the S3457 rational-point and quadratic-divisor calculations.
Run python3 divisors.py [37|38|39] with assertions enabled. All arithmetic
is exact. This program consumes the verified Selmer basis in fast_cert.json.
It does not recompute the Selmer group or Cassels-Tate pairing.
"""

from fractions import Fraction as Q
import csv,json,sys
from collections import Counter
from itertools import combinations, permutations, product
from math import gcd,isqrt,prod
from pathlib import Path
here=Path(__file__).resolve().parent
src=next((x for x in (here,*here.parents,here.parents[1]/'unbounded')
          if (x/'genus2/certificates/fast_cert.json').exists()),None)
if src is None:raise SystemExit('The companion unbounded folder with S3457.csv is required.')
T=tuple(map(Q,next(csv.reader(open(src/'S3457.csv')))[1].split()))
n=[t.numerator for t in T]
d=[t.denominator for t in T]
forms=[(a*a,a*b,b*b) for a,b in zip(n,d)]
cert=json.load(open(src/'genus2/certificates/fast_cert.json'))
sel=cert['selmer']
assert list(map(Q,cert['curve']['sextuple']))==list(T)
primes=sel['support']
assert [z['label']for z in sel['basis']]==['T1','T2','T3','T4','D0','eps_1','eps_2']
sel_basis=sel['basis']
basis=[list(map(int,z['coords']))+[1] for z in sel['basis']]
def vp(x,p):
    assert x
    e=0
    while x%p==0:x//=p;e+=1
    return e
def normalize(i,p):
    if d[i]%p==0:return -1
    return n[i]*pow(d[i],-1,p)%p
def local(p):
    groups=tuple(normalize(i,p) for i in range(6))
    columns=[sum((vp(z,p)%2)<<j for j,z in enumerate(v))for v in basis]
    return groups,columns
def xor(t):
    x=0
    for v in t:x^=v
    return x
localdata={p:local(p)for p in primes}

def sq(t):
    return t>=0 and isqrt(t.numerator*t.denominator)**2==t.numerator*t.denominator
def root(t):
    assert sq(t)
    return Q(isqrt(t.numerator),isqrt(t.denominator))
def check(k,w,ds):
    A,B,C=w
    assert A and not sq(B*B-4*A*C)
    # X=-1/x, Y=X^3 y, F=prod(X-a_i), U=A X²+B X+C.
    U=[A*a*a+B*a+C for a in T]
    assert all(U)
    delta=[prod(int(b['coords'][i])for j,b in enumerate(sel_basis)if k>>j&1)for i in range(5)]
    assert all(sq(a/b/U[5]) for a,b in zip(U,delta))
    # theta^2=s*theta+t, F(theta)=m*theta+n.
    s,t=Q(-B,A),Q(-C,A)
    m,n=0,1
    for a in T:m,n=m*s+n-a*m,m*t-a*n
    N=m*n*s+n*n-t*m*m
    assert N==prod(U)/A**6
    h=root(N)
    assert h and m and len(ds)==2
    for d,q in zip(ds,(h,-h)):
        trace=2*n+s*m+2*q
        assert d and not sq(d) and trace
        # F(theta) = d*((F(theta)+q)/(d*r))^2.
        r=root(trace/d)
        y,z=m/(d*r),(n+q)/(d*r)
        assert (d*(y*y*s+2*y*z),d*(y*y*t+z*z))==(m,n)
        assert not sq(trace)
        print('mask',k,'d',d,'exact square identity in Q(theta) and prescribed Kummer coordinates verified')
    assert sq(Q(ds[0]*ds[1],B*B-4*A*C))

def strip(x):
    assert x
    for p in primes:
        while x%p==0:x//=p
    return abs(x)

def check_data():
    assert sorted(set(primes))==primes
    assert all(p>=2 and all(p%q for q in range(2,isqrt(p)+1)) for p in primes)
    assert all(strip(n[i]*d[j]-n[j]*d[i])==1 for i,j in combinations(range(6),2))
    assert all(strip(u)==1 for v in basis for u in v)
    assert all(strip(t)==1 for t in d)
    assert all(len(set(normalize(i,p) for i in range(6)))==6 for p in (29,31))
    assert all(z%p for z in d for p in (29,31))
    print('verified factor support and good test primes')

def linear(k,p):
    groups,cols=localdata[p]
    delta=xor(v for i,v in enumerate(cols)if k>>i&1)
    eps=delta^sum((vp(z,p)%2)<<j for j,z in enumerate(d))
    return any(len({s for j,s in enumerate(groups)if q>>j&1})<=1 for q in (eps,eps^63))

def unit(k,p):
    def chi(v):return pow(v,(p-1)//2,p)
    signs=[chi(prod(t for h,t in enumerate(i)if k>>h&1))for i in zip(*basis)]
    assert 0 not in signs
    if len(set(signs))==1:return True
    for x in range(p):
        values={chi(x-normalize(i,p))*s%p for i,s in enumerate(signs)}
        if len(values-{0})<=1:return True
    return False

def rational():
    known={0,16,17,18,20,24,31}
    keep=set(range(128))
    for p in (2,3,5,43,47,53,67):
        keep={k for k in keep if linear(k,p)}
        print('linear',p,len(keep))
    assert keep==known|{38,74,82,88,112}
    for p in (29,31):
        keep={k for k in keep if unit(k,p)}
        print('unit',p,sorted(keep))
    assert keep==known

def symmetries():
    def crossratios(r):
        a,b,c=r[:3]
        return tuple((t-b)*(a-c)/((t-c)*(a-b)) for t in r[3:])
    values=crossratios(T)
    assert [r for r in permutations(T)if crossratios(r)==values]==[T]
    print('trivial projective stabilizer of the six branch points')

def examples():
    rows=json.load(open(Path(__file__).with_name('examples.json')))
    assert len(rows)==len(set(k for k,w,ds in rows))==13
    fields=[]
    known={}
    for k,w,ds in rows:
        assert 64<=k<80 and gcd(*w)==1
        check(k,w,ds)
        fields.extend(ds)
        known[k]=tuple(w)
    assert all(not sq(u*v)for u,v in combinations(fields,2))
    print('26 distinct quadratic fields verified')
    return known

pairdiff=[[a*v-b*u for u,v in zip(n,d)]for a,b in zip(n,d)]
vdata={p:[[vp(h,p)if h else 0 for h in row] for row in pairdiff]for p in primes}
def conditions(p,k):
    groups,cols=localdata[p]
    eps=xor(v for i,v in enumerate(cols)if k>>i&1)
    out=[]
    for z in [eps,eps^63]:
        c=[(z>>i)&1 for i in range(6)]
        lows=[]
        for i,row in enumerate(vdata[p]):
            a=max([v for j,v in enumerate(row)if c[i]!=c[j]]+[0])
            lows.append(a+(a+c[i])%2)
        if len({s for s,h in zip(groups,lows)if h})>2:continue
        out.append(tuple(lows))
    assert out
    return out
def local_options(k):
    return {p:o for p in primes for o in [conditions(p,k)] if any(map(any,o))}

def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]
def shift(x,y,k):
    return tuple(a+k*b for a,b in zip(x,y))
def cross(x,y):
    return tuple(x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3]for i in range(3))
def det(B):
    return dot(B[0],cross(B[1],B[2]))
def near(n,d):
    return (n+d//2)//d
def norm(x):return dot(x,x)

def shorter(B):
    # Approximate lattice reduction using only unimodular operations.
    # No reduced-basis property is needed by the Cramer bounds below.
    while True:
        u,v,w=sorted(B,key=norm)
        uu=norm(u)
        vv=norm(v)
        uv=dot(u,v)
        z=shift(v,u,-near(uv,uu))
        if norm(z)<vv:
            B=[u,z,w]
            continue
        q=near(uu*dot(w,v)-uv*dot(w,u),uu*vv-uv*uv)
        z=shift(w,v,-q)
        z=shift(z,u,-near(dot(z,u),uu))
        if norm(z)<norm(w):
            B=[u,v,z]
            continue
        return [u,v,w]

def impose(B,p,m,f):
    # All coefficient vectors r with (r B) . f = 0 modulo p^m.
    vals=[dot(x,f) for x in B]
    while m and all(a%p==0 for a in vals):
        vals=[a//p for a in vals]
        m-=1
    if not m:return B
    i=next(i for i,t in enumerate(vals)if t%p)
    q=p**m
    h=pow(vals[i],-1,q)
    C=[shift(x,B[i],-a*h%q)if j!=i else tuple(q*y for y in x)
       for j,(x,a) in enumerate(zip(B,vals))]
    L=shorter(C)
    assert abs(det(L))==q*abs(det(B))
    return L

def limits(B,H):
    # If norm_infty(r B) <= H, Cramer's rule bounds each |r_i|.
    N=abs(det(B))
    return sorted([(H*sum(map(abs,cross(B[(j+1)%3],B[(j+2)%3])))//N,j)for j in range(3)])

I=[(1,0,0),(0,1,0),(0,0,1)]
def refine(B,p,low):
    for v,f in zip(low,forms):
        if v:B=impose(B,p,v,f)
    if any(t%p for x in B for t in x):return B

def enumerate_cells(mask):
    options=local_options(mask)
    single=[(p,a[0]) for p,a in options.items()if len(a)==1]
    variable=[(p,a)for p,a in options.items()if len(a)>1]
    B=I
    h=[-1 if prod(x[i]for j,x in enumerate(basis)if mask>>j&1)<0 else 1 for i in range(6)]
    for p,o in single:
        B=refine(B,p,o)
        if B is None:return
        h=[a*p**v for a,v in zip(h,o)]
    def walk(B,h,idx,tag):
        if idx==len(variable):
            yield B,h,tag
            return
        p,pool=variable[idx]
        for j,o in enumerate(pool):
            W=refine(B,p,o)
            if W is not None:
                yield from walk(W,[a*p**v for a,v in zip(h,o)],idx+1,tag+str(j))
    yield from walk(B,h,0,'')

def bits(mask):
    while mask:
        low=mask&-mask
        yield low.bit_length()-1
        mask ^= low

def masks(B,Z,p,m):
    """For x,y mod m return possible z as a bit vector. Here m is a power of p."""
    # Require six scaled forms to be squares mod m, and r B primitive at p.
    squares={z*z%m for z in range(m)}
    tables=[]
    for a,b,c in Z:
        a%=m;b%=m;c%=m
        r=[sum(1<<z for z in range(m)if (c*z+r)%m in squares)for r in range(m)]
        tables.append((a,b,r))
    bad={}
    for x in range(p):
        for y in range(p):
            aa=[]
            for a,b,c in zip(*B):
                t=(x*a+y*b)%p
                if c%p:aa.append(-t*pow(c,-1,p)%p)
                elif t:break
            else:
                if not aa:bad[x,y]=(1<<m)-1
                elif len(set(aa))==1:bad[x,y]=sum(1<<j for j in range(aa[0],m,p))
    rows=[]
    for x in range(m):
        row=[]
        for y in range(m):
            z=(1<<m)-1
            for a,b,u in tables:
                z &= u[(a*x+b*y)%m]
                if not z:break
            if z:z &= ~bad.get((x%p,y%p),0)
            row.append(z)
        rows.append(row)
    allow=[sum(1<<j for j,b in enumerate(row)if b)for row in rows]
    return rows,allow

def fast_candidates(B,Z,r,counters):
    # For long boxes take the CRT product modulo 64 and 11 first.
    # Shift each interval onto a single progression of difference 704.
    a,b,c=r
    s=64*11
    def allowed(p,m):
        rows,_=masks(B,Z,p,m)
        return [(x,y,z)for x,row in enumerate(rows)for y,v in enumerate(row)for z in bits(v)]
    def combine(t,u):
        return tuple(v+64*((w-v)*pow(64,-1,11)%11)for v,w in zip(t,u))
    M=allowed(2,64)
    N=allowed(11,11)
    if not M or not N:
        counters['local obstruction']+=1
        return
    mods=[(5,25),(7,49),(3,27),(13,13),(17,17),(19,19),(23,23),
          (29,29),(31,31),(37,37),(41,41),(53,53),(71,71)]
    if a>1000000:
        mods.extend((q,q) for q in (59,61,67,73,79,83,89,97,101,103,107,109,113,127,131))
    rules=[]
    # Project onto the (first,second) plane. All bit positions denote
    # indices in progressions y0+s*j and z0+s*k, including negative values.
    def repeated(start,m,word,n):
        pattern=sum(1<<j for j in range(m)if (word>>((start+j*s)%m))&1)
        return pattern*(((1<<(((n+m-1)//m)*m))-1)//((1<<m)-1))&((1<<n)-1)
    for p,m in mods:
        assert gcd(m,s)==1
        rows,allow=masks(B,Z,p,m)
        if not any(allow):
            counters['local obstruction']+=1
            return
        rules.append((m,allow,rows,{},{}))
    for t,u in product(M,N):
        x0,y0,z0=( (v+w)%s-w for v,w in zip(combine(t,u),r) )
        ny=(b-y0)//s+1
        nz=(c-z0)//s+1
        if ny<=0 or nz<=0:continue
        yfilters=[]
        for m,allow,rows,cache,zc in rules:
            tag=y0%m,ny
            if tag not in cache:cache[tag]=[repeated(y0,m,w,ny)for w in allow]
            yfilters.append((m,cache[tag]))
        for x in range(x0,a+1,s):
            possible=(1<<ny)-1
            for m,row in yfilters:
                possible &= row[x%m]
                if not possible:break
            for j in bits(possible):
                y=y0+s*j
                counters['projected pairs']+=1
                zs=(1<<nz)-1
                for m,allow,rows,cache,zc in rules:
                    w=rows[x%m][y%m]
                    tag=z0%m,nz,w
                    if tag in zc:zs &= zc[tag]
                    else:
                        entry=repeated(z0,m,w,nz)
                        if len(zc)<512:zc[tag]=entry
                        zs &= entry
                    if not zs:break
                for i in bits(zs):
                    yield x,y,z0+s*i

def candidates(B,Z,r,counters):
    a,b,c=r
    if a>5000:
        yield from fast_candidates(B,Z,r,counters)
        return
    if prod(2*v+1 for v in r)<20000:
        yield from product(range(-a,a+1),range(-b,b+1),range(-c,c+1))
        return
    mods=[(2,16),(5,25),(7,49),(3,27),(11,11),(13,13),(17,17),(19,19),(23,23),
          (29,29),(31,31),(37,37),(41,41),(53,53),(71,71)]
    if a>500:mods[0]=(2,64)
    rules=[]
    # Intervals [-b,b] and [-c,c] are shifted to nonnegative bit indices.
    for p,m in mods:
        rows,allow=masks(B,Z,p,m)
        if not any(allow):
            counters['local obstruction']+=1
            return
        yrep=((1<<((2*b//m+1)*m))-1)//((1<<m)-1)
        zrep=((1<<((2*c//m+1)*m))-1)//((1<<m)-1)
        mask=(1<<(2*b+1))-1
        ybits=[(((w<<(b%m))|(w>>(m-b%m)))&((1<<m)-1))*yrep & mask for w in allow]
        rules.append((m,ybits,rows,zrep))
    for x in range(-a,a+1):
        possible=rules[0][1][x%rules[0][0]]
        for m,ybits,rows,zrep in rules[1:]:
            if not possible:break
            possible&=ybits[x%m]
        for j in bits(possible):
            y=j-b
            counters['projected pairs']+=1
            zs=(1<<(2*c+1))-1
            for m,ybits,rows,zrep in rules:
                w=rows[x%m][y%m]
                zs &= (((w<<(c%m))|(w>>(m-c%m)))&((1<<m)-1))*zrep
                if not zs:break
            for i in bits(zs):
                yield x,y,i-c

def inspect(mask,U,counters,found):
    A,B,C=U
    disc=B*B-4*A*C
    assert A and not sq(disc)
    s,t=Q(-B,A),Q(-C,A)
    m,n=0,1
    for a in T:m,n=m*s+n-a*m,m*t-a*n
    h=root(m*n*s+n*n-t*m*m)
    # A square in Q(theta) has Tr(f) + 2 Norm(sqrt(f)) = Tr(sqrt(f))².
    vals=(2*n+s*m+2*h,2*n+s*m-2*h)
    counters['square norm']+=1
    if any(sq(v)for v in vals):
        print('POTENTIAL LIFT',mask,U,flush=True)
        counters['potential lifts']+=1
    else:
        found.append((mask,U if A>0 else tuple(-v for v in U)))
        print('no lift',mask,U,flush=True)

def exhaustive(H,per_mask=False):
    counters=Counter()
    found=[]
    for mask in range(32,128):
        for B,h,tag in enumerate_cells(mask):
            counters['cells']+=1
            loc=limits(B,H)
            if not loc[-1][0]:
                counters['Cramer']+=1
                continue
            B=[B[j]for b,j in loc]
            r=[b for b,j in loc]
            if per_mask:print('cell',mask,tag,r,flush=True)
            assert all(dot(f,v)%q==0 for v in B for f,q in zip(forms,h))
            Z=[[dot(f,v)//q for v in B]for f,q in zip(forms,h)]
            for u in candidates(B,Z,r,counters):
                counters['final tests']+=1
                if gcd(*u)!=1 or not all((a:=dot(f,u))>0 and sq(a)for f in Z):continue
                U=tuple(dot(v,u)for v in zip(*B))
                if gcd(*U)!=1 or max(map(abs,U))>H:continue
                inspect(mask,U,counters,found)
    print('H',H,'counts',dict(counters),flush=True)
    return counters,found

def torsion_translates():
    for mask,cut in [(35,4*10**56),(60,10**59),(69,2*10**54),
                     (90,10**54),(106,3*10**53),(118,2*10**54)]:
        cells=list(enumerate_cells(mask))
        assert cells and all(not limits(B,cut)[-1][0]for B,h,tag in cells)
        print('mask',mask,'requires support height greater than',cut)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    exponent=int(sys.argv[1])if len(sys.argv)>1 else 38
    if exponent not in (37,38,39):raise SystemExit('Choose 37, 38 or 39.')
    check_data()
    rational()
    symmetries()
    known=examples()
    torsion_translates()
    H=10**exponent
    counts,found=exhaustive(H)
    assert counts['cells']==1194 and counts['potential lifts']==0
    expected=[(k,w)for k,w in known.items()if max(map(abs,w))<=H]
    assert len(expected)=={37:1,38:4,39:9}[exponent]
    assert sorted(found)==sorted(expected)
    print('verified',len(found),'primitive supports with the six prescribed square classes and no rational lift')
