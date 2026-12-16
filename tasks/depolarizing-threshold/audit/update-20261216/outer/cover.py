"""Exact coefficient test. No numerical optimization, no stored lists of orbits."""
from collections import Counter
from fractions import Fraction
from math import gcd,lcm
from flint import fmpz_mpoly_ctx
from orbits import orbits
from active import signature,FLAG
from transfer import walsh,data,reduced,polynomial,MON,I
if not __debug__: raise SystemExit('enable assertions')
Q=Fraction(11,50)
QB=Fraction(27,122)    # visibility 43/61
GAP=Fraction(1,500)
ring=fmpz_mpoly_ctx.get(('x','y'))
x,y=ring.gens()
xyz=x,y,x**0
L=sum(xyz)
powers=[(int(i==0)+int(k==0),int(i==1)+int(k==1)) for i,k in MON]

def aggregate(block,E,inside,gap=0):
    # Collect proportional denominators by integer arithmetic.
    grouped={}
    for p,count in Counter(block).items():
        f=gcd(*p[:6])
        d=tuple(w//f for w in p[:6])
        if d not in grouped:grouped[d]=(1,[0]*15)
        u,a=grouped[d]
        v=lcm(u,f)
        grouped[d]=(v,[r*(v//u)+count*s*(v//f) for r,s in zip(a,p[6:])])
    pieces=[]
    for d,(f,a) in grouped.items():
        D=ring.from_dict(dict(zip(powers,d)))*f
        S=ring.from_dict(dict(zip(powers,a[:6])))
        V=[] if inside else [sum(a[6+i*3+k]*xyz[k] for k in I) for i in I]
        pieces.append((D,S,*V))
    if not pieces:
        assert not inside
        return [(x**0,0)]
    degree=2*len(pieces)
    while len(pieces)>1:
        A=pieces.pop(0)
        B=pieces.pop(0)
        pieces.append((A[0]*B[0],*(A[0]*v+B[0]*w for v,w in zip(B[1:],A[1:]))))
    D,S,*V=pieces[0]
    target=1-(1 if inside else 2)*gap
    G=D*(E*target.numerator)-S*target.denominator
    if inside:return [(G,degree)]
    K=G*G-L*sum(w*v*v for w,v in zip(xyz,V))*target.denominator**2
    return [(G,degree),(K,2*degree)]

def positive(p,d):
    # The third variable has been set to 1. Pure powers of all 3 must be positive.
    assert p.total_degree()<=d
    return (p[0,0]>0 and p[d,0]>0 and p[0,d]>0 and min(p.coeffs())>=0)
def subdivide(p,d):
    # Restore the homogeneous polynomial before the four affine substitutions.
    r=fmpz_mpoly_ctx.get(('u','v','w'))
    u,v,w=r.gens()
    full=r.from_dict({(i,j,d-i-j):z for (i,j),z in p.to_dict().items()})
    for A in [(2*u+v+w,v,w),(u,u+2*v+w,w),(u,v,u+v+2*w),(v+w,u+w,u+v)]:
        T=full.compose(*A)
        if not (min(T.coeffs())>=0 and T[d,0,0]>0 and T[0,d,0]>0 and T[0,0,d]>0):
            return False
    return True

def cases(n,quant=Q,allow_special=True):
    cache={}
    blocks=Counter()
    graphs=0;labels=0;special=0;total=0
    for g,mass in orbits(n):
        graphs+=1;labels+=mass
        H,E=walsh(n,g,quant)
        for s in range(1,len(H)):
            seen=set()
            for h,raw in data(H,s):
                assert h not in seen and h<h^s
                seen.add(h)
                total+=1
                if allow_special and h and signature(n,g,s,h)==FLAG:
                    special+=1
                    continue
                def piece(p):
                    if p not in cache:
                        cache[p]=reduced(polynomial(*p))
                    return cache[p]
                block=h==0,tuple(sorted(map(piece,raw)))
                blocks[block]+=1
            assert len(seen)==1<<(n-1)
    assert labels==1<<(n*(n-1)//2)
    assert graphs==[0,1,2,3,6,11,26][n]
    inside=graphs*((1<<n)-1)
    assert sum(v for (b,k),v in blocks.items() if b)==inside
    assert sum(blocks.values())+special==total==inside*(1<<(n-1))
    return E,blocks,(graphs,labels,inside,total-inside,special)

def check(n,gap=0):
    E,blocks,stats=cases(n,QB if gap else Q,not gap)
    split=0;degree=0
    for i,((inside,b),count) in enumerate(blocks.items()):
        polynomials=aggregate(b,E,inside,gap)
        cut=False
        for p,d in polynomials:
            degree=max(degree,d)
            if positive(p,d):continue
            assert subdivide(p,d),(n,i,stats,inside,d)
            cut=True
        if cut:split+=count
    print('n',n,'graphs/labelled/internal/external/sharp',*stats,
          'distinct ordinary',len(blocks),'subdivided',split,'max degree',degree,flush=True)
    return stats
if __name__=='__main__':
    print('q',Q,'coefficient test',flush=True)
    stats=[check(n) for n in range(1,7)]
    print('TOTAL',*map(sum,zip(*stats)))
    print('COVER PASS')
