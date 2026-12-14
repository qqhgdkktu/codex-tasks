"""Reconstruct AS086 from the triple at the sharp chart threshold 176.
Run python3 small.py next to verify.py, with assertions enabled.
The only rational inputs used in the search are a, b and c.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod
from verify import sq, rt, reduction, combine, determinant

a,b,c = F(-2175,1888), F(-1568,1475), F(-9381,39200)
k = a*b*c
roots = b*c, c*a, a*b
P,S = (F(0),k), (F(1),rt(prod(1+u for u in roots)))

def negate(U):
    return U[0], -U[1]

def add(U,V):
    return combine(U,V,roots)

def point(z):
    return k*z,k*prod(rt(1+x*z) for x in (a,b,c))

def project(U):
    if U is None:return None
    z=U[0]/k
    if not z or z in (a,b,c):return None
    assert all(sq(1+x*z) for x in (a,b,c))
    return z

def enumerate_seeds(H):
    D=lcm(a.denominator,b.denominator,c.denominator)
    A,B,C=(int(x*D) for x in (a,b,c))
    found={}
    for n in range(1,H+1):
        for m in range(-H,H+1):
            if gcd(m,n)!=1:continue
            u=B*n*n-A*m*m
            v=4*m*n*(n-m)*(A*m-B*n)
            q=u*u+C*v
            if not u or q<0 or isqrt(q)**2!=q:continue
            z=F(D*v,u*u)
            if not z or z in (a,b,c):continue
            assert project(point(z))==z
            found[z]=min(found.get(z,(H+1,F())),(max(abs(m),n),F(m,n)))
    return sorted((h,t,z) for z,(h,t) in found.items())

def search(data):
    assert len(data)==7 and [r[0] for r in data]==[45,48,87,115,145,152,176]
    points=[point(z) for h,t,z in data]
    result={}
    trials=0
    for i,j,l in combinations(range(len(points)),3):
        for s,t in product((1,-1),repeat=2):
            trials+=1
            X,Y,Z=points[i],points[j],points[l]
            z=project(add(add(X,Y if s>0 else negate(Y)),Z if t>0 else negate(Z)))
            if z is not None:result.setdefault(z,(i+1,s*(j+1),t*(l+1)))
    assert not set(result).intersection(z for h,t,z in data)
    edges={(x,y) for x,y in combinations(sorted(result),2) if sq(1+x*y)}
    triangles={frozenset((x,y,z)) for x,y,z in combinations(sorted(result),3)
               if (x,y) in edges and (x,z) in edges and (y,z) in edges}
    assert (trials,len(result),len(edges),len(triangles))==(140,136,59,2)
    U,V=triangles
    assert len(U&V)==2
    four=sorted(U|V)
    missing=[(x,y) for x,y in combinations(four,2) if not sq(1+x*y)]
    assert len(missing)==1
    print('seeds (height, slope, extender)')
    for h,t,z in data:print(h,t,z)
    print('words',trials,'extenders',len(result),'edges',len(edges),'triangles',len(triangles))
    for z in four:print('output',z,'signed indices',*result[z])
    x,y=missing[0]
    print('failed pair',x,y,'radicand',1+x*y)
    # The known entries are compared only after the search has run.
    assert four==[F(935725899,2212455200),F(373559400,514492331),
                  F(215291,264992),F(961248,1107371)]
    return points,point(four[-1])

def lower_bound(points,target):
    U1,U2,U3,U4,U5,U6=points[:6]
    assert U5==add(S,U1)
    assert U4==add(P,S)
    assert U3==add(add(P,U1),U2)
    basis=[P,S,U1,U2,U6,target]
    assert all(y*y==prod(x+u for u in roots) for x,y in basis)
    reduction(roots,basis,23,True)
    primes=[43,73,101,113,127,131]
    matrix=[reduction(roots,basis,p) for p in primes]
    print('primes',*primes)
    for row in matrix:print(*row)
    print('determinant',determinant(matrix))
    assert determinant(matrix)%3
    print('sharp threshold 176 for recovering all four on this chart')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    lower_bound(*search(enumerate_seeds(176)))
