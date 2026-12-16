"""A nonsymmetric interior point for the two-site phase bound, integer arithmetic."""
from flint import fmpz_mat as Z
from fractions import Fraction as F
from itertools import combinations
if not __debug__:raise SystemExit('enable assertions')
data=[-14,13,8,25,7,7,13,-10,-23,-7,7,-37,-19,24,29,29,-17,-9,0,32,-2,6,5,-2,33,-4,12,9,6,-1,15,-12,-1,37,-17,-7,-2,8,28,17,1,-6,-2,1,34,-9,14,0,4,9,7,11,3,-23,-23,-2,-3,-12,10,-5,26,10,1,22]
u=list(zip(data[::2],data[1::2]))
assert len(u)==32 and all(a or b for a,b in u)
def ip(v,w):
    return sum(a*c+b*d for (a,b),(c,d) in zip(v,w)),sum(a*d-b*c for (a,b),(c,d) in zip(v,w))
n=ip(u,u)[0]
def apply(i,j):
    v=[]
    for k in range(32):
        a,b=u[k if j==2 else k^i]
        s=1 if k&i else -1
        v.append([(a,b),(-s*b,s*a),(-s*a,-s*b)][j])
    return v
V=[apply(1<<i,j) for i in range(5) for j in range(3)]
G=[[ip(v,w) for w in V] for v in V]
def purity(s):
    m=sum(1<<i for i in s)
    g=[[u[a|b] for b in range(32) if not b&m] for a in range(32) if a&m==a]
    return F(sum(t*t for v in g for w in g for t in ip(v,w)),n*n)
single=[purity(s) for s in combinations(range(5),1)]
pair=[purity(s) for s in combinations(range(5),2)]
assert len(set(single))==5 and max(single+pair)<1
p=sum(single)/5;r=sum(pair)/10;e=r-F(83,100)*p
assert p>F(51,100) and F(-12,100)<e<F(5,100)
print('norm squared',n,'P1 P2 e',p,r,e,'decimal',float(p),float(r),float(e))
print('all cuts entangled. singles',list(map(float,single)))
def bound(a,b,c):
    Y=Z(30,30)
    for i in range(15):
        for j in range(15):
            x,y=G[i][j]
            assert x==n*(i==j) if i//3==j//3 else y==0
            Y[i,j]=Y[i+15,j+15]=n*(a+c)*(i==j)-c*x
            Y[i,j+15]=b*y
            Y[i+15,j]=-b*y
    assert Y==Y.transpose()
    assert all(Z([[Y[i,j] for i in range(t)] for j in range(t)]).det()>0 for t in range(1,31))
    print('strict upper bound',a,'on',b,'B +',c,'C. All 30 minors PASS')
bound(161,230,314)
bound(127,310,240)
# Every two-site flattening has all four singular values above sqrt(1/10).
for s in combinations(range(5),2):
    mask=sum(1<<j for j in s)
    g=[[u[a|b] for b in range(32) if not b&mask] for a in range(32) if a&mask==a]
    Y=Z(8,8)
    for i,v in enumerate(g):
        for j,w in enumerate(g):
            x,y=ip(v,w)
            Y[i,j]=Y[i+4,j+4]=10*x-n*(i==j)
            Y[i,j+4]=-10*y
            Y[i+4,j]=10*y
    assert Y==Y.transpose()
    assert all(Z([[Y[i,j] for i in range(t)] for j in range(t)]).det()>0 for t in range(1,9))
delta=F(1,340)
assert 475+2*22*69*delta+4710*delta**2<490
assert p-2*delta>F(51,100)
assert e-F(366,100)*delta>F(-12,100) and e+F(366,100)*delta<F(5,100)
assert delta**2<F(1,10)
from itertools import product
supports=[s for k in range(1,3) for s in combinations(range(5),k)]
assert not any(all({(i in a,i in b) for i in range(5)}==set(product((False,True),repeat=2)) for a,b in combinations(T,2)) for T in combinations(supports,5))
print('All 10 two-site marginals > I/10. Radius 1/340 and support obstruction PASS')
