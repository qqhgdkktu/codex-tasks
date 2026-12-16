"""Interval certificate for an S5-symmetric critical point and four conditioning bounds.
Run with Python 3.12 and python-flint 0.9.0. No stored search data are needed.
Assumes the four-use endpoint and the q3 enclosure in the C11 preprints.
"""
from flint import arb as b, arb_mat as mat, ctx
from itertools import product
if not __debug__: raise SystemExit("Assertions required")
ctx.prec=220
q=b('0.22139222157712458061741315580171')+b('5e-33','5e-33')
h=2*q/3
l=1-2*h
seed=[7791421786, 50749768695, 441403195168, -130632238324, 2646020368, 484088283, -34340989086, -119417936474, 7481014532, 2657648876, -6076505496, -20004255262, 2943486441, -115389311656, 10849484116, -18039940287, 10138803435, 2494774745, -5725545163, 1155950646, -97162581817, -2550669231, 1257886771, 2222439204, 13668071615, -2006572396, -2424212099, -34591501522, -1064136991, 177640590, 21803027385, 301795326]
def eye(n):return mat([[int(i==j) for j in range(n)] for i in range(n)])
def diag(v):return mat([[x if i==j else 0 for j in range(len(v))] for i,x in enumerate(v)])
def vec(x):return mat(len(x),1,x)
def combo(x,A):return sum((a*v for a,v in zip(A,x,strict=True)),mat(A[0].nrows(),A[0].ncols()))
def inner(x,y):return (x.transpose()*y).trace()
def sq(x):return inner(x,x)
def phi(A):
    d=A.nrows()
    assert d==A.ncols() and d.bit_count()==1
    for m in range(d.bit_length()-1):
        s=1<<m
        B=A*l
        for i,j in product(range(d),repeat=2):
            if (i|j)&s:continue
            t=h*(A[i,j]+A[i+s,j+s])
            B[i,j]+=t;B[i+s,j+s]+=t
        A=B
    return A
def orbit(d):
    B={}
    for i,j in product(range(d),repeat=2):
        if (i^j).bit_count()%2==0:continue
        key=i.bit_count(),j.bit_count(),(i&j).bit_count()
        if key not in B:B[key]=mat(d,d)
        B[key][i,j]=1
    return list(B.values())
B=orbit(32)
U=[vec([int(i.bit_count()==k) for i in range(32)]) for k in (0,2,4)]
n=len(B)
assert n==28
L=diag([sq(z) for z in U]);R=diag([sq(z) for z in B])
PB=[phi(z) for z in B]
M={}
for i,j in product(range(3),repeat=2):
    if i>j:continue
    a,t=U[i],U[j]
    r=phi((a*t.transpose()+t*a.transpose())/2)
    s=[r*z+z*r for z in B]
    p=[z*a for z in PB];z=[z*t for z in PB]
    M[i,j]=M[j,i]=mat([[inner(B[k],s[m])-inner(p[k],z[m])-inner(z[k],p[m]) for m in range(n)] for k in range(n)])
def FJ(x):
    v=vec(x[:3]); w=vec(x[3:-2]);mu=x[-2];nu=x[-1]
    N=mat([[inner(w,M[i,j]*w) for j in range(3)] for i in range(3)])
    H=sum((M[i,j]*(x[i]*x[j]) for i,j in product(range(3),repeat=2)),mat(n,n))
    A=N-L*mu;D=H-R*nu
    F=vec((A*v).entries()+(D*w).entries()+[inner(v,L*v)-1,inner(w,R*w)-1])
    K=[(combo(x[:3],[M[i,j] for j in range(3)])*w*2).entries() for i in range(3)]
    y=(L*v).entries();z=(R*w).entries()
    J=mat([A.tolist()[i]+K[i]+[-y[i],0] for i in range(3)]+
          [[K[i][j] for i in range(3)]+D.tolist()[j]+[0,-z[j]] for j in range(n)]+
          [[2*t for t in y]+[0]*(n+2),[0]*3+[2*t for t in z]+[0,0]])
    return F,J
x=vec([b(i)/10**12 for i in seed+seed[-1:]]).mid()
for _ in range(3):
    F,J=FJ(x.entries());x=(x-J.solve(F)).mid()
F,J=FJ(x.entries())
Y=J.inv().mid()
box=[v+b(0,'1e-18') for v in x.entries()]
_,Jbox=FJ(box)
E=eye(33)-Y*Jbox
res=sum(abs(t) for t in (Y*F).entries())
lip=sum(abs(t) for t in E.entries())
print("sum(abs(YF))",res,"sum(abs(I-YJ))",lip)
assert res < b('1e-19') and lip < b('0.1')
print("Contraction on radius 1e-18 PASS")
u=combo(box[:3],U); W=combo(box[3:-2],B);mu=box[-1]
print("u weights 0,2,4",box[:3]);print("mu",mu)
assert mu > b('0.00030179') and mu < b('0.00030180')
def H(r,X):
    t=phi(r);return t*X+X*t-phi(phi(X)*r)*2
def D(X):
    t=phi(X);return phi(X.transpose()*X+X*X.transpose())-t.transpose()*t*2
r=u*u.transpose()
assert all(z.contains(0) for z in (H(r,W)-W*mu).entries()+(D(W)*u-u*mu).entries())
def sub(X,i,j):return mat([[X[16*i+a,16*j+b] for b in range(16)] for a in range(16)])
s,t=[vec(u.entries()[16*i:16*(i+1)]) for i in range(2)]
r0=s*s.transpose()+t*t.transpose()
r1=t*s.transpose()+s*t.transpose()
r2=t*s.transpose()-s*t.transpose()
r3=s*s.transpose()-t*t.transpose()
A,Bx,By,Dd=[sub(W,i,j) for i,j in product(range(2),repeat=2)]
U0=(A+Dd)/2
V=[(Bx+By)/2,(Bx-By)/2,(A-Dd)/2]
E0=mat([[U0[i%16,j%16] if i//16==j//16 else 0 for j in range(32)] for i in range(32)])
Q=W-E0
a=inner(U0,H(r0,U0)); c=inner(Q,H(r,Q))
gd=[inner(z,H(r0,z)) for z in V]
assert all(t>0 for t in gd)
old=c-l*l*sum(t.sqrt() for t in gd)**2
square=old+(a.sqrt()-l*sum(t.sqrt() for t in gd))**2
# The real S4-invariant odd sector suffices for solving A^{-1}y_i.
basis=orbit(16)
y=[H(Ri,Vi) for Ri,Vi in zip((r1,r2,r3),V)]
assert (a+c+2*l*sum(inner(U0,z) for z in y)-mu).contains(0)
AB=[H(r0,z) for z in basis]
T=mat([[inner(v,z) for z in AB] for v in basis])
Z=mat([[inner(v,z) for z in y] for v in basis])
sol=T.solve(Z)
for i in range(3):
    v=combo([sol[k,i] for k in range(len(basis))],basis)
    assert all(t.contains(0) for t in (H(r0,v)-y[i]).entries())
gram=Z.transpose()*sol
def block(ix):return sum(gram[i,j] for i,j in product(ix,repeat=2))
def bound(groups):return c-l*l*sum(block(g).sqrt() for g in groups)**2
single=bound([[0],[1],[2]])
pair=bound([[0,2],[1]])
total=bound([[0,1,2]])
print("a,c",a,c,"Gdiag",gd)
for name,v in [('section 5 old',old),('section 5 with square',square),('separate dual norms',single),('X+Z, Y',pair),('all axes',total)]:
    print(name,v)
assert old < square < single < 0 < pair < total < mu
# Weight-one projection. V[1] multiplies iY, so every matrix here is real.
cx=V[0].trace()/16;cy=V[1].trace()/16
W1=mat([[cx+(cy if j>i else -cy) if (i^j).bit_count()==1 else 0 for j in range(32)] for i in range(32)])
n1=sq(W1); b1=16*(sq(W1*u)-sq(W1.transpose()*u)); c1=16*(sq(W1*u)+sq(W1.transpose()*u))-n1
tests=[15*sq(W)-1200*b1,120*n1-310*b1-240*c1,176*n1-230*b1-314*c1]
print("section 4 RHS x 1e6",tests)
assert all(z < 0 for z in tests)
print("Joint stationary point, false alarms, and stricter conditioning PASS")
