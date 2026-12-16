"""Independent exact example. A star centered at site 0, s=2."""
from fractions import Fraction as Q
from graph import coefficients
if not __debug__: raise SystemExit('enable assertions')
A,B,D=coefficients(4,7)
s=2
data=[]
for j in range(16):
    k=j^s
    if j>k: continue
    assert B[0][j]==B[0][k]==0 and A[s][j]==-A[s][k] and B[s][j]==B[s][k]
    p=A[0][j]+A[0][k]
    x=Q(8*B[s][j]**2,p*p)
    y=Q(4*A[s][j]**2,p*p)
    z=Q((A[0][j]-A[0][k])**2,p*p)
    assert 0<=x<1 and 0<=y==z<1
    data.append((Q(p,D),x,y))
assert sum(p for p,x,y in data)==1
relaxed=sum(p*(max(x,y)+y) for p,x,y in data)/2
actual=sum(p*(x+y) for p,x,y in data)/2
slope=sum(p*(y-x)*(1-x)/(1-y) for p,x,y in data)/2
assert slope==Q(-3293,113400)<0
assert actual==Q(163,336)<Q(1,2)<relaxed==Q(451,896)
print('PASS relaxed maximum',relaxed,'actual maximum',actual,'derivative at zero',slope)
