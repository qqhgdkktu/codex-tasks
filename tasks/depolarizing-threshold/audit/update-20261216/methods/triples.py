"""Rational constants for TRIPLES.md. Assumes the previous Appendix A inequalities."""
from fractions import Fraction as Q
if not __debug__: raise SystemExit("Enable assertions")
q=Q("0.22139222157712458061741315580171")
q1=q+Q(1,10**32)
assert 0<q<q1<Q(3,4)
h=2*q/3
assert ((1-h)/h)**3<199
assert Q(198,200)==Q(99,100)
w=(2*h)**3
assert w*w/2>Q(1,3023)
# p(z) = (1 + 4 z²/5)(1 - 99 z/100) - z(1-z²)
alpha=Q(4,5)
tau=Q(99,100)
r=Q(92,100)
b=1-tau*alpha
assert b==Q(208,1000)
p=1-(tau+1)*r+alpha*r*r+b*r**3
d=-(tau+1)+2*alpha*r+3*b*r*r
assert p==Q('0.008287104') and d==Q('0.0101536')
assert p-d*d/(4*alpha)>Q(82,10000)
print('Polynomial margin > 0.0082, spectral ratio < 199, joint gap > 1/3023 PASS')
print('w lower bound',float(w),'w^2/2 lower bound',float(w*w/2))
# k = (3/h + 1/(h+2t))/2, t=1−2h.
k=(3/h+1/(2-2*q1))/2
w=(4/k)**3
assert 0<w<1 and w*w/2>Q(1,650)
assert 16*650*(1-h)**3<6500
print('Choi correction',float(w),'gap',float(w*w/2),'>1/650 PASS')
from flint import arb as B,arb_mat as M,ctx
ctx.prec=160
qball=B('0.22139222157712458061741315580171')+B('5e-33','5e-33')
t=1-4*qball/3
b=(1-t)/2
a=1-b
def image(v):
    X=M([[v[i] if j in (0,7) else 0 for j in range(8)] for i in range(8)])
    for k in (1,2,4):
        X=M([[t*X[i,j] if (i^j)&k else a*X[i,j]+b*X[i^k,j^k] for j in range(8)] for i in range(8)])
    return X
def eye(n):return M([[int(i==j) for j in range(n)] for i in range(n)])
u=[1,0,0,0,0,0,0,1]
rho=image(u)
N=eye(8).tolist()[1:7]+[[1,0,0,0,0,0,0,-1]]
C=M([image(v).entries() for v in N]).transpose()
coords=[(i,j) for i in range(8) for j in range(8)]
A=M([[(rho[i,k] if j==l else 0)+(rho[j,l] if i==k else 0) for k,l in coords] for i,j in coords])
F=C.transpose()*A.solve(C)
G=M(N)*M(N).transpose()
def positive(W):
    for i,row in enumerate(W.tolist()):
        assert row[i]>sum(abs(x) for j,x in enumerate(row) if i!=j)
# The vector used in rho has squared norm two.
positive(rho/2-eye(8)/16)
positive(G*(B(1)/2-B(1)/650)-F)
print('GHZ output > I/16, orthogonal F < 1/2−1/650, two-triple radius 1/6500 PASS')
