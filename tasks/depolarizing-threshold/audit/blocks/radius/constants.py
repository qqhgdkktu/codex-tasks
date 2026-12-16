"""Exact margins in the radius proof. Local root coordinates and coarse elimination estimates."""
from fractions import Fraction as F
from state import root,evalsys,poly,Mat,ctx,R,np
if not __debug__:raise SystemExit("Require assertions")
# The radius on the critical family.
delta=F(1,2300)
major=F(902,1000)*1001*F(301,100)*delta**2/(1-delta**2/2)**2
assert major<F(52,100000)
print('coefficient bound',major,float(major))
# An integer polynomial penalty isolates the physical value of h for a global estimate.
q,z,*w=root()
x=[q*2/3,z]+w[:-1]
D=10**50
centers=[int((v*D+R(1)/2).floor().unique_fmpz()) for v in x]
print('integer center',centers)
box=[R(k)/D for k in centers]
assert sum((u-v)**2 for u,v in zip(x,box))<(R(3)/D)**2
C=poly()
Y,J,s=evalsys(box,C)
B=J.inv()
_,Jb,_=evalsys([v+R(0,R(3)/D) for v in box],C)
def norm(A):return max(sum(abs(v) for v in row).upper() for row in A.tolist())
assert norm(Mat(np.eye(11,dtype=int).tolist())-B*Jb)<R('.5')
assert max(abs(c) for A in C for M in A for c in M.entries())<2**32
assert max(map(abs,centers))<4*D
print('isolating Euclidean ball with radius 3/D verified')
# H has entries of degree <=12 in h and Re/Im x. Norm here is coefficient l1.
# Use the absolute sum over all entries of a matrix polynomial as an upper bound.
rho=128**2*5**5
op=1024*2*5**5*128
H=64*rho+2*op**2
assert H<2**70
assert 1024*(10+71)<2**17
assert 2*(12*1024+2)<2**15
assert (9+11*(4*D+D)**2+1)**2<2**800
k=77;d=2**15-1; L=k*(d-1)+d
assert d**k<2**1155
assert L<2**22
assert 2**20+L*(16+2**20)+1+1155<2**44
assert 1155+44<1200
print('polynomial size bounds PASS')
