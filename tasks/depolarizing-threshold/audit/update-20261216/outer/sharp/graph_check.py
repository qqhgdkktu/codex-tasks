"""Cross-check the outer block with all 64 Pauli errors on the original star graph.
This file does not use the 16-dimensional reduction, local rotations or floating point.
"""
from flint import fmpq_mat as Matrix
from itertools import product
from sharp import Q, QL, QU, at_t, L, N, P

if not __debug__:
    raise SystemExit("Run without -O or -OO")
I=list(range(8))
pairs=list(product(I,repeat=2))

def graph(h):
    return [(-1)**((i&1)*(((i>>1)&1)+((i>>2)&1))+(h&i).bit_count()) for i in I]

def direct(q,alpha,beta):
    # Complex integers are given as (real,imaginary).
    a=[alpha[0]*i+beta[0]*j for i,j in zip(graph(0),graph(3))]
    b=[alpha[1]*i+beta[1]*j for i,j in zip(graph(0),graph(3))]
    p,d=int(q.p),int(q.q)
    scale=(3*d)**3
    probs=[(x,z,(3*d-3*p)**(3-w)*p**w)
           for x,z in pairs for w in [(x|z).bit_count()]]
    assert sum(c for x,z,c in probs)==scale
    def outer(f,g):
        return [[sum((-1)**(((i^j)&z).bit_count())*P*f[i^x]*g[j^x]
                     for x,z,P in probs) for j in I] for i in I]
    def plus(M,T,sign=1):
        return [[M[i][j]+sign*T[i][j] for j in I] for i in I]
    def syl(rho):
        return [[int(j==l)*rho[i][k]+int(i==k)*rho[l][j] for k,l in pairs] for i,j in pairs]
    sr=syl(plus(outer(a,a),outer(b,b)))
    si=syl(plus(outer(b,a),outer(a,b),-1))
    A=Matrix([x+[-z for z in y] for x,y in zip(sr,si)]+[y+x for x,y in zip(sr,si)])
    def C(h):
        r=outer(graph(h),a)
        im=outer(graph(h),b)
        return [r[i][j] for i,j in pairs]+[-im[i][j] for i,j in pairs]
    C1,C2=C(1),C(2)
    B=Matrix([C1,C2]).transpose()
    assert A==A.transpose()
    Y=A.solve(B)
    assert A*Y==B
    def entry(i,j):
        real=sum(B[k,i]*Y[k,j] for k in range(128))
        imag=sum(B[k,i]*Y[64+k,j]-B[64+k,i]*Y[k,j] for k in range(64))
        return real/(8*scale),imag/(8*scale)
    a,ai=entry(0,0)
    d,di=entry(1,1)
    r,t=entry(0,1)
    assert not ai and not di and entry(1,0)==(r,-t)
    return 2-2*(a+d),(1-2*a)*(1-2*d)-4*(r*r+t*t),a,d,r,t

def verify(q,alpha,beta):
    tr,det,a,d,r,t=direct(q,alpha,beta)
    y=Q(2*(alpha[0]*beta[1]-alpha[1]*beta[0]),sum(v*v for v in alpha+beta))
    m=(1-y*y)/4
    lam=1-4*q/3
    ell=at_t(L,lam)(m)
    assert tr==2*at_t(N,lam)(m)/ell
    assert det==at_t(P,lam)(m)/ell**2
    return det,a,d,r,t

def main():
    x,z=19555136,9592513
    for q in (QL,QU):
        det,a,d,r,t=verify(q,(x+z,0),(0,x-z))
        assert not r and a<Q(1,2) and d<Q(1,2)
        assert det<0 if q==QL else det>0
        y=Q(-61249009,206591948)
        gap=(a-2*t*y+d*y*y)/(1+y*y)-Q(1,2)
        assert Q(8,10**36)<gap<Q(9,10**36) if q==QL else gap<0
        print("det(I-2F), star and 64 Pauli errors",float(det),"fixed gap",float(gap))
    det,a,d,r,t=verify(Q(11,50),(2,0),(1,1))
    minus=(4*a+2*d+4*(r+t))/6
    plus=(4*a+2*d+4*(r-t))/6
    assert minus-Q(1,2)==Q(813135813699439,67405524784181718750)
    assert plus==Q(16703999127540952303,33702762392090859375)
    for alpha,beta in [((2,-3),(5,7)),((3,4),(3,4)),((1,0),(0,1))]:
        assert verify(Q(2,9),alpha,beta)[0]>0
    print("Physical graph checks, complex controls, phase reversal PASS")

if __name__=='__main__':main()
