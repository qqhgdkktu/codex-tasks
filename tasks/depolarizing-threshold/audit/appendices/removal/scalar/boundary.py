"""Exact check of a correlated input. No NumPy needed.
Only the first and fourth qubit enter the observable.
Order 00,01,10,11.  Adjoint of the first qubit channel is T itself.
"""
from fractions import Fraction as F

def tr(M):return sum(M[i][i] for i in range(len(M)))
def mul(A,B):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def adj(A):return list(zip(*A))
def add(A,B):return [[x+y for x,y in zip(u,v)] for u,v in zip(A,B)]
def channel(A,h):
    return [[(1-2*h)*A[i][j]+(i//2==j//2)*h*(A[i%2][j%2]+A[2+i%2][2+j%2])
             for j in range(4)] for i in range(4)]
def ratio(rho,Z,h):
    X=channel(Z,h)
    n=tr(mul(rho,mul(adj(X),X)))
    d=tr(mul(channel(rho,h),add(mul(adj(Z),Z),mul(Z,adj(Z)))))
    return n/d

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    hmax=F('0.22139222158')*2/3
    Z=[[int(i==1 and j==0) for j in range(4)] for i in range(4)]
    for coherent in [False,True]:
        rho=[[F(i in (0,3) and j in (0,3) and (coherent or i==j),2)
              for j in range(4)] for i in range(4)]
        product=[[F(int(i==j),4) for j in range(4)] for i in range(4)]
        for H in (0,hmax/2,hmax):
            h=F(H)
            # d=1/2 for both bases by linearity, N(h) is quadratic.
            assert ratio(rho,Z,h)==(1-h)**2
            assert ratio(product,Z,h)==((1-h)**2+h*h)/2
        assert (1-hmax)**2 > F(726,1000)
        print('coherence',coherent,'correlated quotient > 0.726, product control <= 1/2 PASS')
