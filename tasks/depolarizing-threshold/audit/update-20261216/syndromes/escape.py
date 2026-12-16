"""Exact three-qubit separation of a restricted logical test from the full one.

Uses the physical basis and rational arithmetic only. G is the star with center 0.
The real representation of a matrix has real parts before imaginary parts.
"""
from flint import fmpq as Q, fmpq_mat as Matrix
from itertools import product
if not __debug__: raise SystemExit('enable assertions')
N=8
def graph(j,x):
    return (-1)**(((x&1)*((x>>1)+(x>>2))+(x&j).bit_count())%2)
# Integer physical amplitudes, norm squared 48.
a=[2*graph(0,x)+graph(3,x) for x in range(N)]
b=[graph(3,x) for x in range(N)]
assert sum(x*x+y*y for x,y in zip(a,b))==48
def noise(R,p,d):
    # q=p/d and each local channel is scaled by 3d.
    # Combine the diagonal pair I,Z and the flipped pair X,Y.
    for i in [1,2,4]:
        R=[[(3*d-4*p)*R[x][y] if (x^y)&i else
            (3*d-2*p)*R[x][y]+2*p*R[x^i][y^i] for y in range(N)] for x in range(N)]
    return R
def dense(p,d):
    apply=lambda formula:noise([[formula(i,j) for j in range(N)] for i in range(N)],p,d)
    real=apply(lambda i,j:a[i]*a[j]+b[i]*b[j])
    imag=apply(lambda i,j:b[i]*a[j]-a[i]*b[j])
    assert sum(real[i][i] for i in range(N))==48*(3*d)**3
    # Row-major matrix units, X -> rho X + X rho. No syndrome decomposition.
    def syl(R):
        return [[int(j==l)*R[i][k]+int(i==k)*R[l][j] for k,l in product(range(N),repeat=2)]
                for i,j in product(range(N),repeat=2)]
    def lift(U,V):
        return Matrix([u+[-v for v in w] for u,w in zip(U,V)]+[w+u for u,w in zip(U,V)])
    A=lift(syl(real),syl(imag))
    def columns(w):
        R=[apply(lambda i,j:graph(h,i)*w[j]) for h in range(N)]
        return [[M[i][j] for M in R] for i,j in product(range(N),repeat=2)]
    C=lift(columns(a),columns([-v for v in b]))
    assert A==A.transpose()
    Y=A.solve(C)
    assert A*Y==C
    # u normalization cancels. Each unnormalized graph vector has norm squared 8.
    F=(C.transpose()*Y)*Q(1,8*(3*d)**3)
    assert F==F.transpose()
    K=Matrix([[Q(int(i==j),2)-F[i,j] for j in range(16)] for i in range(16)])
    u=Matrix([[z] for z in [2,0,0,1,0,0,0,0,0,0,0,1,0,0,0,0]])
    iu=Matrix([[-u[i+8,0]] for i in range(8)]+[[u[i,0]] for i in range(8)])
    assert K*u==K*iu==Matrix(16,1)
    return F,K
def quad(M,v):return (v.transpose()*M*v)[0,0]
def check():
    F,K=dense(11,50)
    # v=(2 |1>_G + (1-i) |2>_G)/sqrt(6).
    v=Matrix([[z] for z in [0,2,1,0,0,0,0,0,0,0,-1,0,0,0,0,0]])
    reflected=Matrix([[v[i,0] if i<8 else -v[i,0]] for i in range(16)])
    R=quad(F,v)/6
    wrong=quad(F,reflected)/6
    assert wrong<Q(1,2)
    print('with conjugated logical coefficients',wrong)
    assert quad(K,v)<0 and R>Q(500012,10**6)
    assert R-Q(1,2)==Q(813135813699439,67405524784181718750)
    assert K[1,1]>0 and K[2,2]>0
    print('q=11/50 R=',R,' R-1/2=',R-Q(1,2))
    print('positive individual margins',K[1,1],K[2,2])
    for p in (22002341824,22002341825):
        _,M=dense(p,10**11)
        delta=M[1,1]*M[2,2]-M[1,2]**2-M[9,2]**2
        if p==22002341824:
            assert delta<0
            print('negative external determinant at',p)
        else:
            assert delta>0
            # The coordinates 0 and 8 give two independent pivots of ker(M).
            # On their common coordinate complement check all leading minors.
            I=[i for i in range(16) if i not in (0,8)]
            for k in range(1,len(I)+1):
                assert Matrix([[M[i,j] for j in I[:k]] for i in I[:k]]).det()>0
            print('14 positive minors modulo kernel at',p)
    print('Exact outer transition PASS')
if __name__=='__main__':check()
