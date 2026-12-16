"""Strict spectator bound for one and two sites at q3, using a single affine line.
Arb enclosures, dyadic subdivision, tensor-product quadratic Bernstein controls.
"""
from strong import R,M,eye,mat,arr,kron,col,T,phi,q,ctx,np,product,time,start
from functools import lru_cache
def point(n,t,y):
    if n==1:
        d=M(2,1,[1,0]);N=M(2,1,[0,1])
    else:
        d=M(4,1,[1,0,0,t]);N=M([[0,0,-t],[1,0,0],[0,1,0],[0,0,1]])
    x=R(y)**2
    rho=phi(d*T(d))
    B=kron(rho,eye(2**n))*(1-x)+kron(eye(2**n),rho)*x
    A=(T(N)*N)*(R(499)/1000+(x-R(1)/2)*7/20)
    C=mat(np.hstack([arr(col(phi(M(2**n,1,v)*T(d)))) for v in T(N).tolist()]))*y
    return mat(np.block([[arr(A),arr(T(C))],[arr(C),arr(B)]]))
def pd(A):
    try:B=mat(np.linalg.inv(np.linalg.cholesky(np.array(A.tolist(),float))))
    except np.linalg.LinAlgError:return False
    H=(B*A*T(B)).tolist()
    return all(row[i]>sum(abs(x) for j,x in enumerate(row) if i!=j) for i,row in enumerate(H))
def degree(F):
    a=F(0);b=F(1);c=F(-1)
    return a,(b-c)/2,(b+c)/2-a
def main(n):
    raw=[degree(lambda t:point(n,t,y)) for y in [0,1,-1]]
    cols=[degree(lambda y:raw[y if y>=0 else 2][i]) for i in range(3)]
    def weights(a,b):return (1,(R(a)+R(b))/2,R(a)*R(b))
    @lru_cache(None)
    def row(t,r):
        return [sum((A*w for A,w in zip(c,weights(t,r))),M(c[0].nrows(),c[0].ncols())) for c in zip(*cols)]
    @lru_cache(None)
    def good(t,r,a,b):
        A,B,C=row(t,r)
        _,g,h=weights(a,b)
        return pd(A+B*g+C*h)
    def keys(a,b):return [(a,a),(b,b),(a,b)] if a!=b else [(a,a)]
    def cover(l,r,a,b,k):
        if all(good(t,u,y,v) for (t,u),(y,v) in product(keys(l,r),keys(a,b))):return 1,k
        assert k<30
        if n>1 and k%2==1:
            m=(l+r)/2;x=cover(l,m,a,b,k+1);y=cover(m,r,a,b,k+1)
        else:
            m=(a+b)/2;x=cover(l,r,a,m,k+1);y=cover(l,r,m,b,k+1)
        return x[0]+y[0],max(x[1],y[1])
    print(n,cover(0,n-1,0,1,0),good.cache_info(),round(time.time()-start,3),flush=True)
if __name__=='__main__':
    for n in (1,2):main(n)
    print('AFFINE BOUNDS PASS')
