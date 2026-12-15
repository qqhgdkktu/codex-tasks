"""Small reductions of nP+jS. The point at infinity always passes the sieve."""
from itertools import product
from math import isqrt,prod

if not __debug__:
    raise SystemExit("Assertions required")

def elliptic(p):
    assert p>11 and all(p%d for d in range(2,isqrt(p)+1))
    def check(W):
        if W is not None:
            x,y=W
            assert (y*y-(x+2673)*(x-972)*(x-1100))%p==0
        return W
    def add(U,V):
        if U is None or V is None:
            return U or V
        x,y=U
        X,Y=V
        if X==x and (Y+y)%p==0:
            return None
        if x==X:
            m=(3*x*x+1202*x-4469256)*pow(2*y,-1,p)%p
        else:
            m=(Y-y)*pow(X-x,-1,p)%p
        t=(m*m-601-x-X)%p
        return check((t,(m*(x-t)-y)%p))
    P=check((0,53460%p))
    S=check((1296%p,15876%p))
    shifts=[None,S,add(S,S)]
    assert shifts[2] is not None and add(S,shifts[2]) is None
    V=[None]
    W=P
    while W is not None:
        assert len(V)<=p+1+isqrt(4*p)
        V.append(W)
        W=add(W,P)
    return [[add(U,W) for U in V] for W in shifts]

def sieve():
    M=5040
    assert len(elliptic(181)[0])==51  # Also confirms infinite order with p=13.
    solutions=list(product(range(1,M,4),range(3)))
    for p in (19,23,29,31,43,53,61,67,79,83,89,107,113,431):
        T=elliptic(p)
        k=len(T[0])
        assert M%k==0
        sq={x*x%p for x in range(p)}
        def allowed(U):
            return U is None or U[0] in sq
        solutions=[(n,j) for n,j in solutions if allowed(T[j][n%k])]
        print(p,k,len(solutions))
    assert solutions==[(1,0)]
    print("survivor",solutions)

def signs():
    candidates=[prod(b**e for e,b in zip(m,[-1,2,3,5,7,11]))
                for m in product([0,1],repeat=6)]
    for p in (13,29,59,61,79):
        k=len(elliptic(p)[0])
        assert 2520%k==0 and pow(22,(p-1)//2,p)==1
        candidates=[d for d in candidates if pow(d,(p-1)//2,p)==1]
        print(p,k,len(candidates))
    assert set(candidates)=={1,22}
    print("rational representatives",candidates)

def at181():
    p=181
    T=elliptic(p)
    assert T[0][17]==T[2][0]
    sq={x*x%p for x in range(1,p)}
    assert all(a*pow(b,-1,p)%p in sq for a,b in [(-55,36),(-27,20),(5,9)])
    ok=[]
    for n in range(17):
        row=[W[n] for W in T]
        if None in row:
            assert n==0
            ok.append(n)
        elif all(W[0]*pow(1485,-1,p)%p in sq|{0} for W in row):
            ok.append(n)
    assert ok==[0,5,7,10,12]
    print("181, indices not excluded mod 17",ok)

if __name__=="__main__":
    sieve()
    signs()
    at181()
