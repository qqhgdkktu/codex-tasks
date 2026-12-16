"""Integer graph-basis data and polynomial coefficients for all syndrome blocks."""
from math import gcd
from orbits import rows
from fractions import Fraction
if not __debug__: raise SystemExit('enable assertions')
I=range(3)
MON=tuple((i,k) for i in I for k in range(i,3))
def walsh(n,g,q):
    # q exact, H/E = signed probabilities
    t=1-4*Fraction(q)/3
    a,b=t.numerator,t.denominator
    assert 0<a<b
    N=1<<n
    adj=rows(n,g)
    L=[sum(((x&r).bit_count()%2)<<j for j,r in enumerate(adj)) for x in range(N)]
    T=[a**w*b**(n-w) for w in range(n+1)]
    H=[]
    for s in range(N):
        R=[T[(x|(L[x]^s)).bit_count()] for x in range(N)]
        for k in range(n):
            mask=1<<k
            for j in range(N):
                if j&mask:continue
                l=j^mask
                R[j],R[l]=R[j]+R[l],R[j]-R[l]
        H.append(R)
    E=(2*b)**n
    assert min(H[0])>0 and sum(H[0])==E
    return H,E

def data(H,s):
    p=H[0]
    h=H[s]
    J=[i for i in range(len(p)) if i<(i^s)]
    R={i:(p[i]+p[i^s],(h[i]+h[i^s],h[i]-h[i^s],p[i]-p[i^s])) for i in J}
    assert all(w>max(map(abs,A)) for w,A in R.values())
    for t in J:
        b=H[t]
        c=H[t^s]
        Z=[]
        for j in J:
            k=j^s
            d=(b[j]+b[k],c[j]+c[k],c[j]-c[k],b[j]-b[k])
            if not any(d):continue
            u,x=R[j^t]
            v,y=R[j]
            Z.append((u+v,x,y,d))
        yield t,Z

def mul(A,B):
    return tuple(A[i]*B[k] if i==k else A[i]*B[k]+A[k]*B[i] for i,k in MON)
def polynomial(a,x,y,d):
    # One j. Homogenized degree 2 D,S and degree 1 V_i.
    B=d[0]
    W=d[1:]
    gamma0=sum(z*z for z in d)
    gamma=[2*(B*B+w*w)-gamma0 for w in W]
    alpha=[2*(B*W[i]+W[(i+1)%3]*W[(i+2)%3]) for i in I]
    beta=[2*(B*W[i]-W[(i+1)%3]*W[(i+2)%3]) for i in I]
    X=[z*z for z in x]
    Y=[z*z for z in y]
    U=[a*a-X[k]-Y[k] for k in I]
    L=[U[k]+2*Y[k] for k in I]
    R=[U[k]+2*X[k] for k in I]
    z=[x[k]*y[k] for k in I]
    D=tuple(w-4*v for w,v in zip(mul(U,U),mul(X,Y)))
    S=tuple(v-w-t for v,w,t in zip(
        mul([1,1,1],[a*(U[k]*gamma0+2*z[k]*gamma[k]) for k in I]),
        mul(L,[x[k]*beta[k] for k in I]),
        mul(R,[y[k]*alpha[k] for k in I])))
    V=[]
    for i in I:
        v=[]
        for k in I:
            if k==i:p=z[k]*gamma0
            else:
                h=3-i-k
                p=z[k]*gamma[h]+x[i]*y[k]*alpha[h]-x[k]*y[i]*beta[h]
            v.append(a*(U[k]*gamma[i]+2*p)-L[k]*x[i]*alpha[i]-R[k]*y[i]*beta[i])
        V+=v
    return D,S,tuple(V)
def reduced(poly):
    D,S,V=poly
    f=gcd(*D,*S,*V)
    return tuple(t//f for t in D+S+V)
