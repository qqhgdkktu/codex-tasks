"""Verify the single-pair identities by polynomial interpolation over Q.

The 16 x 16 Sylvester and right-multiplication matrices have bidegree
at most (2,2) in channel t and Schmidt ratio s. Their determinants
have bidegree <= (32,32) and adjugates <= (30,30). Each restricted C
has bidegree <= (2,2). All proposed restricted entries, including the
third basis vector's squared norm, have numerators and denominators
of degree at most eight in each variable after clearing (1+s²)^2.
Thus the cross-products to check have degree at most 42 per variable.
"""
from flint import fmpq as Q, fmpq_mat as M
if not __debug__: raise SystemExit("Use assertions")
def diag(xs):
    return M([[x if i==j else 0 for j in range(len(xs))] for i,x in enumerate(xs)])
def check(t,s):
    a,b=(1+t)/2,(1-t)/2
    r=(1+t*t)/2
    n=1+s*s
    g,c=(1-s*s)/n,2*s/n
    delta=r*r-t*t*g*g-t**4*c*c
    d=[1,0,0,s]
    def channel(x):
        A=[[u*v for v in d] for u in x]
        for k in (1,2):
            A=[[t*A[i][j] if (i^j)&k else a*A[i][j]+b*A[i^k][j^k] for j in range(4)] for i in range(4)]
        return A
    R=channel(d)
    m=list(range(4))
    ij=[(i,j) for i in m for j in m]
    B=M([[R[j][l] if i==k else 0 for k,l in ij] for i,j in ij])
    A=B+M([[R[i][k] if j==l else 0 for k,l in ij] for i,j in ij])
    C=M([M(channel(v)).entries() for v in [[0,1,0,0],[0,0,1,0],[-s,0,0,1]]]).transpose()
    F=C.transpose()*A.solve(C)
    G=C.transpose()*B.solve(C)
    fe=t*t-t*t*(1-t*t)**2*g*g/((1+t*t)*(1-t*t+4*t*t*c*c))
    go=t*t*(2*a*a*(r-t*g*g-t*t*c*c)/delta+b/a)
    ge=(r*(t*t*c*c+t**4*g*g+t**4)-2*t**5)/delta
    assert F==diag([t*t,t*t,n*fe])
    assert G==diag([go,go,n*ge])
    if not s: assert go==t*t/a and ge==go*go
    if s==1:
        assert ge==go==t*t*((1+t)**2/(1+3*t*t)+(1-t)/(1+t))
        assert 1-ge/t==(1-t)**2*(1+t+2*t*t)/((1+t)*(1+3*t*t))
def radius():
    lo=Q(22139222157712458061741315580171,10**32)
    hi=lo+Q(1,10**32)
    h=2*lo/3
    t=1-2*h
    assert (1-4*hi/3)>0 and t*t<Q(1,2)
    assert ((1-h)/h)**5<81**2
    # (sqrt(1-t²)-t)/sqrt(2) >= 1/2-t² for 0<t²<=1/2
    assert Q(1,2)-t*t>Q(81,25000)
    # Two maximally entangled pairs and a single qubit
    assert (Q(1,2)-t*t)**2*((1-t*t)/4)**2*h*4300**2 > (1-h)**5
if __name__=='__main__':
    for i in range(1,44):
        for j in range(43): check(Q(i,44),Q(j,42))
    radius()
    print('PASS 43 x 43 exact interpolation grid, Bell endpoint and radii 1/25000, 1/4300')
