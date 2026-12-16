"""Interpolate Laurent polynomials of degree at most 4 on nine exact unit phases."""
from arithmetic import *
def vary(X,r):
    a,b=X
    d=1-r+r*r
    m,n=1-r*r,2*r-r*r
    assert (m*m+n*n-m*n)==d*d
    A=d*a;B=d*b
    # Multiply the entire |111> branch in the second triple by the unit phase
    # (1+r w)/(1+r w^2) = (m+n w)/d. The overall scale d is irrelevant.
    A[7::8]=m*a[7::8]-n*b[7::8]
    B[7::8]=n*a[7::8]+(m-n)*b[7::8]
    return (A,B),d
def check(I):
    X=state(I);H,T=cuts(X);N=norm(X)
    for r in range(9):
        Y,d=vary(X,r);h,t=cuts(Y)
        assert N*d*d==norm(Y) and h==H
        for s,L in T.items():
            if len(L)<=4:
                assert t[s]==tuple(n*d**(2*k+2) for k,n in enumerate(L))
    print('All 31 purities and all one- and two-site spectra at nine rational unit phases PASS',I)
if __name__=='__main__':
    check((35,4,8,-16,2))
    check((4,1,1,-2,1))
