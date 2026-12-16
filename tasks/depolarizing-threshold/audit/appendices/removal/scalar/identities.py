"""Finite rational identity checks behind the scalar reduction.

Each zero test uses more points in every variable than its degree after
clearing denominators. No matrix inequalities are inferred from point samples.
"""
from fractions import Fraction as Q
from itertools import product
if not __debug__: raise RuntimeError("Enable assertions")
alpha=Q(4,5)
for beta in (Q(1,2),Q(1)):
    # One atom whose weight is w.  Both identities are affine in w, with
    # identical constant terms, hence apply to the sum of matrix weights.
    for t,z,w in product([Q(i,5) for i in range(-4,5)], [Q(i,3) for i in range(-3,4)], [Q(0),Q(1)]):
        m1=w*t
        m2=w*t*t
        f0=w*(1-t)/2
        f1=w
        D=w-m2
        U=1-2*f0
        K=2*f0+alpha*D-(1+alpha)*f1
        E=(1+beta)/2+D/2-f1-beta*f0
        assert K==-m1-alpha*m2 and 2*E==(1+beta)*U-m1-m2
        # The following cleared equality has degrees <= 3 in t and <= 2 in z.
        assert (1+z*(D+beta*U))*(1-z*t)-(1+z)*w*(1-t)==(1+beta*z)*U*(1-z*t)-z*z*w*t*(1-t*t)
    # L,R commute. Divide by R and write x=L/R. The cleared identities
    # have degrees <= 3 in x.
    p=beta/(2+2*beta)
    b=1/(2*p)
    d=beta-b
    c=1+beta-b*d
    for x in map(Q,range(1,8)):
        S=x+1
        den=x*x+beta*x+(1+beta)
        assert den==(x+d)*(x+b)+c
        assert den==S*S+beta*S-2*x
        assert (1+beta)*S*S/2==(p*x+1-p)*den-p*(x-1)**2*(x+b)
    print("Rational polynomial identities PASS for beta",beta)
