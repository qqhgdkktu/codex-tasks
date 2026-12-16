"""Exact scalar part of the removal lemma. Standard library only."""
from fractions import Fraction as F
def check(tau,a,beta):
    t,a,beta=map(F,(tau,a,beta))
    def f(x):
        return ((1-a)*(1-beta*x)*(1-t*x)
                +(1+beta)*x*x*(a*(1-t*x)-(t-x)))
    n=64
    minb=1
    for i in range(n):
        k=F(i,n)
        p,q,r,s=[f(k+F(j,3*n)) for j in range(4)]
        b,c=(18*q-9*r-5*p+2*s)/6,(18*r-9*q-5*s+2*p)/6
        assert p>0 and b>0 and c>0 and s>0
        assert 8*p+12*b+6*c+s==27*q and p+6*b+12*c+8*s==27*r
        minb=min(minb,p,b,c,s)
    print('tau',t,'alpha',a,'beta',beta,'Bernstein minimum',minb,'PASS')
def spectral(m,tau):
    m,tau=F(m),F(tau)
    h0,h1=F('.22139222157')*2/3,F('.22139222158')*2/3
    v=1-2*h1
    lower=h0**3+v*h0**2*m
    upper=(1-h0)**3-h0*v*(h0+v)*m
    assert (upper-lower)<tau*(upper+lower)
    print('m >=',m,'tau <=',tau,'PASS')
if __name__=='__main__':
    if not __debug__: raise RuntimeError("Run with assertions enabled")
    check('.99','.8','.5')
    check('.97','.8','1')
    spectral('0','.99')
    spectral('3/8','.97')
