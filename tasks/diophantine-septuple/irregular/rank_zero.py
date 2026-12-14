"""Two rank-zero curves. Interval evaluation uses a proven elementary tail bound.
Run with sage -python rank_zero.py. No lookup of ranks or BSD assumption.
"""
from math import gcd
from sage.all import QQ, EllipticCurve, RealIntervalField, prime_range
from pivots import check,params

def rank_zero(row,N,M,low,high,tail_max,expected):
    s,L,p,q,r=map(QQ,params(*row))
    E=EllipticCurve([0,s+1/s,0,1,0])
    curve=E.minimal_model()
    check(curve.conductor()==N and curve.root_number()==1)
    F=RealIntervalField(112)
    z=(-2*F.pi()/F(N).sqrt()).exp()
    an=curve.anlist(M,python_ints=True)
    check(len(an)==M+1 and an[1]==1 and 0<z<1)
    b=F(0)
    for n in range(M,0,-1):
        b=(b+F(an[n])/n)*z
    b*=2
    tail=4*z**(M+1)/(1-z)
    check(b>QQ(low) and b<QQ(high) and tail<QQ(tail_max) and b>tail)
    pts=E.torsion_points()
    check(len(set(pts))==16 and all((16*P).is_zero()for P in pts))
    # Rational torsion injects at good odd primes. Take gcd of point counts.
    g=0
    reductions=[]
    for ell in prime_range(3,300):
        if N%ell==0:
            continue
        size=int(curve.reduction(ell).cardinality())
        g=gcd(g,size)
        reductions.append((int(ell),size))
        if g==16:
            break
    check(g==16)
    values=set()
    for P in pts:
        if P.is_zero():
            continue
        u=(P[0]*L-1)/p
        if all((1+u*x).is_square() for x in [p,q,r]):
            values.add(u)
    check(values=={0,QQ(expected)})
    print("row",row,"conductor",N,"root number +1")
    print("partial sum",b,"tail <=",tail)
    print("good reductions",reductions,"torsion size",g)
    print("all compatible values",sorted(values))

if __name__=="__main__":
    rank_zero((7,24,2,5),110670,2000,"6854/1000","6855/1000","1/100000000000000","-20/21")
    rank_zero((720,1519,21,41),477491580510,2000000,"15835/1000","15836/1000","6/1000","-861/620")
