"""S4133. Count points by norms and verify orders by Padé interpolation."""
from pathlib import Path
if not __debug__: raise RuntimeError("Enable assertions.")
from sage.all import QQ, GF, matrix, ZZ, PolynomialRing,prod
import csv
T=tuple(map(QQ,next(csv.reader((Path(__file__).resolve().parents[1]/'S4133.csv').open()))[1].split()))
def series(f,n,m):
    S=[1]
    assert f[0]%m==1
    for i in range(1,n):
        S.append(((f[i] if i<len(f) else 0)-sum(S[j]*S[i-j] for j in range(1,i)))*((m+1)//2)%m)
    return S
def padeker(S,n,p):
    return matrix(GF(p),[[S[i-j] for j in range((n-5)//2+1)] for i in range(n//2+1,n)]).right_kernel()
def square(mod,p):return pow(mod%p,(p-1)//2,p) in [0,1]
def check(p,size,orders):
    m=p*p
    aa=[int(a%m) for a in T]
    R=PolynomialRing(ZZ,'X')
    X=R.gen()
    f=prod(1+a*X for a in aa[1:])
    assert len(set(a%p for a in aa[1:])|{0})==6
    f0=[int(t%m) for t in f.list()]
    adm=[t for t in range(p)if all(square(1+t*a,p) for a in aa)]
    if p==139:
        assert len(set(square(a,p) for a in aa))==2
        assert adm==[0,12]
        print('admissible',adm,'coeff',aa,'f',f0)
    nonsq=next(d for d in range(2,p)if not square(d,p))
    chi={a:(0 if a==0 else (1 if square(a,p) else -1))for a in range(p)}
    n1=p+1+sum(chi[int(f(t))%p] for t in range(p))
    n2=p*p+1+sum(chi[int(prod((1+t*a)**2-nonsq*u*u*a*a for a in aa[1:]))%p] for u in range(p)for t in range(p))
    assert (n1*n1+n2)//2-p==size
    print('field',p,n1,n2,size)
    for v,n in orders.items():
        assert int(f(v))%p and square(int(f(v)),p)
        ff=[int(a)*pow(int(f(v)),-1,m)%m for a in f(X+v).list()]
        S=series(ff,max(n,61),m)
        k=padeker(S,n,p)
        assert k.dimension()==1
        for ell in ZZ(n).prime_divisors():
            assert padeker(S,n//int(ell),p).dimension()==0
        print(v,'Padé exact order',n)
        if p==139 and v==0:
            b=R([int(a/k.basis()[0][0])for a in k.basis()[0]])
            a=R([int(-z%p) for z in (b*R(S)).list()[:16]])
            h=a+b*R(S)
            E=R([int(h[j]//p%p) for j in range(n)])
            assert all(h[j]%p==0 for j in range(n))
            norm=a*a-b*b*R(ff)
            assert all(norm[j]%p==0 for j in range(n))
            c=int(norm[n]%p)
            print('a',a.list(),'b',b.list(),'norm',c)
            coords=tuple((-2*int((E*b)[n-j])*pow(c,-1,p))%p for j in (1,2))
            assert coords==(69,61) and c*coords[1]%p==101
            print('coords',coords,'obstruction',int(-2*(E*b)[28]%p))
check(127,14720,{0:920})
check(139,16800,{0:30,12:150})
