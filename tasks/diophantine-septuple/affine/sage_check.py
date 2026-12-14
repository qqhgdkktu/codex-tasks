"""Cross-check finite computations using Sage Jacobians and primitive relations.
Read the prescribed prime table, not the output of the search for primes.
"""
from verify import HERE, inputs
from sage.all import GF, ZZ, Zmod, PolynomialRing, HyperellipticCurve, prod
from sage.version import version
from math import gcd,lcm
from jet_sage import root, inverse
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def check_order(D,h):
    assert h>0 and not h*D
    assert all((h//int(q))*D for q in ZZ(h).prime_divisors())


def points(t,p,raw):
    F = GF(p)
    R = PolynomialRing(F,'z')
    z = R.gen()
    a = [F(v.numerator)/F(v.denominator) for v in t]
    assert len(set(a))==6
    ds = [x-a[-1] for x in a[:-1]]
    f = prod(1+x*z for x in ds)
    C = HyperellipticCurve(f)
    J = C.jacobian()(F)
    # Independent enumeration of the six homogeneous values up to a common class.
    nonsq = F.multiplicative_generator()
    found = set()
    for c in F:
        if any(all(((v+c)*s).is_square() for v in a) for s in [F.one(),nonsq]):
            found.add(-1 if not c+a[-1] else int(1/(c+a[-1])))
    assert 0 not in found
    assert {row[0] for row in raw} == found|{0} and len(raw)==len(found)+1
    assert raw[0][0]==0
    A = 2*J(C(0,1))
    h = raw[0][1]
    check_order(A,h)
    admissible = []
    for x,m,k in raw:
        B = J(0) if x==-1 else 2*J(C(x,f(x).sqrt()))
        check_order(B,m)
        if k is not None:
            assert 0<=k<=h//2 and k*A in (B,-B)
        elif h%m==0:
            # Only multiples of exact order m can work.
            assert all((h//m*i)*A not in (B,-B)
                       for i in range(1,m//2+1) if gcd(i,m)==1)
            continue
        admissible.append((x,A,B,lcm(h,m)))
    return admissible


def chart(pair,power):
    _,A,B,L=pair
    # Primitive relation t*A=s*B, modulo this prime power.
    # (s,t)=(1,k) or (k,1) with k a nonunit. Both signs of B are possible.
    A=(L//power)*A
    B=(L//power)*B
    first={(1,k) for k in range(power) if k*A in (B,-B)}
    other={(k,1) for k in range(power) if gcd(k,power)>1 and k*B in (A,-A)}
    return first|other


def separate(x,y):
    # The gcd suffices for the witnesses used here.
    g=gcd(x[3],y[3])
    return any(chart(x,int(l**e)).isdisjoint(chart(y,int(l**e))) for l,e in ZZ(g).factor())


def tangent(t,p,n):
    # Independent Padé certificate for section 6 of unbounded/extensions.tex.
    R = PolynomialRing(Zmod(p*p),'z')
    z = R.gen()
    B = R.base_ring()
    d = [v-t[-1] for v in t[:-1]]
    coeff = [int(B(v.numerator)/B(v.denominator)) for v in d]
    f=prod(1+c*z for c in coeff)
    F=GF(p)
    C=HyperellipticCurve(f.change_ring(F))
    J=C.jacobian()(F)
    check_order(J(C(0,1)),n)
    v=root(R,coeff,n)
    assert (v*v).truncate(n)==f.truncate(n)
    g=v.change_ring(F)
    X=g.parent().gen()
    a,b,u,w=X**n,g,X.parent().zero(),X.parent().one()
    while 2*b.degree()>n:
        q,r=a.quo_rem(b)
        a,b,u,w=b,r,w,u-q*w
    L=R([-int(c) for c in b.list()])
    M=R([int(c) for c in w.list()])
    assert 2*L.degree()<=n and 2*M.degree()+5<=n
    assert int(M[0])%p and int(L[0]+M[0])%p==0
    assert not (L+v*M).truncate(n).change_ring(F)
    norm=L*L-f*M*M
    c=int(norm[n])%p
    assert c and all(int(norm[i])%p==0 for i in range(n))
    w=(R([int(norm[i])//p for i in range(n)])*inverse(v,n)).truncate(n)
    return [int(w[n-i])*pow(c,-1,p)%p for i in (1,2)]


def main():
    print('SageMath',version)
    meta,ts=inputs()
    table=json.loads((HERE/'reductions.json').read_text())
    assert table.keys()==ts.keys()
    total=0
    for r in meta:
        key=r['id']
        p,q,n=[int(r[k]) for k in ('prime','aux','order')]
        data=table[key]
        t=ts[key]
        v=tangent(t,p,n)
        assert v==data['direction'] and v[1]==int(r['second'])!=0
        rs=data['reductions']
        rows=points(t,p,rs[str(p)])
        assert rows[0][0]==0
        if q:
            oth=points(t,q,rs[str(q)])
            assert oth[0][0]==0 and len(rows)>1
            for x in rows[1:]:
                for y in oth:
                    assert separate(x,y),(key,p,q,x[0],y[0])
                    total+=1
        else:
            assert len(rows)==1
        print(key,'p',p,'q',q,'n',n,'direction',v,flush=True)
    print('Sage check passed:',len(meta),'affine shapes,',total,'residue pairs separated.')


if __name__=='__main__':
    main()
