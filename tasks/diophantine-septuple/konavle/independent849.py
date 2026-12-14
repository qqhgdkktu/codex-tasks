"""Cross-check 849 with *another* tangent scaling.

No Hilbert-symbol function. At odd places use the tame formula. At
dyadic places enumerate primitive solutions of the conic in two charts.
Shares the field arithmetic and point witnesses with verify849.py.
"""
from pathlib import Path
import json
from sage.all import AA, QQ, ZZ, NumberField, PolynomialRing, prod

if not __debug__:
    raise SystemExit("Assertions required.")
j = json.loads(Path(__file__).with_name("certificate849.json").read_bytes())
K = NumberField(PolynomialRing(QQ,"z")([360432,-26352,-46356,6432,-668,40,51,-2,1]),"h")
h = K.gen()
beta = K([152340910428,33831464544,-10930867340,-314795620,-364500149,
          -86930054,-2240032,-1519082])/4529280444
assert beta.minpoly().list() == [QQ(a)/2704 for a in
    (256,-2816,-1184,17200,47617,85798,37057,-8,2704)]
D = 1-beta
A = -48*(beta+2)*D
B = (A*A+39*(24*beta*D)**2)/4
assert B == 48*(129*beta**2+48*beta+48)*D**2
c,d = K(j["c"]),K(j["d"])
assert c.norm()==645529 and d.norm()==1
assert all(f(c)>0 and f(d)>0 for f in K.embeddings(AA))
assert K.signature()==(4,2)
u = K([584933316153428880,121845987499540608,-40939770148218624,-1082977200745164,
       -1388846574355240,-325934157778086,-8958076951380,-5766714346822])/321605712
a,b,l = [K(x)/u for x in j["line"]]
# Intersect the line with the conic by substitution.
p = PolynomialRing(K,"s").gen()
q = (b*p+l)**2-a*a*(d*p**2+A*p+B/d)
assert q.degree()==2 and q.discriminant()==0
S = set(K.primes_above(2)+K.primes_above(3)+K.primes_above(13)+[K.ideal(c)])
assert len(S)==10 and all(P.is_prime() for P in S)
for x in [c,d,B,A**2-4*B]:
    assert all(P in S for P,m in K.ideal(x).factor())
assert all(P in S or m>=0 for P,m in K.ideal(A).factor())
for P,m in K.ideal([a,b,l]).factor():
    if P not in S:
        assert P.norm()==19 and P.residue_field()(c).is_square()


def two(P,v,w):
    # Work to 2e+1 digits. Nonexistence modulo this power suffices for
    # a negative sign. For a positive answer insist on a strict Hensel test.
    pi = next(g for g in P.basis() if v(g)==1)
    e = int(v(K(2)))
    n = 2*e+1
    assert P.norm()==2 and v(pi)==1 and v(c)==0
    w = w/pi**(2*(v(w)//2))
    powers = [pi**i for i in range(n)]
    def red(t):
        y = K(0)
        for i,t0 in enumerate(powers):
            if v(t-y)==i:
                y += t0
        assert v(t-y)>=n
        return y
    reps = [K(0)]
    for t in powers:
        reps += [x+t for x in reps]
    assert len(set(reps))==2**n
    sq = {}
    for x in reps:
        sq.setdefault(red(x*x),[]).append(x)
    w0,c0 = red(w),red(c)
    count = 0
    lift = False
    for r,vals in sq.items():
        # Either y=1, or x=1 with y nonunit. Both cannot be nonunits.
        for first in (True,False):
            if not first and v(r)==0:
                continue
            zs = sq.get(red(w0*r+c0 if first else w0+c0*r),[])
            count += len(vals)*len(zs)
            if zs:
                x,y = (vals[0],K(1)) if first else (K(1),vals[0])
                err = v(zs[0]**2-w*x*x-c*y*y)
                assert err>=n
                lift |= err>2*min(v(2*w*x),v(2*c*y))
    print("e",e,"digits",n,"primitive classes",count)
    assert lift or count==0
    return 1 if lift else -1


neg = []
for name,t in (("test",c),("aux",d)):
    todo = S.copy()
    for i,r in enumerate(j[name]):
        p0,gen = r["prime"]
        P = K.ideal(p0,K(gen))
        todo.remove(P)
        v = lambda y: K(y).valuation(P)
        x,z = K(r["t"]),K(r["Z"])
        g = t*x**4+A*x**2+B/t
        assert z and g and v(1-g/z**2)>2*v(2)
        if name=="test":
            continue
        # Refine every square-root approximation, including those of negative order.
        z = (z+g/z)/2
        w = (a*z+l)+x**2*b
        assert w and v(1-g/z**2)>2*v(2)
        assert v(a*z/w)+v(1-g/z**2)>3*v(2)
        if p0==2:
            sign = two(P,v,w)
        else:
            k = P.residue_field()
            f = (-1)**int(v(w)*v(c)%2)*w**v(c)/c**v(w)
            assert v(f)==0
            sign = 1 if k(f)**((P.norm()-1)//2)==k(1) else -1
        if sign==-1:
            neg.append((i,int(P.norm())))
    assert not todo
print("Negative signs (index, residue cardinality)",neg)
assert neg==[(1,2),(2,2),(9,645529)]
print("PASS: alternate product -1.")
