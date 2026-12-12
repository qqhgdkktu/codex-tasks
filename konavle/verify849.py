"""An all-place obstruction to the Kummer class for word 32, label 849.

Only certificate849.json is needed. Use SageMath's Python with assertions.
The optional positional argument is the archive for revision 14. Its JSON
files are used to recover the target, with no imported executable code.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
from json import loads
from sage.all import AA, GF, QQ, ZZ, Infinity, NumberField, PolynomialRing, pari, prod

if not __debug__:
    raise SystemExit("Assertions required.")
BASE = Path(__file__).resolve().parent
cli = ArgumentParser(description=__doc__)
cli.add_argument("archive", nargs="?", type=Path)
cli.add_argument("--certificate", type=Path, default=BASE / "certificate849.json")
args = cli.parse_args()
raw = args.certificate.read_bytes()
data = loads(raw)
print("Certificate SHA-256", sha256(raw).hexdigest())
assert [data[k] for k in ("mask","word","selector")] == [849,32,132224]
T = PolynomialRing(QQ, "t")
g = T([360432,-26352,-46356,6432,-668,40,51,-2,1])
h = T([256,-2816,-1184,17200,47617,85798,37057,-8,2704])
assert g.is_irreducible() and h.change_ring(GF(83)).is_irreducible()
K = NumberField(g, "theta")
theta = K.gen()
nf = K.pari_nf()
beta = K([152340910428,33831464544,-10930867340,-314795620,-364500149,
          -86930054,-2240032,-1519082])/4529280444
assert h(beta) == 0
D = 1-beta
H = 3*(129*beta**2+48*beta+48)
A = -48*(beta+2)*D
B = 16*H*D**2
Bp = A**2-4*B
assert Bp == -39*(24*beta*D)**2 != 0
assert K.signature() == (4,2) and not H.is_square()


def elem(a):
    assert len(a) == 8
    return K(list(map(QQ,a)))


c, d = (elem(data[t]) for t in ("c","d"))
assert 321605712*c == K([-26570538995405492664,3362940129275157780,
    3846814069456839732,-736151169751408824,-1534100029729132,
    10944392027524437,-3839218914038502,118908696185219])
assert 321605712*d == K([1465570026698348952,197192724799727412,
    -247585006581586248,-16005086608483584,8759431410449498,
    -286190216964219,64945012370112,43736377820759])
assert K.ideal(c).is_prime() and c.norm() == 645529
assert K.ideal(d) == K.ideal(1)
assert all(s(x)>0 for s in K.embeddings(AA) for x in (d,c))
assert all(not x.is_square() for x in [c,B/c,H*c,d,B/d])
if args.archive:
    assert sha256(args.archive.read_bytes()).hexdigest() == (
        "8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041")
    with ZipFile(args.archive) as ar:
        def read(name):
            return loads(ar.read(name+".json"))
        ctx = read("data/konavle_twist_basis")
        corr = read("konavle_full2_field")["correction_generators"]
        sol = read("konavle_all6_full2_solve")["records"]
        univ = read("data/konavle_selmer_pairing")["universal_basis"]
    assert T(list(map(QQ,ctx["field_coefficients"]))) == g
    assert elem(ctx["beta_coefficients"]) == beta
    basis = next(r["basis"] for r in sol if r["mask"]==849)
    assert len(basis) == 7 and len(basis[5]) == 29
    assert sum(x<<j for j,x in enumerate(basis[5])) == 132224*256
    assert c == prod(elem(a) for j,a in enumerate(corr) if 132224 >> j & 1)
    assert d == elem(univ[2]["d"]) and (c/elem(univ[4]["d"])).is_square()
    print("Revision 14 matches: word 32, selector 132224, universal codes 16 and 4.")


def support(u):
    return {P for P,m in K.ideal(u).factor() if m}


def places(t):
    return (support(2) | support(t) | support(B/t) | support(Bp)
            | {P for P,m in K.ideal(A).factor() if m < 0})


S = places(c)
assert S == places(d) and sorted(P.norm() for P in S) == [
    2,2,2,3,3,9,13,169,371293,645529]
ell = list(map(elem, data["line"]))
a,b,l = ell
# Dual conic. The indicated line is tangent at a rational point.
assert a != 0 and d*l**2-A*b*l+B/d*b**2 == (B-A**2/4)*a**2
I = K.ideal(ell)
assert I.norm() == QQ(902984576)/3
extra = [(P,m) for P,m in I.factor() if P not in S]
assert len(extra) == 1
q,m = extra[0]
assert q.norm()==19 and m==1 and q.residue_field()(theta)==5
assert q.residue_field()(c)==4
print("Extra content at norm 19: c reduces to 4, a square.")
orders = [13,3,22,-1,5,0,0,0,2,0]
conics = [(2,28,46,67,3,1,15),(2,100,34,101,2,1,11),
          (4,336,2015,2031,9,1,56)]


def check_two(i,P,f):
    e,two,fw,cc,x,y,z = conics[i]
    pi = [(theta+2)/4, theta+1, (theta**2-2)/4][i]
    v = lambda u: K(u).valuation(P) if u else Infinity
    assert v(pi)==1 and P.norm()==2 and v(2)==e
    n = 2*e+3
    def rep(k):
        assert 0 <= k < 2**n
        return sum((pi**j for j in range(n) if k >> j & 1),K(0))
    u = f/pi**(2*(v(f)//2))
    assert min(v(2-rep(two)),v(u-rep(fw)),v(c-rep(cc))) >= n
    assert v(c)==0 and v(rep(y))==0
    assert v(rep(z)**2-u*rep(x)**2-c*rep(y)**2) >= n
    return u


def records(block):
    remaining = set(S)
    for rec in data[block]:
        p,gen = rec["prime"]
        P = K.ideal(p,elem(gen))
        assert P in remaining and P.smallest_integer()==p
        remaining.remove(P)
        yield P,elem(rec["t"]),elem(rec["Z"])
    assert not remaining


for block,t in [("test",c),("aux",d)]:
    signs = []
    for i,(P,x,z) in enumerate(records(block)):
        v = lambda u: K(u).valuation(P) if u else Infinity
        G = t*x**4+A*x**2+B/t
        assert z and G
        if block=="aux" and P.norm()==371293:
            # One rational Newton step, then a fresh Hensel test.
            z = (z+G/z)/2
        r,m = v(z*z-G),v(2*z)
        assert z and r > 2*m
        if block=="test":
            continue
        f = a*z+b*x**2+l
        margin = v(a)+r-m-v(f)-2*v(2)
        assert f and margin>0 and v(f)==orders[i]
        u = check_two(i,P,f) if v(2) else f
        s = int(nf.nfhilbert(pari(u),pari(c),P.pari_prime()))
        if v(c):
            F = P.residue_field()
            assert P.norm()==645529 and v(c)==1 and v(f)==0
            assert F(f)==404773 and F(f)==F(264850)**2
        if P.norm()==3:
            assert P.residue_field()(c) == (2 if i==3 else 1)
        signs.append(s)
        print("norm",P.norm(),"order",v(f),"margin",margin,"symbol",s)
    print(block,"finite lifts",len(data[block]))
assert signs == [1,1,1,-1,1,1,1,1,1,1] and prod(signs)==-1
print("PASS: product -1, only negative symbol at norm 3 with residue c = 2.")
