"""Verify the standalone local-global obstruction on the three quartics for 4096.

Run with SageMath's Python 3, with assertions enabled. The only necessary
input is certificate.json. Pass --quartics ../families/quartics.json to
also compare the three target polynomials with the earlier five-equation file.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from sage.all import AA, Infinity, QQ
from sage.all import GF, NumberField, PolynomialRing, ZZ, matrix, pari, vector
from sage.version import version

if not __debug__:
    raise SystemExit("Run without -O. This verifier uses assertions.")
HERE = Path(__file__).resolve().parent
parser = ArgumentParser(description=__doc__)
parser.add_argument("--quartics", type=Path)
parser.add_argument("--certificate", type=Path, default=HERE / "certificate.json")
args = parser.parse_args()
raw = args.certificate.read_bytes()
data = json.loads(raw)
print("SageMath", version, "  PARI", ".".join(map(str, pari.version())))
print("SHA256", sha256(raw).hexdigest())
R = PolynomialRing(QQ, "t")
field_poly = R([360432,-26352,-46356,6432,-668,40,51,-2,1])
psi = R([256,-2816,-1184,17200,47617,85798,37057,-8,2704])
assert R(data["K"]) == field_poly and R(data["Psi"]) == psi
assert field_poly.is_irreducible() and psi.change_ring(GF(83)).is_irreducible()
K = NumberField(field_poly, "theta")
theta = K.gen()
nf = K.pari_nf()


def elem(coeffs):
    assert len(coeffs) == 8
    return K(list(map(QQ, coeffs)))


beta = elem(data["beta"])
assert psi(beta) == 0
assert 4529280444*beta == elem([152340910428,33831464544,-10930867340,
    -314795620,-364500149,-86930054,-2240032,-1519082])
D = K(1)/25-beta
H = 3*(129*beta**2+48*beta+48)
lam = -6*(beta+2)
a, A, B = 8*D, 8*D*lam, 16*H*D**2
Bp = A**2-4*B
assert Bp == -39*(24*beta*D)**2 != 0
assert K.signature() == (4,2) and H.norm() == QQ(2)**20 * 3**26 * 645529 / 13**4
assert not H.is_square()
roots = sorted(field_poly.roots(AA,multiplicities=False))
embeddings = [K.hom([r],AA) for r in roots]
assert len(embeddings) == 4
words = (80,32,112)
selectors = (3904,132224,134080)
codes = (12,16,28)
scaled = [
    [-2019593046342125376,95456597590457136,307634055397257132,-32468378805266640,
     -3729762402946134,701926909749072,-231156837370086,-11866998812460],
    [-26570538995405492664,3362940129275157780,3846814069456839732,-736151169751408824,
     -1534100029729132,10944392027524437,-3839218914038502,118908696185219],
    [-3589477554481524936,-760476116089449324,252939784434353064,8633565522466812,
     8183248980514994,1987407485319255,59710585297404,33463154387681],
]
coeff = [elem(s)/321605712 for s in scaled]
assert (coeff[0]*coeff[1]/coeff[2]).is_square()
assert [c.norm() for c in coeff] == [1,645529,645529]
assert [K.ideal(c).is_integral() for c in coeff] == [True]*3
assert K.ideal(coeff[1]) == K.ideal(coeff[2]) and K.ideal(coeff[1]).is_prime()
if args.quartics:
    previous = json.loads(args.quartics.read_bytes())
    assert previous["Psi"] == data["Psi"]
    old = [r for r in previous["quartics"] if r["mask"] == 4096]
    assert len(old) == 3 and all(t["quartic"] in old for t in data["targets"])
    print("Match to previous quartics.json confirmed.")
print("SageMath field check: 8 dimensions, four real places, coefficient norms 1, 645529, 645529.")

# Compute support as places, not just as rational primes.
def support(nonzero, integral):
    places = set()
    for b in nonzero:
        assert b
        places.update(P for P,t in K.ideal(b).factor() if t)
    for b in integral:
        if b:
            places.update(P for P,t in K.ideal(b).factor() if t < 0)
    return places


def val(x,P):
    return x.valuation(P) if x else Infinity


def inputs(rows, places):
    remaining = set(places)
    for rec in rows:
        P = K.ideal(list(map(elem,rec["prime"])))
        assert P in remaining and P.is_prime()
        remaining.remove(P)
        yield P,elem(rec["t"]),elem(rec["Z"])
    assert not remaining


def root_bound(P,z,g):
    assert z and g
    r = val(z*z-g,P)
    m = val(2*z,P)
    assert r > 2*m
    return r-m


def local_bit(P,F,c):
    # A short representative with a square quotient keeps the PARI call small.
    if P.smallest_integer() == 2:
        assert P.norm() == 2
        pi = K(nf.nfbasistoalg(P.pari_prime()[1]))
        assert val(pi,P) == 1
        e = val(K(2),P)
        m = val(F,P)
        unit = F/pi**m
        r = K(0)
        for j in range(2*e+1):
            if val(unit-r,P) == j:
                r += pi**j
        assert val(unit-r,P) > 2*e
        F = r*pi**(m%2)
    return int(nf.nfhilbert(pari(F),pari(c),P.pari_prime()) == -1)


def fnorm(F, u):
    """Norm from the residue field to its prime subfield."""
    return int(F(u)**((F.order()-1)//(F.characteristic()-1)))


def characteristic(P):
    return int(P.smallest_integer())


# All target quartics in the chart Y = 1. Verify the support and
# normalize the root test by z^2, allowing negative orders.
targets = []
for i,rec in enumerate(data["targets"]):
    row = rec["quartic"]
    assert row["mask"] == 4096 and row["word"] == words[i] and row["code"] == codes[i]
    assert row["v0"] == "1/25"
    assert row["correction_bits"] == [j for j in range(21) if selectors[i] >> j & 1]
    c, aa, k = [R(list(map(QQ,row[key])))(beta) for key in ["X4","X2Y2","Y4"]]
    assert c == coeff[i] and aa == A and c*k == B
    assert all(not x.is_square() for x in [c,k,H*c])
    assert all(s(c) > 0 for s in embeddings)
    places = support([K(2),c,k,Bp],[A])
    assert len(places) == 16
    for P,t,z in inputs(rec["local"],places):
        g = c*t**4+A*t*t+k
        assert root_bound(P,z,g) > val(2*z,P)
        assert val(g/z**2-1,P) > 2*val(K(2),P)
    print("Target",words[i],"finite witnesses",len(places),"four real points, both axes excluded.")
    targets.append(places)
assert len(targets) == 3 and targets[0] == targets[1] == targets[2]
assert sorted(map(characteristic,targets[0])) == [2]*3+[3]*3+[5]*3+[13]*3+[19]*2+[379,645529]
for P in K.primes_above(5):
    F = P.residue_field("u")
    if F(theta)**2+2 == 0:
        assert F.order() == 25 and [fnorm(F,x) for x in coeff+[H]] == [4,3,3,4]
        break
else:
    raise ValueError("Missing second quadratic factor at 5.")


# Witnesses use low-order binary digits in a uniformizer, not integers
# interpreted in K. The last column is the exact order of the error.
conics = [
    [[(2,1,17,7),(1,1,4,8),(1,1,8,9)],
     [(1,0,3,10),(1,0,3,10),(1,0,3,10)],
     [(3,1,20,11),(7,1,36,15),(0,1,43,12)]],
    [[(2,1,1,8),(1,1,8,7),(1,1,12,7)],
     [(1,2,11,7),(1,3,2,9),(1,1,0,7)],
     [(9,1,6,11),(1,5,22,11),(0,1,43,12)]],
]
digits_c = [[13,67,83],[25,101,29],[1439,2031,1893]]
digits_w = [[39,77,1555],[55,9,59]]


def check_two(i,j,P,w):
    pi = [(theta+2)/4,theta+1,(theta**2-2)/4][j]
    e, m = val(K(2),P), val(w,P)
    assert e == [2,2,4][j] and val(pi,P) == 1 and P.norm() == 2 and m % 2 == 0
    n = 2*e+3
    w0 = w/pi**m

    def decode(v):
        return sum((pi**s for s in range(n) if v >> s & 1), K(0))

    assert val(K(2)-decode([28,100,336][j]),P) >= n
    assert val(w0-decode(digits_w[i][j]),P) >= n
    for l,c in enumerate(coeff):
        assert val(c-decode(digits_c[j][l]),P) >= n
        u,v,t,err = conics[i][j][l]
        x,y,z = map(decode,[u,v,t])
        assert min(val(w0*x,P),val(c*y,P)) == 0
        assert val(z*z-w0*x*x-c*y*y,P) == err >= n
    return [r[3] for r in conics[i][j]]


expected_orders = [
    [24,8,20,5,8,2,1,0,0,0,0,0,0,0,0,2,0,0,0,0,0],
    [16,10,30,6,6,3,-2,-2,-1,0,1,0,4,0,2,0,0,0],
]
odd_norms = [
    {3: (3,[1,1,1]), 6: (25,[3,2,1])},
    {5: (9,[1,1,1]), 8: (625,[3,4,3]), 10: (169,[3,3,10])},
]


def verify_curve(i,row):
    assert (row["word"],row["packed"]) == [(2,436743374),(4,463471648)][i]
    d,h,b0,b1,X0,Y0,X1,Y1 = [elem(row["aux"][key]) for key in
                              ["d","h","b0","b1","X0","Y0","X1","Y1"]]
    alpha, eta = b0-lam*b1, H*b1-lam*b0
    assert d*h*alpha*b1 and H-lam**2 == 351*beta**2
    assert b0**2-H*b1**2 == d*h**2
    assert X0**2-d*Y0**2 == -a*b1 and X1**2+39*d*Y1**2 == alpha*d
    M1 = matrix(K, [[b0,H*b1,0,0],[H*b1,H*b0,0,0],[0,0,-d,0],[0,0,0,A]])
    M2 = matrix(K, [[b1,b0,0,0],[b0,H*b1,0,0],[0,0,0,0],[0,0,0,a]])
    Mc = M1-lam*M2
    T = PolynomialRing(K, "s")
    s = T.gen()
    assert (M1-s*M2).determinant() == -d**2*h**2*(H-s**2)*(A-a*s)
    V0, V1 = Y0/h, Y1/(3*beta*h)
    P0 = vector(K, [(X0-b0*V0)/b1,V0,0,1])
    P1 = vector(K, [(X1-eta*V1)/alpha,V1,1,0])
    rho0, rho1 = map(elem, row["scales"])
    ell0 = rho0*(P0*M2)
    ell1 = rho1*(P1*Mc)
    assert M2.rank() == Mc.rank() == 3 and rho0*rho1
    assert P0*M2*P0 == P1*Mc*P1 == 0
    assert ell0[3] == a*rho0 and ell1[2] == -d*rho1

    # A chart of the cone with vertex Z. Its remaining equation is Z^2 = q(s).
    direction = vector(T, [1,s,0,0])
    chart = (direction*Mc*direction)*P1 - 2*(direction*Mc*P1)*direction
    q = -(chart*M2*chart)/a
    assert chart*Mc*chart == 0 and chart[3] == 0
    assert q.degree() == 4 and q.is_squarefree()
    u,v,w,_ = chart
    x = d*w**2
    y = d*h*w*(u**2-H*v**2)
    assert y**2 == x*((x-A*q)**2-4*B*q**2)
    line0, line1 = chart*ell0, chart*ell1
    assert line1 == -2*rho1*(direction*Mc*P1)**2
    S = support([K(2*3*13),D,d,h,H,beta]+coeff, M1.list()+M2.list()+Mc.list())
    extras = [[89,9011,196043,1137403,16186897],[6101,375106572521]][i]
    assert targets[0] <= S and sorted(map(characteristic,S-targets[0])) == extras
    assert len(S) == len(expected_orders[i])
    label = "AB"[i]
    print("Curve",label,"finite places",len(S))
    for j,line in enumerate((ell0,ell1)):
        content = K.ideal([entry for entry in line if entry])
        assert all(P in S for P,t in content.factor() if t)
        assert content.norm() == [[3*5**10,5**2],[2**2*3*13**2*19,3]][i][j]
        print("Plane",j,"content norm",content.norm())
    # Real points in the diagonalized coordinates. For curve A set
    # (W,Z)=(1,0), for curve B set (W,Z)=(0,1).
    for emb,signs in zip(embeddings,row["real"],strict=True):
        gamma = emb(H).sqrt()
        plus,minus = emb(b0)+emb(b1)*gamma,emb(b0)-emb(b1)*gamma
        assert [int(r>0) for r in (emb(d),plus,minus)] == signs
        W,Z = [(1,0),(0,1)][i]
        for pm,y0 in [(1,plus),(-1,minus)]:
            assert (emb(d)*W**2-(emb(A)+pm*emb(a)*gamma)*Z**2)*y0 > 0
    print("All four real embeddings checked.")
    parities = [0,0,0]
    places5 = set()
    print("index prime residue_degree order_f margin bits_in_order_80_32_112")
    for j,(P,t,z) in enumerate(inputs(row["finite"],S)):
        error = root_bound(P,z,q(t))
        L0, L1 = line0(t)+ell0[3]*z, line1(t)
        assert L0*L1
        margin = error+val(ell0[3],P)-val(L0,P)-2*val(K(2),P)
        assert margin > 0
        w = L0*L1/z**2
        p = characteristic(P)
        assert val(w,P) == expected_orders[i][j]
        assert [val(c,P) for c in coeff] == ([0,1,1] if p == 645529 else [0]*3)
        bits = [local_bit(P,w,c) for c in coeff]
        if p == 2:
            print("  dyadic error orders",check_two(i,j,P,w))
        elif p == 645529:
            F = P.residue_field("u")
            assert F.order() == 645529 and F(theta) == 197352
            assert F(w) == [143130,246108][i] and F(w) == F([260683,272856][i])**2
        elif val(w,P) % 2:
            F = P.residue_field("u")
            profile = (int(F.order()),[fnorm(F,c) for c in coeff])
            assert profile == odd_norms[i][j]
            print("  residue field size and three norms",profile)
            if p == 5:
                pol = [[4,2,1],[4,4,3,1,1]][i]
                assert F(theta).minpoly().list() == pol
                places5.add(j)
        expected = [[1,1,0],[1,0,1]][i] if j == [6,8][i] else [0,0,0]
        assert bits == expected
        print(j,p,P.residue_class_degree(),val(w,P),margin,bits)
        parities = [e^b for e,b in zip(parities,bits)]
    assert places5 == {[6,8][i]}
    return parities


assert len(data["curves"]) == 2
rows = [verify_curve(i,row) for i,row in enumerate(data["curves"])]
assert rows == [[1,1,0],[1,0,1]]
assert all(any(col) for col in zip(*rows))
print("PASS: parities",rows,"for words",words)
print("Every column has a negative product.")
