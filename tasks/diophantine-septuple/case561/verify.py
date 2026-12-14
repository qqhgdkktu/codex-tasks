"""Verify the standalone local-global obstruction on the quartic for 561.

Run with SageMath's Python 3, with assertions enabled. The only necessary
input is certificate.json. Pass --quartics ../families/quartics.json to
also compare the selected polynomial with the earlier five-equation file.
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
row = data["quartic"]
assert (row["mask"], row["word"], row["code"], row["correction_bits"]) == (
    561, 32, 12, [6, 8, 9, 10, 11])
if args.quartics:
    previous = json.loads(args.quartics.read_bytes())
    assert previous["Psi"] == data["Psi"]
    assert [r for r in previous["quartics"] if r["mask"] == 561] == [row]
    print("Match to previous quartics.json confirmed.")
c, A, b_over_c = [R(list(map(QQ, row[key])))(beta)
                  for key in ["X4", "X2Y2", "Y4"]]
D = K(1)/4-beta
H = 3*(129*beta**2+48*beta+48)
lam = -6*(beta+2)
a = 8*D
B = 16*H*D**2
Bp = A**2-4*B
assert A == a*lam and B == b_over_c*c and Bp == -39*(24*beta*D)**2
assert 53600952*c == elem([-336598841057020896,15909432931742856,
                           51272342566209522,-5411396467544440,
                           -621627067157689,116987818291512,
                           -38526139561681,-1977833135410])
assert K.signature() == (4,2) and c.norm() == 1 and K.ideal(c) == K.ideal(1)
assert H.norm() == QQ(2)**20 * 3**26 * 645529 / 13**4
assert all(not x.is_square() for x in [c, H, H*c, b_over_c])
print("Field degree 8, four real places, c is a nonsquare unit. Both axes excluded.")

d,h,b0,b1,X0,Y0,X1,Y1 = [elem(data["aux"][key]) for key in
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
rho0, rho1 = map(elem, data["scales"])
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


quartic_places = {P for p in (2,3,13,645529) for P in K.primes_above(p)}
assert support([K(2),c,b_over_c,Bp], [A]) <= quartic_places
S = support([K(2*3*13),D,d,h,H,beta,c], M1.list()+M2.list()+Mc.list())
assert len(S) == 15 and len(quartic_places) == 12
assert sorted(int(P.smallest_integer()) for P in S) == [
    2,2,2,3,3,3,13,13,13,17,53,79,179,188707,645529]
for j,line in enumerate((ell0,ell1)):
    content = K.ideal([entry for entry in line if entry])
    assert all(P in S for P,t in content.factor() if t)
    print("Normalized plane", j, "content (p, valuation)",
          sorted((int(P.smallest_integer()),int(t)) for P,t in content.factor()))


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


def local_bit(P,F):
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


local_x = [0,1,elem([3,1,8,1,12,4,10,5]),0,1,1,0,0,0,1,0,2]
for j,(P,t,z) in enumerate(inputs(data["quartic_local"],quartic_places)):
    assert t == local_x[j] and P.smallest_integer() == [2,3,13,645529][j//3]
    root_bound(P,z,c*t**4+A*t**2+b_over_c)
print("Quartic: 12 finite Hensel witnesses. Good reduction outside the list.")

def check_above_two(P,F):
    # File order agrees with the three uniformizers in the manuscript.
    profile = [(22, (theta+2)/4, (1,2,7)), (12, theta+1, (1,0,1)),
               (21, (theta**2-2)/4, (3,1,19))]
    m, pi, trip = next(row for row in profile if row[0] == val(F,P))
    assert val(pi,P) == 1 and P.norm() == 2
    unit = F/pi**(2*(m//2))
    x,y,z = [sum((pi**i for i in range(5) if (word>>i)&1), K(0))
             for word in trip]
    r = val(z**2-unit*x**2-c*y**2,P)
    req = 2*val(K(2),P)+3
    assert val(unit*x if m in (22,12) else c*y,P) == 0
    assert r >= req
    return (int(m),int(r),int(req))


entries = []
dyadic = []
odd_orders = []
orders = []
for P,t,z in inputs(data["finite"],S):
    error = root_bound(P,z,q(t))
    L0 = line0(t)+ell0[3]*z
    L1 = line1(t)
    assert L0*L1
    margin = error+val(ell0[3],P)-val(L0,P)-2*val(K(2),P)
    assert margin > 0
    F = L0*L1/z**2
    orders.append((int(P.smallest_integer()),int(val(F,P))))
    bit = local_bit(P,F)
    if P.smallest_integer() == 2:
        dyadic.append(check_above_two(P,F))
    elif val(F,P) % 2:
        kP = P.residue_field("j")
        assert kP.order() in [3,17]
        odd_orders.append((int(kP.order()),int(val(F,P)),int(kP(c))))
        if P.smallest_integer() == 17:
            assert (int(kP(theta)),int(kP(beta)),int(kP(c))) == (7,11,3)
            assert P.ramification_index() == 2 and pow(3,8,17) == 16
    assert bit == int(P.smallest_integer() == 17)
    entries.append((int(P.smallest_integer()),int(P.residue_class_degree()),
                    int(val(K(P.smallest_integer()),P)),int(margin),bit))
assert orders == [(2,22),(2,12),(2,21),(3,7),(3,4),(3,4),(13,0),(13,0),(13,0),
                  (17,-1),(53,2),(79,-2),(179,0),(188707,0),(645529,0)]
assert dyadic == [(22,7,7),(12,10,7),(21,12,11)]
assert sorted(odd_orders) == [(3,7,1),(17,-1,3)]
print("Dyadic witnesses (v(w), order, required)", dyadic)
print("Odd orders away from 2 (residue size, order, c mod P)", sorted(odd_orders))
print("p, residue degree, ramification, square stability margin, Hilbert bit")
for entry in sorted(entries):
    print(*entry)
# Evaluate the auxiliary chart by exact real algebraic sign tests.
roots = sorted(field_poly.roots(AA,multiplicities=False))
assert len(roots) == len(data["real"]) == 4
for r,t0 in zip(roots,data["real"],strict=True):
    emb = K.hom([r],AA)
    t = K(QQ(t0))
    assert t == 0 and emb(c)>0 and emb(q(t))>0
    assert line1(t) and line0(t)**2 != ell0[3]**2*q(t)
assert sum(bit for *_,bit in entries) == 1
print("Both curves have real points at all four real places.")
print("PASS: normalized Hilbert product -1, supported at one place above 17.")
