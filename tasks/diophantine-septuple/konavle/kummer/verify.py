"""Global Kummer bounds for four Konavle covers. Mikita Aharodni.

Run with SageMath's Python and the revision-14 ZIP as the sole argument.
Only JSON data are read from the archive. Local witnesses are given below.
"""
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import json
import sys

from sage.all import AA, GF, QQ, NumberField, PolynomialRing, matrix, prod
from sage.version import version

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "twist"))
from twist import certify_class, read_basis

DIGEST = "8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041"
F2 = GF(2)
MASKS = (561, 769, 849, 4096)
VALUES = (QQ(1)/4, QQ(4), QQ(1), QQ(1)/25)
BASIS = {
    561:  [796681, 403375834, 33819156, 404816928, 33751296, 999424, 34439168],
    769:  [70397569, 68420722, 70387336, 34210048, 409600, 33849344, 589824],
    849:  [133129, 2753274, 34220564, 34210048, 409600, 33849344, 589824],
    4096: [59377673, 436743374, 463471648, 34210048, 409600, 33849344, 589824],
}
RELATION = 34484480
# At a dyadic prime with uniformizer pi, (i,k) means the abscissa
# pi^(v(b)//2 + k) * (1 + sum(bit_j(i)*pi^(j+1))). None means T'=(0,0).
DYADIC = [
    [
        [None, (0,-2), (0,2), (40,0), (162,0)],
        [None, (0,0), (0,-2), (0,2), (255,0)],
        [(0,-2), (0,2), (0,4), (40,0), (170,0)],
        [(0,-2), (0,2), (0,4), (40,0), (170,0)],
    ], [
        [None, (4,0), (8,-2)],
        [(0,-4), (6,0), (8,-2)],
        [None, (2,0), (8,-2)],
        [None, (2,0), (8,-2)],
    ], [
        [None, (1,0), (3,0), (6,-2)],
        [(0,-4), (5,0), (6,-2), (7,0)],
        [(0,-4), (5,0), (6,-2), (7,0)],
        [None, (0,-4), (6,-2), (7,0)],
    ],
]


def word(v):
    assert set(v) <= {0, 1}
    return sum(int(bit) << j for j, bit in enumerate(v))


def multiply(elements, row):
    return prod((x for x, bit in zip(elements, row, strict=True) if bit),
                elements[0].parent().one())


def check_square(x):
    ok, r = x.is_square(root=True)
    assert ok and x != 0 and r*r == x


def extension_primes(P, L, embed):
    return [J for J in L.primes_above(P.smallest_integer())
            if all(embed(t).valuation(J) > 0 for t in P.basis())]


def support_and_places(K, beta, Q, delta, c):
    """S, T, U of the proof. The ordering uses valuations, not PARI indices."""
    def unique(p, t):
        P, = [P for P in K.primes_above(p) if t.valuation(P) == 1]
        return P

    S = [unique(p, t) for p, t in zip((2,2,2,3,3,3),
         (c[3], c[1], c[2], c[2], K.gen()+1, c[0]), strict=True)]
    assert set(S) == set(K.primes_above(2) + K.primes_above(3))
    extra = []
    for g in c[12:]:
        (P, n), = [(P, n) for P, n in K.ideal(g).factor() if P not in S]
        assert n == 1
        extra.append(P)
    assert [int(P.smallest_integer()) for P in extra] == [
        13, 13, 13, 19, 19, 645529, 5, 587, 533177]
    T = S + extra[:6]
    U = T + extra[6:]
    assert len(set(U)) == 15 and set(K.primes_above(13)) <= set(T)
    for x in (beta, 3*Q):
        assert all(P in T for P, n in K.ideal(x).factor())
    for d in delta:
        assert all(P in T or n % 2 == 0 for P, n in K.ideal(d).factor())
    return T, U


def classes(P):
    """Exact square-class coordinates at every local field used here."""
    F = P.number_field()
    p, e = P.smallest_integer(), int(P.ramification_index())
    pi = F(p) if e == 1 else F(F.pari_nf().nfbasistoalg(P.pari_prime()[1]))
    assert pi.valuation(P) == 1
    if p == 2:
        assert P.residue_class_degree() == 1
        steps = []
        for i in range(1, 2*e+1):
            keep = bool(i % 2 or i == 2*e)
            h = 1+pi**i if keep else (1+pi**(i//2))**2
            assert (h-1).valuation(P) == i
            steps.append((i, keep, 1/h))
    else:
        residue = P.residue_field("r")

    @lru_cache(maxsize=None)
    def signature(x):
        assert x != 0
        n = x.valuation(P)
        u = x / pi**n
        out = [int(n % 2)]
        if p != 2:
            y = residue(u)
            assert y != 0
            return out + [int(not y.is_square())]
        for i, keep, reciprocal in steps:
            bit = (u-1).valuation(P) == i
            if bit:
                u *= reciprocal
            if keep:
                out.append(int(bit))
        assert (u-1).valuation(P) > 2*e and len(out) == 2+e
        return out
    return signature


def abscissae(P, j, i, b, c):
    """Direct witnesses on E' for prime j and cover i. None denotes T'."""
    K = b.parent()
    h = K.gen()
    if j < 3:
        pi = [c[3], c[1], c[2]][j]
        assert pi.valuation(P) == 1
        def point(t):
            if t is None:
                return None
            m, k = t
            u = 1 + sum(pi**(l+1) for l in range(m.bit_length()) if (m >> l) & 1)
            return pi**(b.valuation(P)//2+k) * u
        return list(map(point, DYADIC[j][i]))
    # Odd places in the order 3a,3b,3c,13a,13b,13c,19a,19b,645529.
    r = K(13)
    if j == 3:
        pi = c[2]
        return [None, pi**(b.valuation(P)//2) * (2+pi if i == 0 else 1)]
    if j == 4:
        return [None]
    if j == 5:
        return [(1+2*c[1])*c[0]**4]
    if j == 6:
        return [None, 2/r**4]
    if j == 7:
        return [None, (h+(4 if i == 1 else 3))*r]
    if j == 8:
        return [None, (2*r, K(2), h+4, 2*r)[i]]
    if j in (9,10):
        return [None]
    assert j == 11
    return [(K(2), h+3, K(2), h+1)[i]]


def local_tests(P, j, over, curves, c, pairs, embed):
    sig = classes(P)
    second = [classes(J) for J in over]
    def pair(x, z):
        return sig(x) + [bit for s in second for bit in s(z)]

    X = matrix(F2, [sig(g) for g in c[:18]]).transpose()
    Y = matrix(F2, [pair(*w) for w in pairs]).transpose()
    dim = len(over)
    if P.smallest_integer() == 2:
        dim += P.ramification_index() * P.residue_class_degree()
    assert dim == [5,3,4,2,1,1,2,2,2,1,1,1][j]
    for i, (a, b, q) in enumerate(curves):
        rows = []
        for x in abscissae(P, j, i, b, c):
            if x is None:
                rows.append(pair(b, -q))
            else:
                rhs = x*(x*x+a*x+b)
                assert rhs != 0 and not any(sig(rhs))
                rows.append(pair(x, embed(x)-q))
        W = matrix(F2, rows)
        assert W.rank() == len(rows) == dim
        first = W[:, :X.nrows()].right_kernel().basis_matrix()*X
        both = W.right_kernel().basis_matrix()*Y
        yield first, both, int(dim)


def run(archive):
    print("SageMath", version, flush=True)
    assert sha256(archive.read_bytes()).hexdigest() == DIGEST
    K, beta, units = read_basis(archive)
    with ZipFile(archive) as z:
        field = json.loads(z.read("konavle_full2_field.json"))
        goal = json.loads(z.read("konavle_all6_full2_solve.json"))
    R = PolynomialRing(QQ, "t")
    assert R(beta.minpoly().list())*2704 == R(
        [256,-2816,-1184,17200,47617,85798,37057,-8,2704])
    poly = R(list(map(QQ, field["field_coefficients"])))
    assert poly.degree() == 16 and poly.is_irreducible()
    L = NumberField(poly, "ell")
    def ke(v):
        assert len(v) == 8
        return K(list(map(QQ,v)))
    def le(v):
        assert len(v) == 16
        return L(list(map(QQ,v)))
    embed = K.hom([le(field["K_generator_in_L"])], L)
    sigma = L.hom([-L.gen()], L)
    Q = 129*beta**2+48*beta+48
    gamma = le(field["gamma"])
    assert sigma(embed(K.gen())) == embed(K.gen())
    assert gamma**2 == embed(3*Q) != 0 and sigma(gamma) == -gamma
    delta = [v-beta for v in VALUES]
    c = [ke(v) for v in field["correction_generators"]]
    assert len(c) == 21 and c[:12] == units
    for m, d in zip(MASKS, delta, strict=True):
        check_square(d/multiply(units+[delta[-1]], [(m >> i) & 1 for i in range(13)]))
    curves = []
    for d in delta:
        a, b = 96*(beta+2)*d, -39*(24*beta*d)**2
        q = embed(-a/2)+8*embed(d)*gamma
        assert b*(a*a-4*b) != 0 and q*q+embed(a)*q+embed(b) == 0
        curves.append((a,b,q))
    T, U = support_and_places(K, beta, Q, delta, c)
    over = {P: extension_primes(P, L, embed) for P in U}
    assert all(len(js) in (1,2) for js in over.values())
    for P, js in over.items():
        assert sum(J.ramification_index()*J.residue_class_degree() for J in js) == (
            2*P.ramification_index()*P.residue_class_degree())
    pairs, norm_words = [], []
    allowed = {J for js in over.values() for J in js}
    for record in field["solutions"]:
        row = record["word"]
        assert len(row) == 18 and word(row) != 0
        d, z = ke(record["d"]), le(record["z"])
        assert d == multiply(c[:18], row) and z*sigma(z) == embed(d)
        assert all(J in allowed or n % 2 == 0 for J,n in L.ideal(z).factor())
        pairs.append((d,z))
        norm_words.append(row)
    V = matrix(F2, norm_words).row_space()
    assert len(pairs) == V.dimension() == 8
    pairs.extend((K(1), embed(h)) for h in c)
    rel = goal["trivial_correction_relation"]
    assert len(rel) == 29 and word(rel) == RELATION and not any(rel[:8])
    check_square(multiply(c, rel[8:])/(3*Q))

    # Compute the two families of tests independently, then check the
    # prerequisite for representing a global Kummer pair by 29 bits.
    first = [[] for m in MASKS]
    both = [[] for m in MASKS]
    count = 0
    for j, P in enumerate(T):
        for i, (M,N,dim) in enumerate(local_tests(P,j,over[P],curves,c,pairs,embed)):
            first[i].extend(M.rows())
            both[i].extend(N.rows())
            count += dim
    assert count == 100
    print("48 complete local images, 100 independent witnesses across the 48 tests.")
    for P in U[12:]:
        for J in over[P]:
            row = [z.valuation(J) % 2 for d,z in pairs]
            for rows in both:
                rows.append(row)
    real = K.embeddings(AA)
    assert len(real) == 4
    for s in real:
        ext = [t for t in L.embeddings(AA) if t(embed(K.gen())) == s(K.gen())]
        assert len(ext) == 2
        def signs(d,z):
            return [int(s(d)<0)] + [int(t(z)<0) for t in ext]
        Y = matrix(F2, [signs(*w) for w in pairs]).transpose()
        for i, (a,b,q) in enumerate(curves):
            assert s(b) < 0
            W = matrix(F2, [signs(b,-q)])
            both[i].extend((W.right_kernel().basis_matrix()*Y).rows())
    for i, m in enumerate(MASKS):
        X = matrix(F2, first[i]).right_kernel()
        assert X.dimension() == (6,5,7,7)[i] and X.is_subspace(V)
        Y = matrix(F2, both[i]).right_kernel()
        basis, = [r["basis"] for r in goal["records"] if r["mask"] == m]
        assert all(len(r) == 29 for r in basis) and list(map(word, basis)) == BASIS[m]
        assert Y.dimension() == 8 and Y == matrix(F2, basis+[rel]).row_space()
        print(m, "x-space", X.dimension(), "pair kernel 8, quotient 7", flush=True)
    # No class or unit completeness claim is made before this last check.
    certify_class(K, units)
    print("PASS: the four global Kummer images lie in the stated 7-dimensional spaces.")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python konavle/kummer/verify.py build/dyadic.zip")
    run(Path(sys.argv[1]))
