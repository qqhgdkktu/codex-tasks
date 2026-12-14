"""Cross-check the four global Kummer upper spaces. Mikita Aharodni.

Usage: sage -python alternate.py revision14.zip

The inputs are the three JSON tables of field elements and proposed spaces
and the 100 witness abscissae of verify.py, transcribed below. The dyadic
coordinates here use Hilbert symbols. The subspaces are computed by successive
inverse images. The S-class argument is separate (see ../twist/).
"""
import json
import sys
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

from sage.all import AA, GF, QQ, NumberField, PolynomialRing, identity_matrix, matrix, pari, prod

DIGEST = "8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041"
MASKS = (561, 769, 849, 4096)
VALUES = (QQ(1)/4, QQ(4), QQ(1), QQ(1)/25)
F2 = GF(2)

# A pair (m,k) encodes an abscissa in the uniformizer of the indicated
# base field. None stands for (0,0). The ordering is place, then curve.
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


def parity_support(x):
    return {P for P, n in x.parent().ideal(x).factor() if n % 2}


def character(P):
    """Use a uniformizer chosen from an ideal basis in each field."""
    F = P.number_field()
    e = int(P.ramification_index())
    pi = next(x for x in P.basis() if x.valuation(P) == 1)
    if P.smallest_integer() == 2:
        assert P.residue_class_degree() == 1
        tests = [pi] + [1+pi**j for j in [*range(1, 2*e, 2), 2*e]]
        nf, pr = F.pari_nf(), P.pari_prime()

        @lru_cache(None)
        def value(x):
            assert x
            return [int(nf.nfhilbert(pari(t), pari(x), pr) < 0) for t in tests]

        assert matrix(F2, [value(t) for t in tests]).is_invertible()
    else:
        f = P.residue_field()

        @lru_cache(None)
        def value(x):
            assert x
            n = x.valuation(P)
            u = f(x*pi**(-n))
            assert u
            return [n % 2, int(u**((P.norm()-1)//2) != 1)]
    return value


def combine(S, local_map, W):
    """Rows of S generate the current space. Keep images in the row span of W.

    A left relation (r,t) on [S*local_map; W] gives r*S as a survivor.
    Taking a row basis also removes relations carried by W alone.
    """
    R = (S*local_map).stack(W)
    U = R.left_kernel_matrix()[:, :S.nrows()]*S
    return U.row_space().basis_matrix()


def witnesses(P, j, i, B, gs):
    K = B.parent()
    t = K.gen()
    if j < 3:
        pi = [gs[3], gs[1], gs[2]][j]
        assert pi.valuation(P) == 1
        for row in DYADIC[j][i]:
            if row is None:
                yield None
                continue
            m, k = row
            u = 1 + sum(pi**(n+1) for n in range(m.bit_length()) if m >> n & 1)
            yield pi**(B.valuation(P)//2+k)*u
    else:
        rows = [
            [None, gs[2]**(B.valuation(P)//2)*((2+gs[2]) if i == 0 else 1)],
            [None],
            [(1+2*gs[1])*gs[0]**4],
            [None, QQ(2)/13**4],
            [None, (t+3+int(i == 1))*13],
            [None, [26, 2, t+4, 26][i]],
            [None], [None],
            [[2, t+3, 2, t+1][i]],
        ]
        yield from rows[j-3]


def run(path):
    if sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Expected the pinned revision 14 archive.")
    with ZipFile(path) as z:
        unit = json.loads(z.read("data/konavle_twist_basis.json"))
        field = json.loads(z.read("konavle_full2_field.json"))
        target = json.loads(z.read("konavle_all6_full2_solve.json"))

    R = PolynomialRing(QQ, "t")
    K, L = (NumberField(R(list(map(QQ, v["field_coefficients"]))), name)
            for v, name in [(unit, "th"), (field, "w")])

    def ke(c):
        return K(list(map(QQ, c)))

    def le(c):
        return L(list(map(QQ, c)))

    embed = K.hom([le(field["K_generator_in_L"])], L)
    bar = L.hom([-L.gen()], L)
    b = ke(unit["beta_coefficients"])
    g = le(field["gamma"])
    H = 3*(129*b*b+48*b+48)
    assert K.degree() == 8 and L.degree() == 16
    assert 2704*R(b.minpoly().list()) == R(
        [256, -2816, -1184, 17200, 47617, 85798, 37057, -8, 2704])
    assert g*g == embed(H) and bar(g) == -g and bar(embed(b)) == embed(b)
    gs = [ke(c) for c in field["correction_generators"]]
    assert len(gs) == 21 and gs[:12] == list(map(ke, unit["S_unit_coefficients"]))
    ds = [(ke(x["d"]), le(x["z"])) for x in field["solutions"]]
    N = matrix(F2, [x["word"] for x in field["solutions"]]).row_space()
    assert len(ds) == N.dimension() == 8
    for (d, a), rec in zip(ds, field["solutions"], strict=True):
        assert a*bar(a) == embed(d)
        assert d == prod(t for t, x in zip(gs[:18], rec["word"], strict=True) if x)
    rel = target["trivial_correction_relation"]
    assert sum(x << j for j, x in enumerate(rel)) == 34484480
    assert (prod(t for t, x in zip(gs, rel[8:], strict=True) if x)/H).is_square()
    pairs = ds + [(K(1), embed(a)) for a in gs]

    small = K.primes_above(2) + K.primes_above(3)
    probes = [gs[3], gs[1], gs[2], gs[2], K.gen()+1, gs[0]]
    T = [next(P for P in small if r.valuation(P) == 1 and P.smallest_integer() == p)
         for r, p in zip(probes, [2]*3+[3]*3, strict=True)]
    assert set(T) == set(small)
    for a in gs[12:]:
        P, = parity_support(a) - set(small)
        T.append(P)
    extra, T = T[12:], T[:12]
    assert len(set(T+extra)) == 15
    over = {P: [J for J in L.primes_above(P.smallest_integer())
                if all(embed(t).valuation(J) > 0 for t in P.basis())]
            for P in T+extra}
    allowed = set(sum(over.values(), []))
    for d, a in ds:
        assert parity_support(a) <= allowed
    assert all(P in T for x in [H, b, K(78)] for P, n in K.ideal(x).factor())
    curves = []
    for v in VALUES:
        d = v-b
        assert parity_support(d) <= set(T)
        a, B = 96*(b+2)*d, -39*(24*b*d)**2
        q = embed(-a/2)+8*embed(d)*g
        assert q*q + embed(a)*q + embed(B) == 0
        curves.append((a, B, q))
    print("Support, eight norm identities and scalar relation verified.", flush=True)

    pari.allocatemem(256*1024**2, silent=True)
    X = [identity_matrix(F2, 18) for _ in curves]
    Y = [identity_matrix(F2, 29) for _ in curves]
    num = 0
    for j, P in enumerate(T):
        e, f = int(P.ramification_index()), int(P.residue_class_degree())
        p = int(P.smallest_integer())
        Js = over[P]
        assert sum(J.ramification_index()*J.residue_class_degree() for J in Js) == 2*e*f
        ht = character(P)
        fs = [character(J) for J in Js]

        def val(u, z):
            return ht(u) + sum([ch(z) for ch in fs], [])

        xmap = matrix(F2, [ht(x) for x in gs[:18]])
        ymap = matrix(F2, [val(*z) for z in pairs])
        for i, (a, B, q) in enumerate(curves):
            rows = []
            for x in witnesses(P, j, i, B, gs):
                if x is None:
                    rows.append(val(B, -q))
                else:
                    x = K(x)
                    rhs = x*(x*(x+a)+B)
                    assert rhs and not any(ht(rhs))
                    rows.append(val(x, embed(x)-q))
            W = matrix(F2, rows)
            assert W.rank() == len(rows) == len(Js) + (e*f if p == 2 else 0)
            num += int(W.rank())
            X[i] = combine(X[i], xmap, W[:, :xmap.ncols()])
            Y[i] = combine(Y[i], ymap, W)
        print("Place", j, "over", p, "projected", *[M.nrows() for M in X],
              "pairs", *[M.nrows() for M in Y], flush=True)

    for P in extra:
        for J in over[P]:
            row = matrix(F2, [[a.valuation(J) % 2] for d, a in pairs])
            Y = [(M*row).left_kernel_matrix()*M for M in Y]
    assert len(K.embeddings(AA)) == 4
    for s in K.embeddings(AA):
        real = [t for t in L.embeddings(AA) if t(embed(b)) == s(b)]
        assert len(real) == 2

        def sign(d, a):
            return [s(d) < 0, real[0](a) < 0, real[1](a) < 0]

        ym = matrix(F2, [sign(*z) for z in pairs])
        for i, (a, B, q) in enumerate(curves):
            assert s(B) < 0
            Y[i] = combine(Y[i], ym, matrix(F2, [sign(B, -q)]))

    for i, (mask, S, M) in enumerate(zip(MASKS, X, Y, strict=True)):
        basis, = [x["basis"] for x in target["records"] if x["mask"] == mask]
        space = matrix(F2, basis + [rel]).row_space()
        assert S.rank() == (6, 5, 7, 7)[i] and S.row_space().is_subspace(N)
        assert M.rank() == 8 and M.row_space() == space
        print(mask, "first", S.rank(), "pair", M.rank(), "quotient", M.rank()-1)
    assert num == 100
    print("PASS: 100 local witnesses, four pair spaces and the first-coordinate inclusions.")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("usage: sage -python alternate.py revision14.zip (assertions required)")
    run(Path(sys.argv[1]))
