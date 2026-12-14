"""Konavle specialization and the four square classes. Mikita Aharodni.

Run with a SageMath Python interpreter and either cited ZIP or the basis JSON.
The input supplies field elements only. The class bound is certified afresh.
"""
from hashlib import sha256
from pathlib import Path
import json
import sys
from zipfile import ZipFile, is_zipfile

from sage.all import (
    EllipticCurve, GF, QQ, ZZ, NumberField, PolynomialRing, matrix, prod,
)

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

# Polynomials and element coordinates are in ascending order.
THETA = (360432, -26352, -46356, 6432, -668, 40, 51, -2, 1)
PSI = (256, -2816, -1184, 17200, 47617, 85798, 37057, -8, 2704)
BASIS_SHA = "9fa1fa25ac7fdf2dc1bf205c70e17e8ecca350cd83856984a67917c1a3adb264"
PLACES = (
    (31, 8), (47, 10), (53, 32), (53, 35), (53, 36), (71, 60),
    (97, 2), (97, 47), (101, 65), (101, 99), (131, 6), (131, 98), (137, 84),
)
CONTROL = {561: QQ(1)/4, 769: QQ(4), 849: QQ(1), 4096: QQ(1)/25}
COEFFICIENTS = {
    561: ((-1, 0, 0), (0, -1, 1)),
    769: ((-1, -1, 0), (0, 0, 1)),
    849: ((-1, -1, 1), (0, 0, 0)),
    4096: ((-1, -1, -1), (0, 0, 2)),
}


def read_basis(path):
    if is_zipfile(path):
        with ZipFile(path) as z:
            name = "konavle_twist_basis.json"
            raw = z.read(name if name in z.namelist() else "data/" + name)
    else:
        raw = Path(path).read_bytes()
    assert sha256(raw).hexdigest() == BASIS_SHA
    data = json.loads(raw)
    assert tuple(map(QQ, data["field_coefficients"])) == THETA
    R = PolynomialRing(QQ, "t")
    assert R(list(THETA)).is_irreducible()
    K = NumberField(R(list(THETA)), "theta")

    def element(coords):
        assert len(coords) == 8
        return K(list(map(QQ, coords)))

    return (K, element(data["beta_coefficients"]),
            [element(g) for g in data["S_unit_coefficients"]])


def characters(K, elements):
    """Rows of nonsquare bits using simple roots of the theta polynomial."""
    rows = []
    for p, r in PLACES:
        assert ZZ(p).is_prime(proof=True)
        k = GF(p)
        f = K.defining_polynomial().change_ring(k)
        assert f(r) == 0 and f.derivative()(r) != 0
        row = []
        for g in elements:
            y = k.zero()
            for a in reversed(g.list()):
                assert a.denominator() % p
                y = y*r + k(a)
            assert y != 0
            row.append(int(not y.is_square()))
        rows.append(row)
    return matrix(GF(2), rows)


def certify_class(K, units):
    """Certify Cl(O_K[1/6]) = 0 for this K, independently of class generators.

    The input is the list of twelve S-units in the power basis of theta.
    Only the *upper bound* for the ordinary class number uses bnfcertify.
    """
    assert tuple(K.defining_polynomial().list()) == THETA
    assert K.signature() == (4, 2)
    S = [P for p in (2, 3) for P in K.primes_above(p)]
    assert len(S) == 6 and len(units) == 12
    valuations = []
    for g in units:
        assert g.parent() == K and g != 0
        v = [g.valuation(P) for P in S]
        assert K.ideal(g) == prod(P**n for P, n in zip(S, v, strict=True))
        valuations.append(v)
    # Independence plus Dirichlet proves mod-square completeness for S-units.
    assert characters(K, units).rank() == 12
    assert matrix(GF(2), valuations).rank() == 4
    print("S above 2,3: size 6, S-unit rank mod squares 12, valuation rank mod 2 4.")
    print("Certifying the class number bound with PARI...", flush=True)
    bnf = K.pari_bnf(proof=False, units=False)  # candidate only
    assert bnf.bnfcertify(1) == 1             # unconditional quotient certificate
    assert ZZ(bnf.bnf_get_no()) == 4
    print("Class number divides 4. The S-prime image has 2-rank 2. Cl_S = 0.")


def support(K, beta):
    """Finite assertions in the reciprocal-polynomial support argument."""
    R = PolynomialRing(QQ, "t")
    psi = R(list(PSI))
    h = R(list(reversed(PSI)))
    assert psi.change_ring(GF(83)).is_irreducible() and psi(beta) == 0
    assert h(1/beta) == 0 and h.leading_coefficient() == 256
    assert beta.norm() == QQ(256)/2704
    assert ZZ(279143436619).is_prime(proof=True)
    assert h.discriminant() == 2**84 * 3**44 * 17 * 19**2 * 279143436619
    # At 19 the repeated rational root is the only rational root.
    assert psi.change_ring(GF(19)).roots() == [(GF(19)(16), 2)]
    delta = CONTROL[4096] - beta
    assert delta.norm() == psi(CONTROL[4096])/2704 and delta.norm().is_square()
    table = sorted((P.residue_class_degree(), P.ramification_index(),
                    (beta - 16).valuation(P), delta.valuation(P))
                   for P in K.primes_above(19))
    assert table == [(1, 1, 1, 1), (1, 1, 1, 1), (2, 1, 0, 0), (4, 1, 0, 0)]
    print("Reciprocal discriminant factored. Places above 19 (f,e,v(beta-16),v(delta)):", table)


def chart_square(P):
    """Return u(P)^2 at a witness reduction, allowing the other chart."""
    E = P.curve()
    if P.is_zero():
        return E.base_ring().one()
    x, y = P.xy()
    a, b = 5*y + 24*x + 936, 5*y - 51*x - 936
    if a == 0 and b == 0:
        P = P + E(0, 0)
        if P.is_zero():
            return E.base_ring().one()
        x, y = P.xy()
        a, b = 5*y + 24*x + 936, 5*y - 51*x - 936
    assert b != 0
    return (a/b)**2


def check_source():
    """Use only the eight source classes modulo 55,440."""
    primes = sorted({p for p, _ in PLACES})
    for p in primes:
        k = GF(p)
        assert p != 5
        E = EllipticCurve(k, [0, -24, 0, -1404, 0])
        assert E.discriminant() != 0
        basis = [E(-27, 27), E(-26, 52), E(-18, 108)]
        T = E(0, 0)
        assert all((55440*P).is_zero() for P in basis)
        for label, reps in COEFFICIENTS.items():
            for ns in reps:
                S = sum((n*P for n, P in zip(ns, basis, strict=True)), E.zero())
                assert chart_square(S) == chart_square(S + T) == k(CONTROL[label])
    print("Source residues, including torsion translates, checked at", primes)


def matching(K, beta, units):
    gs = list(units) + [CONTROL[4096] - beta]
    A = characters(K, gs)
    assert A.rank() == 13

    def pack(row):
        return sum(int(b) << j for j, b in enumerate(row))

    print("Character rows (hex):", " ".join(f"{pack(row):04x}" for row in A))
    rhs = characters(K, [v - beta for v in CONTROL.values()])
    for label, col in zip(CONTROL, rhs.columns(), strict=True):
        word = A.solve_right(col)
        assert pack(word) == label
        # Independently check the representative equality in K, including
        # an exact square root. No membership conclusion uses a root search.
        representative = prod(g for g, b in zip(gs, word, strict=True) if b)
        ratio = (CONTROL[label] - beta) / representative
        root = ratio.sqrt(extend=False)
        assert ratio != 0 and root.parent() == K and root**2 == ratio
        print(f"v0 = {CONTROL[label]}: mask {label}, exact square identity checked.")


def main(path):
    K, beta, units = read_basis(path)
    support(K, beta)
    check_source()
    matching(K, beta, units)
    certify_class(K, units)
    print("PASS. Given the source congruence, all four twist assignments follow.")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: sage -python twist.py PATH_TO_ZIP_OR_BASIS_JSON")
    main(sys.argv[1])
