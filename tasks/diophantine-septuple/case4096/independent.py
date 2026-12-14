"""Independent arithmetic checks for the three quartics on cover 4096.

Run in Python with SageMath. The only input is certificate.json.
Sage supplies exact field arithmetic, ideals, algebraic reals and residue
fields. We compute the local signs without a Hilbert-symbol routine.
The geometric argument and the hypotheses of the prior descent are separate.
"""
import json
from pathlib import Path

from sage.all import AA, QQ, NumberField, PolynomialRing, proof

if not __debug__:
    raise RuntimeError("Run without -O: assertions are part of the proof checks.")
proof.all(True)

data = json.loads(Path(__file__).with_name("certificate.json").read_text())
R = PolynomialRing(QQ, "t")
F = R([360432, -26352, -46356, 6432, -668, 40, 51, -2, 1])
psi = R([256, -2816, -1184, 17200, 47617, 85798, 37057, -8, 2704])
assert R(data["K"]) == F and F.is_irreducible()
assert R(data["Psi"]) == psi and psi.is_irreducible()
K = NumberField(F, "theta")
theta = K.gen()
beta = K(data["beta"])
assert psi(beta) == 0
assert 4529280444 * beta == K([
    152340910428, 33831464544, -10930867340, -314795620,
    -364500149, -86930054, -2240032, -1519082])
real = sorted(K.embeddings(AA), key=lambda f: f(theta))
assert K.signature() == (4, 2) and len(real) == 4

D = QQ(1) / 25 - beta
H = 3 * (129*beta**2 + 48*beta + 48)
a, lam = 8*D, -6*(beta + 2)
A, B = a*lam, 16*H*D**2
Bp = A**2 - 4*B
assert Bp == -39*(24*beta*D)**2 != 0
assert H - lam**2 == 351*beta**2 != 0
assert H.norm() == QQ(2**20 * 3**26 * 645529) / 13**4
assert not H.norm().is_square() and all(f(H) > 0 for f in real)

# Fix the target coefficients independently of the beta-basis rows.
words = [80, 32, 112]
c80 = K([-336598841057020896, 15909432931742856, 51272342566209522,
         -5411396467544440, -621627067157689, 116987818291512,
         -38526139561681, -1977833135410]) / 53600952
c32 = K([-26570538995405492664, 3362940129275157780, 3846814069456839732,
         -736151169751408824, -1534100029729132, 10944392027524437,
         -3839218914038502, 118908696185219]) / 321605712
u = K([4696256550888, 14684208474156, -2095157062920, -2129520139520,
       346787872942, 10668349059, -5171737640, 1985665201]) / 321605712
coeffs = [c80, c32, c80*c32/u**2]
assert [c.norm() for c in coeffs] == [1, 645529, 645529]
assert all(f(c) > 0 for f in real for c in coeffs)


def support(*elements):
    return {p for x in elements for p, _ in K.ideal(x).factor()}


def places(rows, expected):
    """Check equality of prime ideals, with no omission or duplication."""
    primes = [K.ideal([K(entry) for entry in row["prime"]]) for row in rows]
    assert len(primes) == len(expected) and set(primes) == expected
    return list(zip(primes, rows))


def character(p, unit):
    """Euler criterion over the full residue field, even in residue degree > 1."""
    assert p.norm() % 2 and unit.valuation(p) == 0
    k = p.residue_field()
    value = k(unit)**((p.norm() - 1) // 2)
    assert value in (k(1), k(-1))
    return 1 if value == k(1) else -1


def odd_sign(p, w, c):
    """Tame symbol followed by the residue-field character."""
    m, n = w.valuation(p), c.valuation(p)
    return character(p, (-1)**int((m*n) % 2) * w**n / c**m)


def dyadic_count(p, pi, w, c):
    """Count primitive solutions up to unit scaling modulo pi^(2e+1).

    Removing an even power from w gives two unit coefficients. Either y is
    a unit, or z is a unit with y a nonunit. These disjoint charts have a
    unique representative with y=1 or z=1. A solution lifts in that coordinate
    by Hensel. We group squares with multiplicity to count every residue pair.
    """
    v = lambda x: x.valuation(p)
    assert p.norm() == 2 and v(pi) == 1 and v(c) == 0 and v(w) % 2 == 0
    n = 2 * v(K(2)) + 1
    powers = [pi**i for i in range(n)]

    def reduce(x):
        # Binary digits of a locally integral element, including fractions.
        y = K.zero()
        for i, t in enumerate(powers):
            if v(x-y) == i:
                y += t
        assert v(x-y) >= n
        return y

    reps = [K.zero()]
    for t in powers:
        reps.extend([r+t for r in reps])
    assert len(set(reps)) == 2**n
    squares = {}
    for x in reps:
        squares.setdefault(reduce(x*x), []).append(x)
    w0 = w/pi**v(w)
    b, d = reduce(w0), reduce(c)
    nonunits = {reduce(d*t): ys for t, ys in squares.items() if v(t) > 0}
    assert len(nonunits) == sum(v(t) > 0 for t in squares)
    count = 0
    for t, xs in squares.items():
        zs = squares.get(reduce(b*t+d), [])
        ys = nonunits.get(reduce(1-b*t), [])
        count += len(xs)*(len(zs) + len(ys))
        if zs:
            assert v(zs[0]**2 - w0*xs[0]**2 - c) >= n
        if ys:
            assert v(1 - w0*xs[0]**2 - c*ys[0]**2) >= n
    return count


S = support(2, 3, 13, beta, D, H, *coeffs)
assert len(S) == 16 and all(p.is_prime() for p in S)
assert support(2, A, B, Bp, *coeffs) <= S
assert len(data["targets"]) == len(words)
for i, target in enumerate(data["targets"]):
    info, c = target["quartic"], coeffs[i]
    assert info["mask"] == 4096 and info["word"] == words[i]
    assert info["code"] == [12, 16, 28][i] and QQ(info["v0"]) == QQ(1)/25
    bits = info["correction_bits"]
    assert bits == sorted(set(bits)) and sum(1 << k for k in bits) == [3904, 132224, 134080][i]
    assert [R(info[k])(beta) for k in ("X4", "X2Y2", "Y4")] == [c, A, B/c]
    # Exclude both projective boundary cases, even for nonunit c.
    assert any(p.norm() in (25, 625) and character(p, c) == -1 for p in S)
    assert any(p.norm() == 9 and (B/c).valuation(p) == 9 for p in S)
    margins = []
    for p, row in places(target["local"], S):
        t, z = K(row["t"]), K(row["Z"])
        assert z != 0
        G = c*t**4 + A*t**2 + B/c
        margins.append((z*z-G).valuation(p) - 2*(2*z).valuation(p))
    assert min(margins) > 0
    print(f"word {words[i]}: {len(margins)} finite lifts, min margin {min(margins)}, c > 0 at all real places")


def auxiliary(curve):
    """Recover the two gradients and the conic parametrization by scalars."""
    d, h, b0, b1, X0, Y0, X1, Y1 = (
        K(curve["aux"][key]) for key in ("d", "h", "b0", "b1", "X0", "Y0", "X1", "Y1"))
    alpha, eta = b0 - lam*b1, H*b1 - lam*b0
    assert b0**2 - H*b1**2 == d*h**2 != 0
    assert H*alpha**2 - eta**2 == 351*beta**2*d*h**2 != 0
    assert alpha*b1 != 0 and X0**2 - d*Y0**2 == -a*b1
    assert X1**2 + 39*d*Y1**2 == alpha*d
    r0, r1 = map(K, curve["scales"])
    assert r0*r1 != 0
    v0, v1 = Y0/h, Y1/(3*beta*h)
    u0, u1 = (X0-b0*v0)/b1, (X1-eta*v1)/alpha
    C0, C1 = b0*u0 + H*b1*v0, eta*u1 + H*alpha*v1
    assert X0*u0 + C0*v0 + a == X1*u1 + C1*v1 - d == 0

    # Real solubility via the two factors, before moving off the divisor.
    signs = []
    for f in real:
        gamma = f(H).sqrt()
        W, Z = (1, 0) if f(d) > 0 else (0, 1)
        pair = [f(b0) + e*f(b1)*gamma for e in (1, -1)]
        signs.append([int(x > 0) for x in (f(d), *pair)])
        for e, val in zip((1, -1), pair):
            assert (f(d)*W**2 - (f(A) + e*f(a)*gamma)*Z**2)/val > 0
    assert signs == curve["real"]

    # Test all valuations of the coefficient ideals, without factoring
    # individual large tangent coefficients.
    bad = S | support(d, h)
    matrices = [1, b0, H*b0, H*b1, b1, d, A, a, alpha, H*alpha, eta]
    assert {p for p, _ in K.ideal(matrices).factor()} <= bad
    tangent_ideals = [K.ideal([r0*X0, r0*C0, r0*a]), K.ideal([r1*X1, r1*C1, -r1*d])]
    for I in tangent_ideals:
        assert {p for p, _ in I.factor()} <= bad
    print(f"auxiliary {curve['word']}: tangent ideal norms {[I.norm() for I in tangent_ideals]}")
    signs = [1, 1, 1]
    orders, margins, counts, negatives = [], [], [], []
    uniformizers = [(theta+2)/4, theta+1, (theta**2-2)/4]
    for p, row in places(curve["finite"], bad):
        t, z = K(row["t"]), K(row["Z"])
        W = alpha*(1 + H*t**2) + 2*eta*t
        U, V = u1*W - 2*(X1+C1*t), v1*W - 2*t*(X1+C1*t)
        assert alpha*(U**2+H*V**2) + 2*eta*U*V == d*W**2
        q = -(b1*(U**2+H*V**2) + 2*b0*U*V)/a
        L0, L1 = r0*(X0*U+C0*V+a*z), r1*(X1*U+C1*V-d*W)
        assert z*L0*L1 != 0
        v = lambda x: x.valuation(p)
        err, m = v(z**2-q), v(2*z)
        margins += [err-2*m, v(r0*a) + err-m - v(L0) - 2*v(K(2))]
        assert min(margins) > 0
        w = L0*L1/z**2
        orders.append(v(w))
        if p.norm() == 2:
            pi = uniformizers[len(counts)]
            count = [dyadic_count(p, pi, w, c) for c in coeffs]
            counts.append(count)
            local = [1 if n else -1 for n in count]
        else:
            local = [odd_sign(p, w, c) for c in coeffs]
            if p.norm() == 645529:
                assert v(w) == 0 and [v(c) for c in coeffs] == [0, 1, 1]
                print("  w modulo 645529:", p.residue_field()(w))
        if -1 in local:
            negatives.append((p.norm(), [k for k, s in zip(words, local) if s == -1]))
        signs = [s*t for s, t in zip(signs, local)]
    print("  finite orders in file order:", orders)
    print("  dyadic counts by place and word:", counts)
    print("  negative places (norm, words):", negatives)
    print("  products in word order", words, signs)
    assert counts == [[n]*3 for n in (64, 96, 1024)]
    return signs


assert [(r["word"], r["packed"]) for r in data["curves"]] == [(2, 436743374), (4, 463471648)]
products = [auxiliary(r) for r in data["curves"]]
assert products == [[-1, -1, 1], [-1, 1, -1]]
assert all(-1 in column for column in zip(*products))
print("All three target columns have an obstruction.")
