"""Local p-adic Hensel certificates, exact Hilbert symbols, and certified real-ball evaluation."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import prod
from typing import Dict, List, Optional, Sequence, Tuple

from .arith import (
    MatQ,
    Poly4,
    Q,
    WEDGE_IDX_PF_FALSE,
    asm4,
    hilbert_symbol,
    is_square_q,
    lagrange_interpolate,
    mat_inv,
    mat_mul,
    mat_right_kernel,
    mat_scale,
    mat_transpose,
    p4_deriv,
    p4_eval,
    sqrt_mod_pk,
    upoly_deriv,
    upoly_eval,
    upoly_from_roots,
    vp,
    vp_q,
)
from .covers import fixed_G_matrix
from .curve import CurveModel
from .descent import LocalCertificate, SelmerResult, is_sq_local, tobits, vecloc
from .functions import PairingFunctionData
from .kummer import KummerModel

INF = 10**9


# ---------------------------------------------------------------------------
# Exact p-adic field Q_p to precision p^prec (pure Python, no Sage required)
# ---------------------------------------------------------------------------

class Padic:
    """Element of Q_p represented as p^val * u (mod p^prec), where u in [0, p^prec - 1]
    and either u == 0 (zero) or gcd(u, p) == 1.
    """

    __slots__ = ("p", "prec", "val", "u")

    def __init__(self, p: int, prec: int, val: int, u: int) -> None:
        self.p = p
        self.prec = prec
        if u == 0:
            self.val = INF
            self.u = 0
        else:
            mod = p ** prec
            u %= mod
            if u == 0:
                self.val = INF
                self.u = 0
            else:
                v, u = vp(u, p)
                self.val = val + v
                self.u = u % (p ** prec)

    @classmethod
    def from_q(cls, q: Fraction, p: int, prec: int) -> "Padic":
        q = Q(q)
        if q == 0:
            return cls(p, prec, INF, 0)
        va, a = vp(abs(q.numerator), p)
        vb, b = vp(q.denominator, p)
        if q < 0:
            a = -a
        mod = p ** prec
        u = (a * pow(b, -1, mod)) % mod
        return cls(p, prec, va - vb, u)

    @classmethod
    def zero(cls, p: int, prec: int) -> "Padic":
        return cls(p, prec, INF, 0)

    def is_zero(self) -> bool:
        return self.u == 0

    def __neg__(self) -> "Padic":
        if self.u == 0:
            return self
        return Padic(self.p, self.prec, self.val, -self.u)

    def __add__(self, other: "Padic") -> "Padic":
        if self.u == 0:
            return other
        if other.u == 0:
            return self
        p, prec = self.p, self.prec
        if self.val <= other.val:
            diff = other.val - self.val
            if diff >= prec:
                return self
            return Padic(p, prec, self.val, self.u + other.u * (p ** diff))
        diff = self.val - other.val
        if diff >= prec:
            return other
        return Padic(p, prec, other.val, other.u + self.u * (p ** diff))

    def __sub__(self, other: "Padic") -> "Padic":
        return self + (-other)

    def __mul__(self, other: "Padic") -> "Padic":
        if self.u == 0 or other.u == 0:
            return Padic.zero(self.p, self.prec)
        return Padic(self.p, self.prec, self.val + other.val, self.u * other.u)

    def inv(self) -> "Padic":
        if self.u == 0:
            raise ZeroDivisionError("Inverse of p-adic zero")
        mod = self.p ** self.prec
        return Padic(self.p, self.prec, -self.val, pow(self.u, -1, mod))

    def __truediv__(self, other: "Padic") -> "Padic":
        return self * other.inv()

    def is_square(self) -> bool:
        if self.u == 0:
            return True
        if self.val & 1:
            return False
        if self.p == 2:
            return (self.u % 8) == 1
        return pow(self.u % self.p, (self.p - 1) // 2, self.p) == 1

    def sqrt(self) -> "Padic":
        if self.u == 0:
            return self
        if not self.is_square():
            raise ValueError(f"Not a square in Q_{self.p}")
        r = sqrt_mod_pk(self.u, self.p, self.prec)
        assert r is not None
        return Padic(self.p, self.prec, self.val // 2, r)

    def lift_q(self, lift_prec: int) -> Fraction:
        """Exact rational approximation accurate to O(p^lift_prec)."""
        if self.u == 0 or self.val >= lift_prec:
            return Q(0)
        rem = lift_prec - self.val
        mod = self.p ** rem
        u_red = self.u % mod
        if self.val >= 0:
            return Q(u_red * (self.p ** self.val))
        return Q(u_red, self.p ** (-self.val))


def _ppoly_trim(a: List[Padic], p: int, prec: int) -> List[Padic]:
    out = list(a)
    while len(out) > 1 and out[-1].is_zero():
        out.pop()
    return out if out else [Padic.zero(p, prec)]


def _ppoly_deg(a: Sequence[Padic]) -> int:
    for i in range(len(a) - 1, -1, -1):
        if not a[i].is_zero():
            return i
    return -1


def _ppoly_add(a: Sequence[Padic], b: Sequence[Padic], p: int, prec: int) -> List[Padic]:
    n = max(len(a), len(b))
    z = Padic.zero(p, prec)
    out = [(a[i] if i < len(a) else z) + (b[i] if i < len(b) else z) for i in range(n)]
    return _ppoly_trim(out, p, prec)


def _ppoly_sub(a: Sequence[Padic], b: Sequence[Padic], p: int, prec: int) -> List[Padic]:
    n = max(len(a), len(b))
    z = Padic.zero(p, prec)
    out = [(a[i] if i < len(a) else z) - (b[i] if i < len(b) else z) for i in range(n)]
    return _ppoly_trim(out, p, prec)


def _ppoly_mul(a: Sequence[Padic], b: Sequence[Padic], p: int, prec: int) -> List[Padic]:
    z = Padic.zero(p, prec)
    out = [z] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if not x.is_zero():
            for j, y in enumerate(b):
                if not y.is_zero():
                    out[i + j] = out[i + j] + x * y
    return _ppoly_trim(out, p, prec)


def _ppoly_divmod(a: Sequence[Padic], b: Sequence[Padic], p: int, prec: int) -> Tuple[List[Padic], List[Padic]]:
    a = _ppoly_trim(list(a), p, prec)
    b = _ppoly_trim(list(b), p, prec)
    db = _ppoly_deg(b)
    da = _ppoly_deg(a)
    z = Padic.zero(p, prec)
    if da < db:
        return [z], a
    q = [z] * (da - db + 1)
    r = list(a)
    lc_inv = b[db].inv()
    for i in range(da - db, -1, -1):
        if len(r) > i + db and not r[i + db].is_zero():
            c = r[i + db] * lc_inv
            q[i] = c
            for j in range(db + 1):
                r[i + j] = r[i + j] - c * b[j]
    return _ppoly_trim(q, p, prec), _ppoly_trim(r, p, prec)


def _ppoly_monic(a: Sequence[Padic], p: int, prec: int) -> List[Padic]:
    a = _ppoly_trim(list(a), p, prec)
    d = _ppoly_deg(a)
    inv_lc = a[d].inv()
    return [c * inv_lc for c in a[: d + 1]]


def _ppoly_eval(a: Sequence[Padic], x: Padic, p: int, prec: int) -> Padic:
    res = Padic.zero(p, prec)
    for c in reversed(a):
        res = res * x + c
    return res


def _ppoly_det3(M: List[List[Padic]]) -> Padic:
    t0 = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
    t1 = M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
    t2 = M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    return t0 - t1 + t2


def _padic_kernel_8x4(A: List[List[Padic]], p: int, prec: int) -> List[Padic]:
    """Find the 1D right kernel of an 8x4 p-adic matrix A via 3x3 minors, choosing the
    submatrix with minimal valuation (maximum precision).
    """
    best_vec: Optional[List[Padic]] = None
    best_min_val = INF
    for rows in combinations(range(8), 3):
        B = [A[r] for r in rows]
        vv: List[Padic] = []
        for j in range(4):
            cols = [c for c in range(4) if c != j]
            sub = [[B[r][c] for c in cols] for r in range(3)]
            d = _ppoly_det3(sub)
            if j & 1:
                d = -d
            vv.append(d)
        mv = min(x.val for x in vv)
        if mv < best_min_val:
            best_min_val = mv
            best_vec = vv
    if best_vec is None or best_min_val >= INF // 2:
        raise RuntimeError(f"Failed to find 1D p-adic kernel at p={p}")
    piv = min(range(4), key=lambda j: best_vec[j].val)
    inv_piv = best_vec[piv].inv()
    return [x * inv_piv for x in best_vec]


def _upoly_inv_mod_q(a: Sequence[Fraction], mod_p: Sequence[Fraction]) -> List[Fraction]:
    """Extended Euclidean algorithm over Q[t] returning a^{-1} mod mod_p."""
    from .arith import upoly_add, upoly_deg, upoly_divmod, upoly_mul, upoly_sub
    r0, r1 = list(mod_p), list(a)
    t0, t1 = [Q(0)], [Q(1)]
    while upoly_deg(r1) >= 0:
        q, r2 = upoly_divmod(r0, r1)
        t2 = upoly_sub(t0, upoly_mul(q, t1))
        r0, r1 = r1, r2
        t0, t1 = t1, t2
    assert upoly_deg(r0) == 0 and r0[0] != 0
    return [c / r0[0] for c in t0]


def _coord_matrix_for_cover(curve: CurveModel, kummer: KummerModel) -> MatQ:
    """Compute the exact 6x6 matrix `coord` mapping Lagrange root-square-roots (r_0..r_5)
    directly to quadric-intersection coordinates on kummer.cover!
    Port of direct_pairing_local_points_1213.py lines 13-20.
    """
    ee = curve.roots_e
    f_monic = upoly_from_roots(ee, Q(1))
    df = upoly_deriv(f_monic)
    eps6 = kummer.cover.xi_vals
    G0diag = [eps6[i] / upoly_eval(df, ee[i]) for i in range(6)]
    GG = fixed_G_matrix(pf=False)
    HH = mat_scale(kummer.cover.HH, Q(1) / kummer.cover.lam)

    V1_cols: List[List[Fraction]] = []
    for ei in ee:
        M = [[ei * GG[r][c] - HH[r][c] for c in range(6)] for r in range(6)]
        ker = mat_right_kernel(M)
        assert len(ker) == 1
        V1_cols.append(ker[0])
    V1 = mat_transpose(V1_cols)
    G1 = mat_mul(mat_mul(mat_transpose(V1), GG), V1)
    assert all(G1[i][j] == 0 for i in range(6) for j in range(6) if i != j)
    beta = G0diag[0] / G1[0][0]
    dd: List[Fraction] = []
    for i in range(6):
        rt = is_square_q(beta * G1[i][i] / G0diag[i])
        if rt is None or rt == 0:
            raise RuntimeError(f"Coord matrix squarecheck failed at root {i}")
        dd.append(rt)
    # coord = V1 * diag(1/dd)
    return [[V1[r][c] / dd[c] for c in range(6)] for r in range(6)]


def _sum_bits(bs: Sequence[int], mask: int) -> int:
    q = 0
    for j, b in enumerate(bs):
        if (mask >> j) & 1:
            q ^= b
    return q


def _make_padic_point(
    curve: CurveModel,
    kummer: KummerModel,
    coord: MatQ,
    selmer: SelmerResult,
    eps5: Sequence[Fraction],
    p: int,
    prec: int = 300,
    variant: int = 0,
) -> Tuple[List[Padic], Dict[str, object]]:
    """Port of make_point(p, variant, prec) from direct_pairing_local_points_1213.py in pure Python."""
    W = curve.quintic_roots
    ee = curve.roots_e
    c = curve.quintic_scale
    off = curve.quintic_offset
    f_quintic = curve.F_poly()
    df_quintic = upoly_deriv(f_quintic)
    eps6 = list(kummer.cover.xi_vals)

    # Locate witnesses at place p (if p is in S, use exact Selmer witnesses; if p not in S,
    # eps is locally trivial at p (good unramified prime), so empty witness subset + generic shift works!)
    cert = next((lc for lc in selmer.local_certificates if lc.place == p), None)
    if cert is not None:
        bs = [w.vector for w in cert.witnesses]
        target = tobits(vecloc(eps5[:4], p))
        choices = [mask for mask in range(1 << len(bs)) if _sum_bits(bs, mask) == target]
        if len(choices) != 1:
            raise RuntimeError(f"Expected unique witness subset at p={p}, found {len(choices)}")
        ws = [cert.witnesses[j] for j in range(len(bs)) if (choices[0] >> j) & 1]
        chosen_mask = choices[0]
    else:
        # Prime in S' \ S (e.g. p = 31 for row 25): eps is locally trivial or represented by a curve point!
        # Wait: at p in S' \ S, does eps have trivial local class in Q_p*/Q_p*^2?
        # Not necessarily! eps_i might be a non-square unit mod p!
        # So we compute the local image at p on-the-fly with witnesses (just 4 witnesses, takes < 1ms!)
        from .descent import _local_image_with_witnesses
        extra_cert = _local_image_with_witnesses(W, p, 4, seed=1)
        if extra_cert.dimension != 4:
            raise RuntimeError(f"Incomplete local image at extra prime p={p}: {extra_cert.dimension}/4")
        bs = [w.vector for w in extra_cert.witnesses]
        target = tobits(vecloc(eps5[:4], p))
        choices = [mask for mask in range(1 << len(bs)) if _sum_bits(bs, mask) == target]
        if len(choices) != 1:
            raise RuntimeError(f"Expected unique witness subset at extra prime p={p}, found {len(choices)}")
        ws = [extra_cert.witnesses[j] for j in range(len(bs)) if (choices[0] >> j) & 1]
        chosen_mask = choices[0]

    # Pick generic local shift w0 not in excluded with F(w0) a nonzero square in Q_p
    excluded = {Q(w.w) for w in ws} | {Q(wi) for wi in W}
    w0: Optional[Fraction] = None
    for n0 in range(1, 20000):
        cand = Q(n0 if (n0 & 1) else -n0)
        if cand not in excluded:
            val = upoly_eval(f_quintic, cand)
            if val != 0 and is_sq_local(val, p):
                w0 = cand
                break
    if w0 is None:
        raise RuntimeError(f"No generic local shift w0 found at p={p}")

    K = lambda q: Padic.from_q(Q(q), p, prec)
    y0 = K(upoly_eval(f_quintic, w0)).sqrt()
    data: List[Tuple[Fraction, int, List[Padic]]] = []
    for j, w in enumerate(ws):
        a = Q(w.w)
        fa = upoly_eval(f_quintic, a)
        yy = Padic.zero(p, prec) if fa == 0 else K(fa).sqrt()
        if (variant >> j) & 1:
            yy = -yy
        data.append((a, 1, [yy]))
    sgn = -1 if (variant & 2) else 1
    df_w0 = K(upoly_eval(df_quintic, w0))
    y0_s = -y0 if sgn < 0 else y0
    data.append((w0, 2, [y0_s, df_w0 / (K(2) * y0_s)]))

    # Build Mumford polynomials u(t), v(t) over Q_p[t]
    from .arith import upoly_divmod, upoly_mul
    u_q = [Q(1)]
    for a, m, _ in data:
        for _ in range(m):
            u_q = upoly_mul(u_q, [-a, Q(1)])
    u_p = [K(co) for co in u_q]
    v_p = [Padic.zero(p, prec)]
    for a, m, vc in data:
        mod_q = [Q(1)]
        for _ in range(m):
            mod_q = upoly_mul(mod_q, [-a, Q(1)])
        other_q, _ = upoly_divmod(u_q, mod_q)
        inv_q = _upoly_inv_mod_q(other_q, mod_q)
        # local = vc[0] + vc[1]*(t - a) (for m=2) or vc[0] (for m=1)
        if m == 1:
            loc_p = [vc[0]]
        else:
            loc_p = [vc[0] - vc[1] * K(a), vc[1]]
        term = _ppoly_mul([K(co) for co in upoly_mul(other_q, inv_q)], loc_p, p, prec)
        _, term = _ppoly_divmod(term, u_p, p, prec)
        v_p = _ppoly_add(v_p, term, p, prec)
    _, v_p = _ppoly_divmod(v_p, u_p, p, prec)

    fp = [K(co) for co in f_quintic]
    while _ppoly_deg(u_p) > 2:
        diff = _ppoly_sub(fp, _ppoly_mul(v_p, v_p, p, prec), p, prec)
        qq, rem = _ppoly_divmod(diff, u_p, p, prec)
        # Check remainder is zero to high precision
        assert all(c.is_zero() or c.val > prec // 2 for c in rem), f"Cantor reduction remainder at p={p}"
        u_p = _ppoly_monic(qq, p, prec)
        _, v_p = _ppoly_divmod([-c for c in v_p], u_p, p, prec)

    deg_u = _ppoly_deg(u_p)
    assert deg_u in (1, 2)
    # Pull back u(W) under W = c/(g - e6) + off -> U(g)
    # U(g) = sum_{i=0..n} u_p[i] * (c + off*(g - e6))^i * (g - e6)^{n - i}, times (g - e6) if n == 1
    dg = [-K(ee[5]), K(1)]
    c_plus_off_dg = [K(c) - K(off) * K(ee[5]), K(off)]
    U_p = [Padic.zero(p, prec)]
    for i in range(deg_u + 1):
        term = [u_p[i]]
        for _ in range(i):
            term = _ppoly_mul(term, c_plus_off_dg, p, prec)
        for _ in range(deg_u - i):
            term = _ppoly_mul(term, dg, p, prec)
        U_p = _ppoly_add(U_p, term, p, prec)
    if deg_u == 1:
        U_p = _ppoly_mul(U_p, dg, p, prec)

    U_e6 = _ppoly_eval(U_p, K(ee[5]), p, prec)
    assert not U_e6.is_zero()
    scalar = K(eps6[5]) / U_e6
    U_p = [co * scalar for co in U_p]

    rr = [(_ppoly_eval(U_p, K(ei), p, prec) / K(ep)).sqrt() for ei, ep in zip(ee, eps6)]
    if variant & 4:
        rr[0] = -rr[0]
        rr[1] = -rr[1]

    GG_p = [[K(x) for x in row] for row in fixed_G_matrix(pf=False)]
    HH_norm = mat_scale(kummer.cover.HH, Q(1) / kummer.cover.lam)
    HH_p = [[K(x) for x in row] for row in HH_norm]
    coord_p = [[K(x) for x in row] for row in coord]
    f6_p = K(curve.integral_sextic[6])

    def asm4_p(u: List[Padic]) -> List[List[Padic]]:
        z0 = Padic.zero(p, prec)
        return [
            [z0, u[0], u[1], u[3]],
            [-u[0], z0, u[2], -u[4]],
            [-u[1], -u[2], z0, u[5]],
            [-u[3], u[4], -u[5], z0],
        ]

    for parity in (0, 1):
        trial = list(rr)
        if parity == 1:
            trial[0] = -trial[0]
        pt = [sum((coord_p[r][k] * trial[k] for k in range(6)), Padic.zero(p, prec)) for r in range(6)]
        # w = GG * HH * pt
        Hpt = [sum((HH_p[r][k] * pt[k] for k in range(6)), Padic.zero(p, prec)) for r in range(6)]
        w = [sum((GG_p[r][k] * Hpt[k] for k in range(6)), Padic.zero(p, prec)) for r in range(6)]
        A_stack = asm4_p(pt) + asm4_p(w)
        z = _padic_kernel_8x4(A_stack, p, prec)

        # Evaluate N(z) = -f6 * wedge(Push(z))
        x1, x2, x3, x4 = z
        z0 = Padic.zero(p, prec)
        LM = [
            [z0, z0, x4, z0, x3, x2],
            [z0, -x4, z0, x3, z0, -x1],
            [x4, z0, z0, -x2, -x1, z0],
            [-x3, x2, -x1, z0, z0, z0],
        ]
        # LM * HH_p * LM^T
        LH = [[sum((LM[r][k] * HH_p[k][c] for k in range(6)), z0) for c in range(6)] for r in range(4)]
        Push = [[sum((LH[r][k] * LM[c][k] for k in range(6)), z0) for c in range(4)] for r in range(4)]
        diag_N = [
            -f6_p * (Push[r[0]][r[0]] * Push[r[1]][r[1]] - Push[r[0]][r[1]] * Push[r[1]][r[0]])
            for r in WEDGE_IDX_PF_FALSE
        ]
        nz = [j for j in range(6) if not diag_N[j].is_zero()]
        if not nz:
            continue
        j0 = min(nz, key=lambda j: diag_N[j].val)
        if not diag_N[j0].is_square():
            continue
        return z, {
            "mask": chosen_mask,
            "variant": variant,
            "mumford_degree": deg_u,
            "precision": prec,
            "parity_adjustment": parity,
            "odd_pivot": j0,
            "local_even_shift_x": str(w0),
            "local_even_shift_y_square": str(upoly_eval(f_quintic, w0)),
        }
    raise RuntimeError(f"Neither parity lifts p-adic point at p={p}")


def build_finite_local_certificate(
    curve: CurveModel,
    kummer: KummerModel,
    selmer: SelmerResult,
    eps5: Sequence[Fraction],
    all_functions: Sequence[Sequence[PairingFunctionData]],
    primes: Sequence[int],
    targets: Dict[str, List[int]],
    min_margin_bits: int = 32,
) -> Tuple[List[Dict[str, object]], Dict[str, int], int]:
    """Build and verify rational Hensel certificates at all primes in `primes` (FR-8).
    Returns (local_rows, total_finite_products_per_target, min_stability_margin).
    """
    coord = _coord_matrix_for_cover(curve, kummer)
    FK = kummer.F_K
    dFK = [p4_deriv(FK, j) for j in range(4)]
    N_flat = [kummer.N[i][j] for i in range(6) for j in range(6)]
    rows: List[Dict[str, object]] = []
    totals_h = [{name: 1 for name in targets} for _ in range(4)]
    global_min_margin = INF

    for p in primes:
        # Escalate precision automatically if margin < min_margin_bits
        success_row = None
        for prec, lift_z, lift_r in [(300, 80, 100), (600, 160, 200), (1000, 260, 300)]:
            z_p, meta = _make_padic_point(curve, kummer, coord, selmer, eps5, p, prec=prec, variant=0)
            za = [q.lift_q(lift_z) for q in z_p]
            normal = next((i for i in range(4) if za[i] == 1), None)
            if normal is None or any(vp_q(q, p) < 0 for q in za):
                continue
            fv = p4_eval(FK, za)
            vf = vp_q(fv, p)
            cands = []
            for j in range(4):
                if j != normal:
                    dv = p4_eval(dFK[j], za)
                    if dv != 0:
                        cands.append((vp_q(dv, p), j))
            if not cands:
                continue
            vd, hvar = min(cands)
            if vf <= 2 * vd:
                continue
            delta = lift_z if vf >= INF else vf - vd

            nmin = min(vp_q(c, p) for poly in N_flat for c in poly.values())
            N_vals = [p4_eval(poly, za) for poly in N_flat]
            pivots = [j for j in range(6) if N_vals[6 * j + j] != 0 and is_sq_local(N_vals[6 * j + j], p)]
            if not pivots:
                continue
            pivot = min(pivots, key=lambda j: vp_q(N_vals[6 * j + j], p))
            r_p = Padic.from_q(N_vals[6 * pivot + pivot], p, prec).sqrt()
            rt = r_p.lift_q(lift_r)
            vr = vp_q(rt, p)
            center = N_vals[6 * pivot + pivot]
            err_rsq = min(vp_q(rt * rt - center, p), delta + nmin)
            v2 = vp_q(Q(2), p)
            if err_rsq <= 2 * (v2 + vr):
                continue
            dr = err_rsq - v2 - vr
            y = [N_vals[6 * i + pivot] / rt for i in range(6)]
            dy = [min(delta + nmin - vr, vp_q(N_vals[6 * i + pivot], p) + dr - 2 * vr) for i in range(6)]

            # Check all 4 hyperplanes and both odd sheets
            row_min_margin = INF
            hp_products: List[Dict[str, int]] = []
            ok_all = True
            for h in range(4):
                sheet_prods = []
                for sign in (1, -1):
                    fs: List[Fraction] = []
                    for tors in range(4):
                        fn = all_functions[tors][h]
                        ev = p4_eval(fn.even_terms, za)
                        val = ev + sign * sum(a * b for a, b in zip(fn.odd_coefficients, y))
                        if val == 0:
                            ok_all = False
                            break
                        ev_min = min(vp_q(c, p) for c in fn.even_terms.values()) if fn.even_terms else INF
                        odd_errs = [vp_q(a, p) + err for a, err in zip(fn.odd_coefficients, dy) if a != 0]
                        err = min([delta + ev_min] + odd_errs)
                        margin = err - vp_q(val, p) - 2 * v2
                        if margin < min_margin_bits:
                            ok_all = False
                            break
                        row_min_margin = min(row_min_margin, margin)
                        fs.append(val)
                    if not ok_all:
                        break
                    hs = {
                        name: prod(hilbert_symbol(a, Q(b), p) for a, b in zip(fs, chars))
                        for name, chars in targets.items()
                    }
                    sheet_prods.append(hs)
                if not ok_all:
                    break
                if sheet_prods[0] != sheet_prods[1]:
                    raise RuntimeError(f"Odd-sheet mismatch at p={p}, hyperplane={h}")
                hp_products.append(sheet_prods[0])

            if ok_all:
                success_row = (
                    {
                        "p": p,
                        "variant": 0,
                        "point_metadata": meta,
                        "coordinates": [str(q) for q in za],
                        "fixed_affine_coordinate": normal,
                        "hensel_variable": hvar,
                        "hensel_initial_residual_valuation": None if vf >= INF else int(vf),
                        "hensel_derivative_valuation": int(vd),
                        "coordinate_error_valuation": int(delta),
                        "odd_pivot": pivot,
                        "odd_root_approximation": str(rt),
                        "min_margin": int(row_min_margin),
                        "hyperplane_products": hp_products,
                    },
                    hp_products,
                    row_min_margin,
                )
                break

        if success_row is None:
            raise RuntimeError(f"Refused prime p={p}: could not achieve stability margin >= {min_margin_bits}")
        row_dict, hp_products, row_min_margin = success_row
        rows.append(row_dict)
        global_min_margin = min(global_min_margin, row_min_margin)
        for h in range(4):
            for name, val in hp_products[h].items():
                totals_h[h][name] *= val

    return rows, totals_h, global_min_margin


# ---------------------------------------------------------------------------
# Certified real-place interval ball evaluation (1024 / 2048 bits via mpmath.iv)
# ---------------------------------------------------------------------------

def evaluate_real_place(
    curve: CurveModel,
    kummer: KummerModel,
    selmer: SelmerResult,
    eps5: Sequence[Fraction],
    all_functions: Sequence[Sequence[PairingFunctionData]],
    targets: Dict[str, List[int]],
    prec_bits: int = 1024,
) -> Tuple[List[Dict[str, object]], List[Dict[str, int]]]:
    """Port of direct_pairing_real_1221.py using certified mpmath.iv interval arithmetic.
    Evaluates all 4 hyperplanes, all 4 variants, and both odd sheets.
    """
    import mpmath
    mpmath.iv.prec = prec_bits
    iv = mpmath.iv

    def to_iv(q: Fraction) -> object:
        q = Q(q)
        return iv.mpf(q.numerator) / iv.mpf(q.denominator)

    W = curve.quintic_roots
    ee = curve.roots_e
    c_sc = curve.quintic_scale
    off = curve.quintic_offset
    f_quintic = curve.F_poly()
    df_quintic = upoly_deriv(f_quintic)
    eps6 = list(kummer.cover.xi_vals)
    coord = _coord_matrix_for_cover(curve, kummer)

    real_cert = next(lc for lc in selmer.local_certificates if lc.place == 0)
    bs = [w.vector for w in real_cert.witnesses]
    target = tobits(vecloc(eps5[:4], 0))
    masks = [m for m in range(1 << len(bs)) if _sum_bits(bs, m) == target]
    assert len(masks) == 1
    selected = [Q(real_cert.witnesses[i].w) for i in range(len(bs)) if (masks[0] >> i) & 1]

    w0 = Q(max(W) + 1)
    while w0 in selected or upoly_eval(f_quintic, w0) <= 0:
        w0 += 1
    q0 = upoly_eval(f_quintic, w0)
    rt_q0 = is_square_q(q0)

    # Exact arithmetic in F = Q(sqrt(q0)) represented as pairs (a, b) = a + b*zeta, zeta^2 = q0
    def qf_add(x: Tuple[Fraction, Fraction], y: Tuple[Fraction, Fraction]) -> Tuple[Fraction, Fraction]:
        return (x[0] + y[0], x[1] + y[1])

    def qf_sub(x: Tuple[Fraction, Fraction], y: Tuple[Fraction, Fraction]) -> Tuple[Fraction, Fraction]:
        return (x[0] - y[0], x[1] - y[1])

    def qf_mul(x: Tuple[Fraction, Fraction], y: Tuple[Fraction, Fraction]) -> Tuple[Fraction, Fraction]:
        return (x[0] * y[0] + q0 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def qf_inv(x: Tuple[Fraction, Fraction]) -> Tuple[Fraction, Fraction]:
        norm = x[0] * x[0] - q0 * x[1] * x[1]
        return (x[0] / norm, -x[1] / norm)

    def qf_is_zero(x: Tuple[Fraction, Fraction]) -> bool:
        return x[0] == 0 and x[1] == 0

    QF0 = (Q(0), Q(0))
    QF1 = (Q(1), Q(0))
    y0_qf = (rt_q0, Q(0)) if rt_q0 is not None else (Q(0), Q(1))

    # Build Mumford polynomials u(t), v(t) over F[t]
    def qp_trim(p: List[Tuple[Fraction, Fraction]]) -> List[Tuple[Fraction, Fraction]]:
        out = list(p)
        while len(out) > 1 and qf_is_zero(out[-1]):
            out.pop()
        return out

    def qp_add(a: List[Tuple[Fraction, Fraction]], b: List[Tuple[Fraction, Fraction]]) -> List[Tuple[Fraction, Fraction]]:
        n = max(len(a), len(b))
        return qp_trim([qf_add(a[i] if i < len(a) else QF0, b[i] if i < len(b) else QF0) for i in range(n)])

    def qp_sub(a: List[Tuple[Fraction, Fraction]], b: List[Tuple[Fraction, Fraction]]) -> List[Tuple[Fraction, Fraction]]:
        n = max(len(a), len(b))
        return qp_trim([qf_sub(a[i] if i < len(a) else QF0, b[i] if i < len(b) else QF0) for i in range(n)])

    def qp_mul(a: List[Tuple[Fraction, Fraction]], b: List[Tuple[Fraction, Fraction]]) -> List[Tuple[Fraction, Fraction]]:
        out = [QF0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if not qf_is_zero(x):
                for j, y in enumerate(b):
                    if not qf_is_zero(y):
                        out[i + j] = qf_add(out[i + j], qf_mul(x, y))
        return qp_trim(out)

    def qp_divmod(a: List[Tuple[Fraction, Fraction]], b: List[Tuple[Fraction, Fraction]]) -> Tuple[List[Tuple[Fraction, Fraction]], List[Tuple[Fraction, Fraction]]]:
        a, b = qp_trim(a), qp_trim(b)
        db = len(b) - 1 if not qf_is_zero(b[-1]) else -1
        da = len(a) - 1 if not qf_is_zero(a[-1]) else -1
        if da < db:
            return [QF0], a
        q = [QF0] * (da - db + 1)
        r = list(a)
        lc_inv = qf_inv(b[db])
        for i in range(da - db, -1, -1):
            if len(r) > i + db and not qf_is_zero(r[i + db]):
                co = qf_mul(r[i + db], lc_inv)
                q[i] = co
                for j in range(db + 1):
                    r[i + j] = qf_sub(r[i + j], qf_mul(co, b[j]))
        return qp_trim(q), qp_trim(r)

    from .arith import upoly_divmod, upoly_mul
    # Collect data: each selected point (could be torsion or non-torsion real point) + double of w0
    # Note: if selected contains a non-Weierstrass point with F(a) > 0, handle it cleanly;
    # for split curves all real witnesses are Weierstrass points (F(a) = 0) unless none found.
    u_q = [Q(1)]
    data_real: List[Tuple[Fraction, int, List[Tuple[Fraction, Fraction]]]] = []
    for a in selected:
        fa = upoly_eval(f_quintic, a)
        if fa != 0:
            raise RuntimeError("Non-Weierstrass real witness not supported in quadratic field F")
        data_real.append((a, 1, [QF0]))
        u_q = upoly_mul(u_q, [-a, Q(1)])
    df_w0_q = upoly_eval(df_quintic, w0)
    data_real.append((w0, 2, [y0_qf, qf_mul((df_w0_q / 2, Q(0)), qf_inv(y0_qf))]))
    u_q = upoly_mul(u_q, upoly_mul([-w0, Q(1)], [-w0, Q(1)]))

    u_f = [(co, Q(0)) for co in u_q]
    v_f = [QF0]
    for a, m, vc in data_real:
        mod_q = [Q(1)]
        for _ in range(m):
            mod_q = upoly_mul(mod_q, [-a, Q(1)])
        other_q, _ = upoly_divmod(u_q, mod_q)
        inv_q = _upoly_inv_mod_q(other_q, mod_q)
        prod_q = upoly_mul(other_q, inv_q)
        prod_f = [(co, Q(0)) for co in prod_q]
        if m == 1:
            loc_f = [vc[0]]
        else:
            loc_f = [qf_sub(vc[0], qf_mul(vc[1], (a, Q(0)))), vc[1]]
        _, term = qp_divmod(qp_mul(prod_f, loc_f), u_f)
        v_f = qp_add(v_f, term)
    _, v_f = qp_divmod(v_f, u_f)

    ff_f = [(co, Q(0)) for co in f_quintic]
    while len(u_f) - 1 > 2:
        qq, rem = qp_divmod(qp_sub(ff_f, qp_mul(v_f, v_f)), u_f)
        assert len(rem) == 1 and qf_is_zero(rem[0])
        lc_inv = qf_inv(qq[-1])
        u_f = [qf_mul(co, lc_inv) for co in qq]
        _, v_f = qp_divmod([qf_sub(QF0, co) for co in v_f], u_f)

    deg_u = len(u_f) - 1
    assert deg_u in (1, 2)
    # Pull back u_f under W = c_sc / (g - e6) + off
    dg_f = [(-ee[5], Q(0)), QF1]
    c_off_dg = [(c_sc - off * ee[5], Q(0)), (off, Q(0))]
    U_f = [QF0]
    for i in range(deg_u + 1):
        term = [u_f[i]]
        for _ in range(i):
            term = qp_mul(term, c_off_dg)
        for _ in range(deg_u - i):
            term = qp_mul(term, dg_f)
        U_f = qp_add(U_f, term)
    if deg_u == 1:
        U_f = qp_mul(U_f, dg_f)

    def qp_eval_f(poly: List[Tuple[Fraction, Fraction]], x: Fraction) -> Tuple[Fraction, Fraction]:
        res = QF0
        xq = (x, Q(0))
        for co in reversed(poly):
            res = qf_add(qf_mul(res, xq), co)
        return res

    U_e6 = qp_eval_f(U_f, ee[5])
    sc_f = qf_mul((eps6[5], Q(0)), qf_inv(U_e6))
    U_f = [qf_mul(co, sc_f) for co in U_f]

    # Embed F -> mpmath.iv at prec_bits bits
    rt0_iv = iv.sqrt(to_iv(q0))

    def emb(x: Tuple[Fraction, Fraction]) -> object:
        return to_iv(x[0]) + to_iv(x[1]) * rt0_iv

    sq_iv = [emb(qf_mul(qp_eval_f(U_f, ei), (Q(1) / ep, Q(0)))) for ei, ep in zip(ee, eps6)]
    for i, a_iv in enumerate(sq_iv):
        if not (a_iv > 0):
            raise RuntimeError(f"Real root square {i} is not strictly positive: {a_iv}")

    GG_iv = [[to_iv(x) for x in row] for row in fixed_G_matrix(pf=False)]
    HH_norm = mat_scale(kummer.cover.HH, Q(1) / kummer.cover.lam)
    HH_iv = [[to_iv(x) for x in row] for row in HH_norm]
    coord_iv = [[to_iv(x) for x in row] for row in coord]
    f6_iv = to_iv(Q(curve.integral_sextic[6]))

    def asm4_iv(u: List[object]) -> List[List[object]]:
        z0 = iv.mpf(0)
        return [
            [z0, u[0], u[1], u[3]],
            [-u[0], z0, u[2], -u[4]],
            [-u[1], -u[2], z0, u[5]],
            [-u[3], u[4], -u[5], z0],
        ]

    def det3_iv(M: List[List[object]]) -> object:
        return (
            M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
        )

    def eval_p4_iv(poly: Poly4, z: List[object]) -> object:
        s = iv.mpf(0)
        for (e0, e1, e2, e3), co in poly.items():
            s += to_iv(co) * (z[0] ** e0) * (z[1] ** e1) * (z[2] ** e2) * (z[3] ** e3)
        return s

    real_rows: List[Dict[str, object]] = []
    hp_results: List[Dict[str, int]] = [{} for _ in range(4)]

    for variant in range(4):
        rr = [iv.sqrt(a) for a in sq_iv]
        if variant & 1:
            rr[0] = -rr[0]
            rr[1] = -rr[1]
        if variant & 2:
            rr[2] = -rr[2]
            rr[3] = -rr[3]
        lifted = False
        for parity in (0, 1):
            trial = list(rr)
            if parity == 1:
                trial[0] = -trial[0]
            pt = [sum((coord_iv[r][k] * trial[k] for k in range(6)), iv.mpf(0)) for r in range(6)]
            Hpt = [sum((HH_iv[r][k] * pt[k] for k in range(6)), iv.mpf(0)) for r in range(6)]
            w = [sum((GG_iv[r][k] * Hpt[k] for k in range(6)), iv.mpf(0)) for r in range(6)]
            A_stack = asm4_iv(pt) + asm4_iv(w)
            z_iv = None
            for r_idx in combinations(range(8), 3):
                B_sub = [A_stack[r] for r in r_idx]
                vv = []
                for j in range(4):
                    cols = [c for c in range(4) if c != j]
                    d = det3_iv([[B_sub[r][c] for c in cols] for r in range(3)])
                    vv.append(-d if (j & 1) else d)
                jj = next((j for j in range(4) if not (0 in vv[j])), None)
                if jj is not None:
                    z_iv = [x / vv[jj] for x in vv]
                    break
            if z_iv is None:
                continue
            # Verify A_stack * z_iv contains zero
            assert all(0 in sum((A_stack[r][c] * z_iv[c] for c in range(4)), iv.mpf(0)) for r in range(8))

            # Evaluate odd product N(z_iv)
            x1, x2, x3, x4 = z_iv
            z0 = iv.mpf(0)
            LM = [
                [z0, z0, x4, z0, x3, x2],
                [z0, -x4, z0, x3, z0, -x1],
                [x4, z0, z0, -x2, -x1, z0],
                [-x3, x2, -x1, z0, z0, z0],
            ]
            LH = [[sum((LM[r][k] * HH_iv[k][c] for k in range(6)), z0) for c in range(6)] for r in range(4)]
            Push = [[sum((LH[r][k] * LM[c][k] for k in range(6)), z0) for c in range(4)] for r in range(4)]
            N_iv = [
                [
                    -f6_iv * (Push[r[0]][s[0]] * Push[r[1]][s[1]] - Push[r[0]][s[1]] * Push[r[1]][s[0]])
                    for s in WEDGE_IDX_PF_FALSE
                ]
                for r in WEDGE_IDX_PF_FALSE
            ]
            j_piv = next((j for j in range(6) if N_iv[j][j] > 0), None)
            if j_piv is None:
                continue
            yt = iv.sqrt(N_iv[j_piv][j_piv])
            yy = [N_iv[i][j_piv] / yt for i in range(6)]
            # Verify yy[i]*yy[j] - N_iv[i][j] contains 0
            assert all(0 in (yy[i] * yy[j] - N_iv[i][j]) for i in range(6) for j in range(6))

            hp_data = []
            for h in range(4):
                sheet_rows = []
                for sign in (1, -1):
                    fs_balls = []
                    fsigns = []
                    for tors in range(4):
                        fn = all_functions[tors][h]
                        ev = eval_p4_iv(fn.even_terms, z_iv)
                        od = sum((to_iv(co) * yi for co, yi in zip(fn.odd_coefficients, yy)), z0)
                        val = ev + (od if sign == 1 else -od)
                        if 0 in val:
                            raise RuntimeError(
                                f"Real ball contains zero at variant={variant}, h={h}, sign={sign}, tors={tors}"
                            )
                        fsigns.append(1 if val > 0 else -1)
                        # Store exact interval endpoints [lo, hi] as clean scalar decimal strings
                        lo_mp = mpmath.mpf(val._mpi_[0])
                        hi_mp = mpmath.mpf(val._mpi_[1])
                        fs_balls.append([mpmath.nstr(lo_mp, 40), mpmath.nstr(hi_mp, 40)])
                    hs = {
                        name: int(prod(-1 if (s < 0 and ch < 0) else 1 for s, ch in zip(fsigns, chars)))
                        for name, chars in targets.items()
                    }
                    sheet_rows.append({
                        "sheet": sign,
                        "function_signs": fsigns,
                        "products": hs,
                        "balls": fs_balls,
                    })
                # Both sheets must agree
                if sheet_rows[0]["products"] != sheet_rows[1]["products"]:
                    raise RuntimeError(f"Real odd-sheet mismatch at variant={variant}, h={h}")
                if not hp_results[h]:
                    hp_results[h] = dict(sheet_rows[0]["products"])
                elif hp_results[h] != sheet_rows[0]["products"]:
                    raise RuntimeError(f"Real variant mismatch at variant={variant}, h={h}")
                hp_data.append({"hyperplane": h, "sheets": sheet_rows})

            real_rows.append({
                "variant": variant,
                "parity_adjustment": parity,
                "precision_bits": prec_bits,
                "hyperplanes": hp_data,
            })
            lifted = True
            break
        if not lifted:
            raise RuntimeError(f"No real lift found for variant {variant}")

    return real_rows, hp_results
