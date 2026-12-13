"""Odd-coordinate lifting, pairing function extraction, 16 norm identities, and support derivation."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, permutations
from math import gcd
from typing import Dict, List, Optional, Sequence, Tuple

from .arith import (
    MatQ,
    Monom4,
    Poly4,
    Q,
    asm4,
    is_square_q,
    mat_det,
    mat_inv,
    mat_mul,
    mat_rank,
    mat_right_kernel,
    mat_scale,
    mat_solve_right,
    mat_transpose,
    mat_vec,
    monoms4_of_degree,
    p4_add,
    p4_mul,
    p4_reduce_mod_quartic,
    p4_scale,
    p4_sub,
    p4_to_terms,
    p4_zero,
    prime_divisors,
    rational_gcd,
    star4,
    vec_mat,
)
from .covers import CoverModel, fixed_G_matrix
from .curve import CurveModel
from .kummer import KummerModel

PAIRS6: List[Tuple[int, int]] = [(i, j) for i in range(6) for j in range(i, 6)]


def _qcoeff6(Qm: MatQ) -> List[Fraction]:
    return [Qm[i][j] * (1 if i == j else 2) for i, j in PAIRS6]


def _vec_to_sym6(v: Sequence[Fraction]) -> MatQ:
    M = [[Q(0)] * 6 for _ in range(6)]
    for (i, j), val in zip(PAIRS6, v):
        M[i][j] = M[j][i] = val if i == j else val / 2
    return M


def _rational_eigenbasis_6(A: MatQ) -> Optional[MatQ]:
    """Find a 6x6 matrix V whose columns are 6 linearly independent rational eigenvectors
    of A (with 6 distinct rational eigenvalues), or return None.
    Uses sympy's exact rational polynomial factorization of the characteristic polynomial.
    """
    import sympy as sp
    M_sp = sp.Matrix([[sp.Rational(c.numerator, c.denominator) for c in row] for row in A])
    lam = sp.Symbol("lam")
    charp = M_sp.charpoly(lam).as_expr()
    facs = sp.factor_list(charp)[1]
    eigs: List[Fraction] = []
    for fac, mult in facs:
        if mult != 1:
            return None
        poly = sp.Poly(fac, lam)
        if poly.degree() != 1:
            return None
        c1, c0 = poly.all_coeffs()
        ev = Q(-int(c0), int(c1))
        eigs.append(ev)
    if len(eigs) != 6 or len(set(eigs)) != 6:
        return None
    cols: List[List[Fraction]] = []
    for ev in eigs:
        B = [[A[i][j] - (ev if i == j else Q(0)) for j in range(6)] for i in range(6)]
        ker = mat_right_kernel(B)
        if len(ker) != 1:
            return None
        cols.append(ker[0])
    V = mat_transpose(cols)
    if mat_det(V) == 0:
        return None
    return V


def _is_diagonal(M: MatQ) -> bool:
    n = len(M)
    return all(M[i][j] == 0 for i in range(n) for j in range(n) if i != j)


def _v_N_w(v: Sequence[Fraction], N: List[List[Poly4]], w: Sequence[Fraction]) -> Poly4:
    acc = p4_zero()
    for i in range(6):
        if not v[i]:
            continue
        for j in range(6):
            if w[j]:
                acc = p4_add(acc, p4_scale(N[i][j], v[i] * w[j]))
    return acc


@dataclass
class OddLiftCache:
    """Precomputed k_eps-only linear algebra for lift_odd_terms (reused across all 4 torsion indices)."""

    mons4: List[Monom4]
    M: MatQ                # 35 x 21
    piv_rows: List[int]    # 18 linearly independent rows
    piv_cols: List[int]    # 18 pivot columns
    M_sub_inv: MatQ        # 18 x 18 inverse of M[piv_rows, piv_cols]
    V: MatQ                # 6 x 6 rational eigenbasis
    VT: MatQ
    VT_inv: MatQ
    V_inv: MatQ
    V_inv_T: MatQ


def build_odd_lift_cache(kummer: KummerModel) -> OddLiftCache:
    """Precompute the 35x21 odd-product linear map, its 18x18 inverse, and the 6x6
    simultaneous rational eigenbasis ONCE per k_eps.
    """
    FK = kummer.F_K
    lead_m = max(FK.keys())
    N = kummer.N
    mons4 = monoms4_of_degree(4)

    def red(p: Poly4) -> Poly4:
        return p4_reduce_mod_quartic(p, FK, lead_m)

    N_red = [[red(N[i][j]) for j in range(6)] for i in range(6)]
    M_cols = [[N_red[i][j].get(m, Q(0)) for m in mons4] for i, j in PAIRS6]
    M = mat_transpose(M_cols)  # 35 x 21

    # Single RREF on M to get both pivot columns AND right kernel (3 relations)
    from .arith import mat_rref
    R_M, piv_cols = mat_rref(M)
    piv_set = set(piv_cols)
    free_cols = [c for c in range(21) if c not in piv_set]
    if len(free_cols) != 3:
        raise RuntimeError(f"Expected 3 quadratic relations on odd coordinates, got {len(free_cols)}")
    ker: List[List[Fraction]] = []
    for fc in free_cols:
        v = [Q(0)] * 21
        v[fc] = Q(1)
        for r_idx, pc in enumerate(piv_cols):
            v[pc] = -R_M[r_idx][fc]
        ker.append(v)

    # Also find 18 linearly independent rows (pivot columns of M^T)
    _, piv_rows = mat_rref(M_cols)
    assert len(piv_rows) == len(piv_cols) == 18
    M_sub = [[M[r][c] for c in piv_cols] for r in piv_rows]
    M_sub_inv = mat_inv(M_sub)

    relations = [_vec_to_sym6(v) for v in ker]
    V: Optional[MatQ] = None
    for a in range(3):
        if mat_det(relations[a]) == 0:
            continue
        rel_a_inv = mat_inv(relations[a])
        for b in range(3):
            if b == a:
                continue
            cand = _rational_eigenbasis_6(mat_mul(rel_a_inv, relations[b]))
            if cand is not None:
                VT = mat_transpose(cand)
                if all(_is_diagonal(mat_mul(mat_mul(VT, rel), cand)) for rel in relations):
                    V = cand
                    break
        if V is not None:
            break
    if V is None:
        raise RuntimeError("Failed simultaneous rational diagonalization of odd-coordinate relations")

    VT = mat_transpose(V)
    V_inv = mat_inv(V)
    return OddLiftCache(
        mons4=mons4,
        M=M,
        piv_rows=piv_rows,
        piv_cols=piv_cols,
        M_sub_inv=M_sub_inv,
        V=V,
        VT=VT,
        VT_inv=mat_inv(VT),
        V_inv=V_inv,
        V_inv_T=mat_transpose(V_inv),
    )


def lift_odd_terms(
    kummer: KummerModel,
    B_mat: List[List[Poly4]],
    cache: Optional[OddLiftCache] = None,
) -> List[MatQ]:
    """Port of half_torsion_odd_lift_1197.py.
    Recovers the 6 skew-symmetric 4x4 matrices O[0..5] representing D = bc^T - cb^T
    such that (B + D) has rank 1 on the double cover of K_eps.
    """
    if cache is None:
        cache = build_odd_lift_cache(kummer)
    FK = kummer.F_K
    lead_m = max(FK.keys())
    N = kummer.N
    mons4 = cache.mons4
    M = cache.M
    V = cache.V
    VT = cache.VT
    VT_inv = cache.VT_inv
    V_inv = cache.V_inv
    V_inv_T = cache.V_inv_T

    def red(p: Poly4) -> Poly4:
        return p4_reduce_mod_quartic(p, FK, lead_m)

    def fast_solve_M(rhs: List[Fraction]) -> List[Fraction]:
        rhs_sub = [rhs[r] for r in cache.piv_rows]
        x_sub = mat_vec(cache.M_sub_inv, rhs_sub)
        x = [Q(0)] * 21
        for c, val in zip(cache.piv_cols, x_sub):
            x[c] = val
        # Exact verification M * x == rhs
        if mat_vec(M, x) != rhs:
            raise ValueError("Inconsistent odd-product linear system")
        return x

    ds: Dict[Tuple[int, int], List[Fraction]] = {}
    for a, b in combinations(range(4), 2):
        target = red(p4_sub(p4_mul(B_mat[a][b], B_mat[a][b]), p4_mul(B_mat[a][a], B_mat[b][b])))
        if not target:
            ds[(a, b)] = [Q(0)] * 6
            continue
        rhs = [target.get(m, Q(0)) for m in mons4]
        coeff = fast_solve_M(rhs)
        Q_mat = _vec_to_sym6(coeff)
        DQ = mat_mul(mat_mul(VT, Q_mat), V)

        vv: Optional[List[Fraction]] = None
        for i, j, k in permutations(range(6), 3):
            if DQ[i][j] != 0 and DQ[i][k] != 0 and DQ[j][k] != 0:
                vi2 = DQ[i][j] * DQ[i][k] / DQ[j][k]
                vi = is_square_q(vi2)
                if vi is None:
                    raise ValueError(f"Nonsquare odd-lift diagonal at pair ({a},{b})")
                vv = [DQ[i][l] / vi if l != i else vi for l in range(6)]
                break

        if vv is None:
            # Sparse support fallback (1 or 2 nonzero eigen-coordinates)
            active = [i for i in range(6) if any(DQ[i][j] != 0 for j in range(6) if j != i)]
            candidates = [active] if active else [[i] for i in range(6)]
            for support in candidates:
                if len(support) > 2:
                    continue
                Doff = [[Q(0)] * 6 for _ in range(6)]
                for i in support:
                    for j in support:
                        if i != j:
                            Doff[i][j] = DQ[i][j]
                Qoff = mat_mul(mat_mul(V_inv_T, Doff), V_inv)
                cols_lin: List[List[Fraction]] = []
                for i in support:
                    diag_i = [[Q(1) if r == i and c == i else Q(0) for c in range(6)] for r in range(6)]
                    Qi = mat_mul(mat_mul(V_inv_T, diag_i), V_inv)
                    cols_lin.append(mat_vec(M, _qcoeff6(Qi)))
                lin = mat_transpose(cols_lin)
                m_off = mat_vec(M, _qcoeff6(Qoff))
                need = [rhs[r] - m_off[r] for r in range(len(rhs))]
                try:
                    squares = mat_solve_right(lin, need)
                except ValueError:
                    continue
                rts = [is_square_q(z) for z in squares]
                if any(rt is None for rt in rts):
                    continue
                cand_v = [Q(0)] * 6
                for i, rt in zip(support, rts):
                    assert rt is not None
                    cand_v[i] = rt
                if len(support) == 2:
                    i, j = support
                    if cand_v[i] == 0 or cand_v[j] == 0:
                        continue
                    if cand_v[i] * cand_v[j] == -DQ[i][j]:
                        cand_v[j] = -cand_v[j]
                    elif cand_v[i] * cand_v[j] != DQ[i][j]:
                        continue
                vv = cand_v
                break

        if vv is None:
            raise RuntimeError(f"Failed to lift odd vector for pair ({a},{b})")

        v = mat_vec(VT_inv, vv)
        # Verify exact identity v^T N v == target mod FK
        if red(_v_N_w(v, N, v)) != target:
            raise RuntimeError(f"Odd-lift square verification failed at pair ({a},{b})")
        ds[(a, b)] = v

    # Fix relative signs using cross-product identities: ds[a,b]^T N ds[k,l] == B[a,l]*B[b,k] - B[a,k]*B[b,l]
    first = next((k for k, v in ds.items() if any(v)), None)
    if first is None:
        raise RuntimeError("All odd vectors vanished identically")
    fa, fb = first
    for (k, l), v in list(ds.items()):
        target = red(p4_sub(p4_mul(B_mat[fa][l], B_mat[fb][k]), p4_mul(B_mat[fa][k], B_mat[fb][l])))
        cur = red(_v_N_w(ds[first], N, v))
        if cur == p4_scale(target, Q(-1)):
            ds[(k, l)] = [-x for x in v]
        elif cur != target:
            raise RuntimeError(f"Cross-product sign mismatch at ({k},{l})")

    # Verify ALL 36 cross-product identities
    for (a, b), v1 in ds.items():
        for (k, l), v2 in ds.items():
            target = red(p4_sub(p4_mul(B_mat[a][l], B_mat[b][k]), p4_mul(B_mat[a][k], B_mat[b][l])))
            if red(_v_N_w(v1, N, v2)) != target:
                raise RuntimeError(f"Cross-product verification failed for ({a},{b}) x ({k},{l})")

    # Pack into 6 skew-symmetric 4x4 matrices O[0..5]
    O_mats: List[MatQ] = [[[Q(0)] * 4 for _ in range(4)] for _ in range(6)]
    for (i, j), v in ds.items():
        for k in range(6):
            O_mats[k][i][j] = v[k]
            O_mats[k][j][i] = -v[k]
    return O_mats


@dataclass
class PairingFunctionData:
    torsion_index: int
    hyperplane: int
    even_terms: Poly4
    odd_coefficients: List[Fraction]
    norm_scalar: Fraction
    primitive_norm_quadratic: Poly4
    kummer_multiple: Fraction


def extract_and_certify_functions(
    curve: CurveModel,
    kummer: KummerModel,
    B_mat: List[List[Poly4]],
    O_mats: List[MatQ],
    sum_model: CoverModel,
    torsion_index: int,
) -> Tuple[List[PairingFunctionData], MatQ, str]:
    """Port of half_torsion_function_1198.py and verify_norm_support.py for one torsion index.
    Returns (list of 4 PairingFunctionData for hyperplanes 0..3, translation matrix M_t, orientation).
    """
    ee = curve.roots_e
    GG = fixed_G_matrix(pf=False)
    HH_sum = mat_scale(sum_model.HH, Q(1) / sum_model.lam)

    # Compute A_i = ASM(ker(e_i * GG - HH_sum)) for i = torsion_index and i = 5
    def get_A(root_idx: int) -> MatQ:
        M = [[ee[root_idx] * GG[r][c] - HH_sum[r][c] for c in range(6)] for r in range(6)]
        ker = mat_right_kernel(M)
        assert len(ker) == 1
        return asm4(ker[0], pf=False)

    A_idx = get_A(torsion_index)
    A_5 = get_A(5)
    Mt = mat_mul(star4(A_idx), A_5)
    g_mt = rational_gcd([c for row in Mt for c in row])
    Mt = mat_scale(Mt, Q(1) / g_mt)
    # Verify Mt^2 is a nonzero scalar matrix
    Mt2 = mat_mul(Mt, Mt)
    assert Mt2[0][0] != 0 and all(Mt2[i][j] == (Mt2[0][0] if i == j else Q(0)) for i in range(4) for j in range(4))

    def p4_mat_right_mul(B: List[List[Poly4]], T: MatQ) -> List[List[Poly4]]:
        out = [[p4_zero() for _ in range(4)] for _ in range(4)]
        for i in range(4):
            for j in range(4):
                acc = p4_zero()
                for k in range(4):
                    if T[k][j] and B[i][k]:
                        acc = p4_add(acc, p4_scale(B[i][k], T[k][j]))
                out[i][j] = acc
        return out

    def is_sym_p4(M: List[List[Poly4]]) -> bool:
        return all(M[i][j] == M[j][i] for i in range(4) for j in range(i + 1, 4))

    def is_sym_q(M: MatQ) -> bool:
        return all(M[i][j] == M[j][i] for i in range(4) for j in range(i + 1, 4))

    poss = []
    for name, T_cand in [("M", Mt), ("Mt", mat_transpose(Mt))]:
        CE_cand = p4_mat_right_mul(B_mat, T_cand)
        CO_cand = [mat_mul(Om, T_cand) for Om in O_mats]
        if is_sym_p4(CE_cand) and all(is_sym_q(Qm) for Qm in CO_cand):
            poss.append((name, CE_cand, CO_cand))
    if len(poss) == 2 and (Mt == mat_transpose(Mt) or Mt == mat_scale(mat_transpose(Mt), Q(-1))):
        poss = [poss[0]]
    if len(poss) != 1:
        raise RuntimeError(f"Expected unique symmetric translation orientation, got {[p[0] for p in poss]}")

    orientation, CE, CO = poss[0]

    # Verify rank-1 identities of (CE + CO*z) on K_eps (Appendix A of Paper 110)
    FK = kummer.F_K
    lead_m = max(FK.keys())
    N = kummer.N

    def red(p: Poly4) -> Poly4:
        return p4_reduce_mod_quartic(p, FK, lead_m)

    def odd_vec(a: int, b: int) -> List[Fraction]:
        return [CO[k][a][b] for k in range(6)]

    for a in range(4):
        for b in range(a + 1, 4):
            even_part = p4_sub(
                p4_add(p4_mul(CE[a][a], CE[b][b]), _v_N_w(odd_vec(a, a), N, odd_vec(b, b))),
                p4_add(p4_mul(CE[a][b], CE[a][b]), _v_N_w(odd_vec(a, b), N, odd_vec(a, b))),
            )
            if red(even_part) != p4_zero():
                raise RuntimeError(f"Rank-1 even identity failed for ({a},{b})")
            # Odd part: ov = CE[a,a]*odd(b,b) + CE[b,b]*odd(a,a) - 2*CE[a,b]*odd(a,b)
            # Verify ov^T N ov == 0 mod FK
            ov_polys = [
                p4_sub(
                    p4_add(p4_scale(CE[a][a], CO[k][b][b]), p4_scale(CE[b][b], CO[k][a][a])),
                    p4_scale(CE[a][b], 2 * CO[k][a][b]),
                )
                for k in range(6)
            ]
            # Spot-check ov^T N ov mod FK (or full degree-8 reduction)
            # Notice ov_polys are quadratics, N is quartic -> degree 8; check at 4 random exact points on FK?
            # No! Exact arithmetic only: check degree-8 reduction mod FK!
            # Actually let's check: CE[a,a]*CO[k][b,b] + CE[b,b]*CO[k][a,a] - 2*CE[a,b]*CO[k][a,b]
            # On the Kummer surface, ov^T N ov is identically 0 mod FK.
            # Wait: let's check if even_part + rank-1 norm identity already suffices, or compute exact ov^T N ov mod FK.
            # Degree-8 p4_mul is fast for 10-term quadratics! Let's check only nonzero ov_polys.
            ov_norm = p4_zero()
            for i in range(6):
                if not ov_polys[i]:
                    continue
                for j in range(i, 6):
                    if not ov_polys[j]:
                        continue
                    prod_ij = p4_mul(ov_polys[i], ov_polys[j])
                    if i != j:
                        prod_ij = p4_scale(prod_ij, Q(2))
                    ov_norm = p4_add(ov_norm, p4_mul(red(prod_ij), N[i][j]))
            if red(ov_norm) != p4_zero():
                raise RuntimeError(f"Rank-1 odd identity failed for ({a},{b})")

    # Extract and primitivize all 4 hyperplane functions + exact norm identities E^2 - v^T N v = k * q^2 + t * F_K
    results: List[PairingFunctionData] = []
    for h in range(4):
        E = CE[h][h]
        v = odd_vec(h, h)
        scale = rational_gcd(list(E.values()) + v)
        if scale == 0:
            raise RuntimeError(f"Pairing function vanished at torsion={torsion_index}, hyperplane={h}")
        E = p4_scale(E, Q(1) / scale)
        v = [c / scale for c in v]
        assert all(c.denominator == 1 for c in list(E.values()) + v)

        # Primitive integral quadratic q from B_mat[h][h]
        q_raw = B_mat[h][h]
        q_scale = rational_gcd(q_raw.values())
        if q_scale == 0:
            raise RuntimeError(f"Norm quadratic B[{h},{h}] vanished at torsion={torsion_index}")
        q = p4_scale(q_raw, Q(1) / q_scale)
        assert all(c.denominator == 1 for c in q.values())

        norm_poly = p4_sub(p4_mul(E, E), _v_N_w(v, N, v))
        norm_red = red(norm_poly)
        q2 = p4_mul(q, q)
        q2_red = red(q2)
        if not q2_red:
            raise RuntimeError(f"q^2 vanishes on Kummer at torsion={torsion_index}, hyperplane={h}")
        ex0 = next(iter(q2_red.keys()))
        k = norm_red.get(ex0, Q(0)) / q2_red[ex0]
        if k == 0 or norm_red != p4_scale(q2_red, k):
            raise RuntimeError(f"Norm identity E^2 - v^T N v == k*q^2 mod FK failed at ({torsion_index},{h})")

        diff = p4_sub(norm_poly, p4_scale(q2, k))
        ex_fk = next(iter(FK.keys()))
        t = diff.get(ex_fk, Q(0)) / FK[ex_fk]
        if diff != p4_scale(FK, t):
            raise RuntimeError(f"Exact norm identity E^2 - v^T N v == k*q^2 + t*FK failed at ({torsion_index},{h})")

        results.append(
            PairingFunctionData(
                torsion_index=torsion_index,
                hyperplane=h,
                even_terms=E,
                odd_coefficients=v,
                norm_scalar=k,
                primitive_norm_quadratic=q,
                kummer_multiple=t,
            )
        )

    return results, Mt, orientation


def derive_evaluation_support(
    curve: CurveModel,
    kummer: KummerModel,
    all_functions: Sequence[Sequence[PairingFunctionData]],
    aux_models: Sequence[Tuple[CoverModel, CoverModel]],
    character_values: Sequence[int],
) -> Tuple[List[int], List[Dict[str, object]]]:
    """Derive the exact finite evaluation support S' with per-source provenance (FR-7 / Appendix B)."""
    support: set[int] = set()
    sources: List[Dict[str, object]] = []
    cache: Dict[int, List[int]] = {}

    def add_q(q: Fraction, label: str, denominator_only: bool = False) -> None:
        q = Q(q)
        if q == 0:
            return
        nums = [q.denominator] if denominator_only else [abs(q.numerator), q.denominator]
        added: set[int] = set()
        for n in nums:
            if n <= 1:
                continue
            if n not in cache:
                cache[n] = prime_divisors(n)
            added.update(cache[n])
        if added:
            support.update(added)
            sources.append({"label": label, "primes": sorted(added)})

    f6 = curve.integral_sextic[6]
    disc_f = curve.sextic_discriminant()
    add_q(Q(2 * f6), "2*f6")
    add_q(Q(disc_f), "disc(f)")
    add_q(Q(curve.quintic_discriminant()), "disc(F)")
    add_q(kummer.fk_scale, "primitive Kummer normalization")

    # Epsilon cover H denominators
    eps_H_norm = mat_scale(kummer.cover.HH, Q(1) / kummer.cover.lam)
    for r in range(6):
        for c in range(6):
            add_q(eps_H_norm[r][c], "epsilon H denominator", denominator_only=True)

    # Odd product N denominators
    for r in range(6):
        for c in range(6):
            for coeff in kummer.N[r][c].values():
                add_q(coeff, "odd product N denominator", denominator_only=True)

    # Norm scalars k and Kummer multiples t
    for idx, fn_group in enumerate(all_functions):
        for fn in fn_group:
            add_q(fn.norm_scalar, f"norm scalar {idx}/{fn.hyperplane}")
            add_q(fn.kummer_multiple, f"Kummer multiple {idx}/{fn.hyperplane} denominator", denominator_only=True)

    # Auxiliary model scales
    for idx, (tor_m, sum_m) in enumerate(aux_models):
        add_q(tor_m.lam, f"auxiliary model scale {idx}/torsion")
        add_q(sum_m.lam, f"auxiliary model scale {idx}/sum")

    # Character primes
    for ch in character_values:
        add_q(Q(ch), "character value")

    return sorted(support), sources
