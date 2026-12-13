"""2-covering quadric-intersection models, Fisher-Liu-Yan minimisation/reduction, and twisted addition."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import gcd, prod
from typing import Dict, List, Optional, Sequence, Tuple

from .arith import (
    MatQ,
    Poly4,
    Q,
    asm4,
    fp_left_kernel,
    fp_rref,
    is_square_q,
    isotropic_subspace_3,
    lagrange_interpolate,
    lcm,
    lll_gram,
    mat_add,
    mat_det,
    mat_eye,
    mat_inv,
    mat_mul,
    mat_rank,
    mat_right_kernel,
    mat_scale,
    mat_transpose,
    mat_vec,
    p4_add,
    p4_eval,
    p4_scale,
    p4_zero,
    prime_divisors,
    primitivize_vec,
    rational_gcd,
    smith_right_unimodular,
    star4,
    upoly_eval,
    upoly_from_roots,
    upoly_mul,
    upoly_sub,
    upoly_trim,
    vec_mat,
    vp_q,
    wedge6,
)
from .curve import CurveModel

# 21 quadratic monomials in 6 variables u_0..u_5 in lex order (i <= j)
QUAD6_PAIRS: List[Tuple[int, int]] = [(i, j) for i in range(6) for j in range(i, 6)]


def fixed_G_matrix(pf: bool = False) -> MatQ:
    """2 * SymmetricMatrix(u0*u5 +- u1*u4 + u2*u3).
    pf=False: u0*u5 + u1*u4 + u2*u3 (anti-diagonal 1s).
    pf=True:  u0*u5 - u1*u4 + u2*u3.
    """
    G = [[Q(0)] * 6 for _ in range(6)]
    G[0][5] = G[5][0] = Q(1)
    G[1][4] = G[4][1] = Q(-1 if pf else 1)
    G[2][3] = G[3][2] = Q(1)
    return G


def qform_to_coeffs(HH: MatQ) -> List[Fraction]:
    """Convert 2*Sym(H) to the 21 quadratic coefficients (coeff(u_i^2) = HH[i][i]/2, coeff(u_i u_j) = HH[i][j])."""
    return [HH[i][i] / 2 if i == j else HH[i][j] for i, j in QUAD6_PAIRS]


def coeffs_to_qform(coeffs: Sequence[Fraction]) -> MatQ:
    """Convert 21 quadratic coefficients to 2*Sym(H)."""
    HH = [[Q(0)] * 6 for _ in range(6)]
    for (i, j), v in zip(QUAD6_PAIRS, coeffs):
        q = Q(v)
        HH[i][j] = HH[j][i] = q * 2 if i == j else q
    return HH


def qform_transform(HH: MatQ, T: MatQ) -> MatQ:
    """Transform 2*Sym(H) under H -> H^T, i.e. T^T * HH * T."""
    return mat_mul(mat_mul(mat_transpose(T), HH), T)


def _poly_mat_det6(lam: Fraction, GG: MatQ, HH: MatQ) -> List[Fraction]:
    """Compute det(lam * x * GG - HH) as a degree-6 polynomial in x via Lagrange interpolation at 7 points."""
    xs = [Q(k) for k in range(7)]
    ys: List[Fraction] = []
    for x in xs:
        M = [[lam * x * GG[i][j] - HH[i][j] for j in range(6)] for i in range(6)]
        ys.append(mat_det(M))
    return lagrange_interpolate(xs, ys)


def is_model(f_coeffs: Sequence[Fraction], lam: Fraction, HH: MatQ, pf: bool = False) -> bool:
    """Verify det(lam * x * GG - HH) == -(lam^6 / f_6) * f(x) coefficient by coefficient."""
    GG = fixed_G_matrix(pf=pf)
    det_poly = _poly_mat_det6(Q(lam), GG, HH)
    f6 = Q(f_coeffs[6])
    scale = -(Q(lam) ** 6) / f6
    for k in range(7):
        lhs = det_poly[k] if k < len(det_poly) else Q(0)
        rhs = scale * Q(f_coeffs[k])
        if lhs != rhs:
            return False
    return True


def standardise_quadratic_form(GG_in: MatQ, target_det: Fraction) -> MatQ:
    """Port of StandardiseQuadraticForm(G, det) from genus2_model_tracking_1186.m.
    GG_in is 2*Sym(G). Returns T in GL_6(Q) with T^T * GG_in * T == fixed_G_matrix(pf=False)
    and det(T) == target_det.
    """
    target_det = Q(target_det)
    # 1. Find a 3D maximal isotropic subspace (rows of M_iso)
    M_iso = isotropic_subspace_3(GG_in)
    # Clear denominators in each row to make an integer 3x6 matrix, then saturate/SNF
    M_int: List[List[int]] = []
    for row in M_iso:
        den = 1
        for c in row:
            den = lcm(den, c.denominator)
        r_int = [int(c * den) for c in row]
        g = 0
        for x in r_int:
            g = gcd(g, abs(x))
        if g > 1:
            r_int = [x // g for x in r_int]
        M_int.append(r_int)

    # Smith normal form: P * M_int * S = [D | 0] -> first 3 columns of S^{-T} span M_int's row space
    S = smith_right_unimodular(M_int)
    S_q = [[Q(x) for x in row] for row in S]
    T = mat_transpose(mat_inv(S_q))

    # Now T^T * GG_in * T has 0 in top-left 3x3 block.
    # Remember: Sym(G^T) = (1/2) * (T^T * GG_in * T)
    mat = mat_scale(qform_transform(GG_in, T), Q(1, 2))
    # Verify top-left 3x3 is zero
    assert all(mat[i][j] == 0 for i in range(3) for j in range(3))
    N1 = [[mat[i][j + 3] for j in range(3)] for i in range(3)]
    N1_inv = mat_inv(N1)
    # T *= diag(I_3, N1^{-1})
    D1 = mat_eye(6)
    for i in range(3):
        for j in range(3):
            D1[i + 3][j + 3] = N1_inv[i][j]
    T = mat_mul(T, D1)

    mat = mat_scale(qform_transform(GG_in, T), Q(1, 2))
    N2 = [[mat[i + 3][j + 3] for j in range(3)] for i in range(3)]
    # T *= [[I, -N2/2], [0, I]]
    D2 = mat_eye(6)
    for i in range(3):
        for j in range(3):
            D2[i][j + 3] = -N2[i][j] / 2
    T = mat_mul(T, D2)

    # Now G^T = 2*(u0*u3 + u1*u4 + u2*u5), i.e. 2*Sym(G^T) has 2s at (0,3),(1,4),(2,5)
    # Permute columns [0,1,2,5,4,3] and scale last 3 by 1/2
    perm_idx = [0, 1, 2, 5, 4, 3]
    P_perm = [[Q(1 if j == perm_idx[i] else 0) for j in range(6)] for i in range(6)]
    T = mat_mul(T, P_perm)
    D3 = [[Q(1 if i < 3 else Q(1, 2)) if i == j else Q(0) for j in range(6)] for i in range(6)]
    T = mat_mul(T, D3)

    GG_std = fixed_G_matrix(pf=False)
    assert qform_transform(GG_in, T) == GG_std

    det_T = mat_det(T)
    if det_T == -target_det:
        # Swap u2 and u3 (preserves u0*u5 + u1*u4 + u2*u3, flips det)
        swap_idx = [0, 1, 3, 2, 4, 5]
        P_swap = [[Q(1 if j == swap_idx[i] else 0) for j in range(6)] for i in range(6)]
        T = mat_mul(T, P_swap)
        det_T = mat_det(T)
    if det_T != target_det:
        raise ValueError(f"StandardiseQuadraticForm determinant mismatch: {det_T} != {target_det}")
    assert qform_transform(GG_in, T) == GG_std
    return T


# ---------------------------------------------------------------------------
# Minimisation over Q (faithful port of genus2_model_tracking_1186.m lines 34-291)
# ---------------------------------------------------------------------------

def _is_integral_qform(HH: MatQ) -> bool:
    for c in qform_to_coeffs(HH):
        if c.denominator != 1:
            return False
    return True


def _apply_pf(HH: MatQ, P: MatQ) -> MatQ:
    """(1/det(P)) * H^wedge(P: pf=True)."""
    W = wedge6(P, pf=True)
    return mat_scale(qform_transform(HH, W), Q(1) / mat_det(P))


def _qform_eval_modp(coeffs_modp: List[int], vec: List[int], p: int) -> int:
    s = 0
    for (i, j), c in zip(QUAD6_PAIRS, coeffs_modp):
        if c:
            s = (s + c * vec[i] * vec[j]) % p
    return s


def _rank_and_kernel_modp(HH: MatQ, p: int) -> Tuple[int, List[List[int]]]:
    """Port of RankAndKernel(H mod p), handling p=2 radical correctly."""
    coeffs = [int(c) % p for c in qform_to_coeffs(HH)]
    # Hessian matrix d^2 H / (du_i du_j) mod p = HH mod p
    Hmat = [[int(HH[i][j]) % p for j in range(6)] for i in range(6)]
    ker = fp_left_kernel(Hmat, p)
    rk = 6 - len(ker)
    if p == 2 and ker:
        # Evaluate H(sum t_r ker[r]) = sum (c_r t_r)^2 mod 2
        diag_vals = [_qform_eval_modp(coeffs, row, 2) for row in ker]
        if any(diag_vals):
            # Over F_2, sqrt(x) = x
            rk += 1
            # Kernel of linear form sum diag_vals[r] t_r = 0
            lin_col = [[d] for d in diag_vals]
            sub_ker = fp_left_kernel(lin_col, 2)
            new_ker = []
            for sk in sub_ker:
                v = [0] * 6
                for r, bit in enumerate(sk):
                    if bit:
                        for c in range(6):
                            v[c] ^= ker[r][c]
                new_ker.append(v)
            ker = new_ker
    return rk, ker


def _is_isotropic_modp(mat: List[List[int]], p: int) -> bool:
    """Check if fixed form G_pf = u0*u5 - u1*u4 + u2*u3 vanishes identically on rowspace(mat) mod p."""
    m = len(mat)
    # Check G_pf(v_i) == 0 and B_G(v_i, v_j) == 0 for all i, j
    for i in range(m):
        v = mat[i]
        if (v[0] * v[5] - v[1] * v[4] + v[2] * v[3]) % p != 0:
            return False
        for j in range(i + 1, m):
            w = mat[j]
            b = (v[0] * w[5] + v[5] * w[0] - v[1] * w[4] - v[4] * w[1] + v[2] * w[3] + v[3] * w[2]) % p
            if b != 0:
                return False
    return True


def _factor_quad_linear_fp(Q_mat: List[List[int]], coeffs_diag: List[int], m: int, p: int) -> List[List[int]]:
    """Find linear factors (as coefficient vectors of length m) of a quadratic form over F_p
    in m variables, given its symmetric Hessian Q_mat (m x m) and diagonal coeffs (u_i^2 coeff).
    Returns distinct linear forms up to scalar.
    """
    # A nonzero quadratic form q(t_0..t_{m-1}) factors into linear forms over F_p iff rank(q) <= 2.
    # For small m <= 6, we can compute rank & kernel directly, reduce to <= 2 variables, and factor!
    ker = fp_left_kernel(Q_mat, p)
    # In char 2, also check if q is a square of a linear form
    if p == 2:
        # Check if Q_mat == 0 (all cross terms 0)
        if all(Q_mat[i][j] == 0 for i in range(m) for j in range(m)):
            if any(coeffs_diag):
                return [[c % 2 for c in coeffs_diag]]
            return []
    # Find complement of ker
    rk_hess = m - len(ker)
    if rk_hess > 2:
        return []
    if rk_hess == 0:
        # Only possible in char 2 (handled above) or zero form
        return []

    # Build basis of F_p^m starting with non-kernel pivot columns
    _, pivs = fp_rref(Q_mat, p)
    if len(pivs) == 1:
        # Rank 1 (odd char): q = c * (l(t))^2
        i0 = pivs[0]
        row = Q_mat[i0]
        # Normalize
        nz = next(x for x in row if x != 0)
        inv = pow(nz, -1, p)
        return [[(x * inv) % p for x in row]]

    # Rank 2: restrict to the 2 pivot columns (i0, i1) by expressing q in terms of two linear forms
    # Actually: for any v in ker, q(t + v) = q(t) (in odd char; in char 2, check if q vanishes on ker).
    if p == 2:
        # Check q on ker
        for v in ker:
            val = sum(coeffs_diag[i] * v[i] for i in range(m)) % 2
            for i in range(m):
                for j in range(i + 1, m):
                    val = (val + Q_mat[i][j] * v[i] * v[j]) % 2
            if val != 0:
                return []  # rank 3 in char 2, irreducible

    # Express q as a binary quadratic form in u_0, u_1 where u_0 = row(Q_mat[i0]), u_1 = row(Q_mat[i1])?
    # Simpler: choose 2 coordinates i0, i1 corresponding to pivs, extend with ker to a basis!
    # Wait: if we write t = s_0 e_{i0} + s_1 e_{i1} + w (w in ker), then q(t) = a*s_0^2 + b*s_0*s_1 + c*s_1^2!
    # We need the dual linear forms L_0(t) = s_0, L_1(t) = s_1 that vanish on ker and take (1,0),(0,1) on e_{i0}, e_{i1}.
    i0, i1 = pivs[0], pivs[1]
    e0 = [1 if k == i0 else 0 for k in range(m)]
    e1 = [1 if k == i1 else 0 for k in range(m)]
    basis_rows = [e0, e1] + ker
    # Invert basis_rows mod p (m x m)
    # Build [basis_rows | I_m] and RREF
    aug = [basis_rows[r][:] + [1 if r == c else 0 for c in range(m)] for r in range(m)]
    R, p_check = fp_rref(aug, p)
    if len(p_check) != m:
        return []
    # Columns 0 and 1 of (basis_rows)^{-1} are L_0 and L_1!
    L0 = [R[r][m] for r in range(m)]
    L1 = [R[r][m + 1] for r in range(m)]
    # Evaluate q on e0, e1, e0+e1 to get a, c, b
    a = coeffs_diag[i0] % p
    c = coeffs_diag[i1] % p
    b = Q_mat[i0][i1] % p  # cross term coeff of s0*s1

    # Factor a*s0^2 + b*s0*s1 + c*s1^2 over F_p
    factors_2d: List[Tuple[int, int]] = []
    if p == 2:
        # Over F_2: possibilities for (a, b, c) with b=1 (since rk_hess=2 => b=1):
        # s0*s1 -> (1,0), (0,1)
        # s0^2 + s0*s1 -> (1,0), (1,1)
        # s0*s1 + s1^2 -> (0,1), (1,1)
        # s0^2 + s0*s1 + s1^2 -> irreducible over F_2!
        if a == 0 and c == 0:
            factors_2d = [(1, 0), (0, 1)]
        elif a == 1 and c == 0:
            factors_2d = [(1, 0), (1, 1)]
        elif a == 0 and c == 1:
            factors_2d = [(0, 1), (1, 1)]
        else:
            return []
    else:
        disc = (b * b - 4 * a * c) % p
        from .arith import sqrt_mod_p
        rt = sqrt_mod_p(disc, p)
        if rt is None:
            return []
        if a != 0:
            inv2a = pow(2 * a, -1, p)
            r1 = ((-b + rt) * inv2a) % p
            r2 = ((-b - rt) * inv2a) % p
            # a*(s0 - r1*s1)*(s0 - r2*s1)
            factors_2d = [(1, (-r1) % p)]
            if r2 != r1:
                factors_2d.append((1, (-r2) % p))
        else:
            # s1 * (b*s0 + c*s1)
            factors_2d = [(0, 1), (b % p, c % p)]

    out: List[List[int]] = []
    for f0, f1 in factors_2d:
        vec = [(f0 * L0[k] + f1 * L1[k]) % p for k in range(m)]
        nz = next((x for x in vec if x != 0), 0)
        if nz:
            inv = pow(nz, -1, p)
            vec = [(x * inv) % p for x in vec]
            if vec not in out:
                out.append(vec)
    return out


def _codim1_subspaces_modp(mat: List[List[int]], p: int) -> List[List[List[int]]]:
    """Port of CodimensionOneSubspaces(mat) over F_p."""
    m = len(mat)
    # Evaluate G_pf on sum t_i mat[i]:
    Q_mat = [[0] * m for _ in range(m)]
    diag = [0] * m
    for i in range(m):
        v = mat[i]
        diag[i] = (v[0] * v[5] - v[1] * v[4] + v[2] * v[3]) % p
        Q_mat[i][i] = (2 * diag[i]) % p
        for j in range(i + 1, m):
            w = mat[j]
            b = (v[0] * w[5] + v[5] * w[0] - v[1] * w[4] - v[4] * w[1] + v[2] * w[3] + v[3] * w[2]) % p
            Q_mat[i][j] = Q_mat[j][i] = b
    lin_facs = _factor_quad_linear_fp(Q_mat, diag, m, p)
    WW: List[List[List[int]]] = []
    for h in lin_facs:
        col = [[x] for x in h]
        kmat = fp_left_kernel(col, p)
        # kmat * mat
        sub = [[sum(kmat[r][k] * mat[k][c] for k in range(m)) % p for c in range(6)] for r in range(len(kmat))]
        WW.append(sub)
    return WW


def _linear_factors_Hmodp(HH: MatQ, p: int) -> List[List[int]]:
    coeffs = [int(c) % p for c in qform_to_coeffs(HH)]
    Hmat = [[int(HH[i][j]) % p for j in range(6)] for i in range(6)]
    diag = [int(HH[i][i] / 2) % p for i in range(6)]
    return _factor_quad_linear_fp(Hmat, diag, 6, p)


def _change_of_coordinates(mat: List[List[int]], p: int) -> Tuple[MatQ, int]:
    """Port of ChangeOfCoordinates(resmap, mat) over Q."""
    # HorizontalJoin([star(ASM(mat[i], pf=True)) for i in mat])
    # mat[i] is 6-vector over F_p. ASM is 4x4, star is 4x4.
    # A is 4 x (4*len(mat)) over F_p.
    A: List[List[int]] = [[] for _ in range(4)]
    for row in mat:
        S = star4(asm4([Q(x) for x in row], pf=True))
        for r in range(4):
            A[r].extend([int(S[r][c]) % p for c in range(4)])
    kermat = fp_left_kernel(A, p)
    m_rows = len(kermat)
    if m_rows == 0 or m_rows == 4:
        return mat_eye(4), 4 - m_rows
    # Lift kermat to Z and compute Smith right unimodular S
    S_uni = smith_right_unimodular(kermat)
    S_q = [[Q(x) for x in row] for row in S_uni]
    return mat_transpose(mat_inv(S_q)), 4 - m_rows


def _operation(m: int, HH: MatQ, p: int) -> Tuple[MatQ, MatQ]:
    dd = [Q(1) if (i + 1 + m <= 4) else Q(p) for i in range(4)]
    P = [[dd[i] if i == j else Q(0) for j in range(4)] for i in range(4)]
    return _apply_pf(HH, P), P


def _try_operation(HH: MatQ, p: int, mat: List[List[int]]) -> List[MatQ]:
    S, m = _change_of_coordinates(mat, p)
    if m in (0, 4):
        return []
    H1, P = _operation(m, _apply_pf(HH, S), p)
    if _is_integral_qform(H1):
        return [mat_mul(S, P)]
    return []


def _T_involution() -> MatQ:
    T = [[Q(0)] * 6 for _ in range(6)]
    T[0][5] = T[5][0] = Q(1)
    T[1][4] = T[4][1] = Q(-1)
    T[2][3] = T[3][2] = Q(1)
    return T


def _alg_2pt3(HH: MatQ, p: int, mat: List[List[int]]) -> List[MatQ]:
    ans = _try_operation(HH, p, mat)
    if len(mat) in (2, 3):
        T = _T_involution()
        # mat * T mod p
        matT = [[sum(mat[r][k] * int(T[k][c]) for k in range(6)) % p for c in range(6)] for r in range(len(mat))]
        ans1 = _try_operation(qform_transform(HH, T), p, matT)
        for P in ans1:
            ans.append(mat_inv(mat_transpose(P)))
    return ans


def _remark_3pt2(HH: MatQ, p: int) -> Tuple[bool, Optional[List[List[int]]]]:
    """Port of Remark3pt2(H, resmap, p)."""
    # H1 = (1/p) * H(u0, u1, u2, u3, u4, 0)
    # Subst: [T, x1*y1, x1*y2, x2*y1, x2*y2, 0]
    # Collect coefficients of T^2, T^1, T^0 as polynomials in (x1, x2, y1, y2) mod p
    coeffs = qform_to_coeffs(HH)
    c_map = {pair: c for pair, c in zip(QUAD6_PAIRS, coeffs)}
    # Verify H1 is integral mod p (i.e. all coeffs with j < 5 divisible by p)
    # Coefficient of T^2: c_map[(0,0)] / p
    c_T2 = int(c_map[(0, 0)] / p) % p
    if c_T2 != 0:
        return False, None
    # Coefficient of T^1: sum_{k=1..4} (c_map[(0,k)]/p) * m_k
    # where m_1 = x1*y1, m_2 = x1*y2, m_3 = x2*y1, m_4 = x2*y2
    lin_T1 = [int(c_map[(0, k)] / p) % p for k in range(1, 5)]
    # Look for a common linear factor in (x1, x2) or (y1, y2) of the T^1 and T^0 parts.
    # Actually: F = GCD of coefficients of T^2, T^1, T^0 in k[x1,x2,y1,y2].
    # Since m_1..m_4 are bilinear in (x1,x2) x (y1,y2), any linear factor of F is either
    # c1*x1 + c2*x2 (i.e. c3=c4=0) or c3*y1 + c4*y2 (i.e. c1=c2=0)!
    # Let's check! If c_T1 != 0, T^1 is bilinear: (a11 x1 y1 + a12 x1 y2 + a21 x2 y1 + a22 x2 y2).
    # It has a linear factor iff det([[a11, a12], [a21, a22]]) == 0!
    a11, a12, a21, a22 = lin_T1
    candidates: List[List[int]] = []
    if all(v == 0 for v in lin_T1):
        # Check T^0 part (a quadratic form in m1..m4, i.e. bidegree (2,2) in x, y)
        # Try all projective linear forms in x (x1, x2) and y (y1, y2) — wait: for large p we shouldn't brute-force!
        # Instead check if T^0 vanishes identically -> l = x1
        H1_quad = {(i, j): int(c_map[(i, j)] / p) % p for i in range(1, 5) for j in range(i, 5)}
        if all(v == 0 for v in H1_quad.values()):
            candidates.append([1, 0, 0, 0])
        else:
            # Check for a factor (c1 x1 + c2 x2) or (c3 y1 + c4 y2):
            # Substitute x1 = -c2, x2 = c1 (or y1 = -c4, y2 = c3) and check if the resulting quadratic in y (or x) is 0!
            # A factor in x means H1_quad vanishes on x = (x1, x2) for all (y1, y2):
            # In (y1^2, y1*y2, y2^2), the three coefficients are binary quadratics in (x1, x2).
            # Their GCD over F_p[x1, x2] can be computed directly!
            # Same for y!
            for mode in ("x", "y"):
                # Build the 3 binary quadratics in (t, 1): coeff of [t^0, t^1, t^2]
                if mode == "x":
                    # m1=x1*y1, m2=x1*y2, m3=x2*y1, m4=x2*y2
                    # y1^2: c11 x1^2 + c13 x1 x2 + c33 x2^2
                    # y1 y2: c12 x1^2 + (c14+c23) x1 x2 + c34 x2^2
                    # y2^2: c22 x1^2 + c24 x1 x2 + c44 x2^2
                    polys = [
                        (H1_quad[(3, 3)], H1_quad[(1, 3)], H1_quad[(1, 1)]),
                        (H1_quad[(3, 4)], (H1_quad[(1, 4)] + H1_quad[(2, 3)]) % p, H1_quad[(1, 2)]),
                        (H1_quad[(4, 4)], H1_quad[(2, 4)], H1_quad[(2, 2)]),
                    ]
                else:
                    # x1^2: c11 y1^2 + c12 y1 y2 + c22 y2^2
                    # x1 x2: c13 y1^2 + (c14+c23) y1 y2 + c24 y2^2
                    # x2^2: c33 y1^2 + c34 y1 y2 + c44 y2^2
                    polys = [
                        (H1_quad[(2, 2)], H1_quad[(1, 2)], H1_quad[(1, 1)]),
                        (H1_quad[(2, 4)], (H1_quad[(1, 4)] + H1_quad[(2, 3)]) % p, H1_quad[(1, 3)]),
                        (H1_quad[(4, 4)], H1_quad[(3, 4)], H1_quad[(3, 3)]),
                    ]
                # Find common linear factor (c0*v1 + c1*v2) of the 3 binary quadratics
                # Use _factor_quad_linear_fp on the first nonzero one, and test on the others!
                for p0, p1, p2 in polys:
                    if p0 or p1 or p2:
                        Qm = [[(2 * p2) % p, p1 % p], [p1 % p, (2 * p0) % p]]
                        facs = _factor_quad_linear_fp(Qm, [p2 % p, p0 % p], 2, p)
                        for f0, f1 in facs:
                            # Test root (v1, v2) = (-f1, f0) on all 3 polys
                            v1, v2 = (-f1) % p, f0 % p
                            if all((q2 * v1 * v1 + q1 * v1 * v2 + q0 * v2 * v2) % p == 0 for q0, q1, q2 in polys):
                                if mode == "x":
                                    candidates.append([f0, f1, 0, 0])
                                else:
                                    candidates.append([0, 0, f0, f1])
                        break
    else:
        if (a11 * a22 - a12 * a21) % p != 0:
            return False, None
        # Rank-1 2x2 matrix: factors as (c1 x1 + c2 x2)(c3 y1 + c4 y2)
        if a11 or a12:
            candidates.append([0, 0, a11, a12])
        elif a21 or a22:
            candidates.append([0, 0, a21, a22])
        if a11 or a21:
            candidates.append([a11, a21, 0, 0])
        elif a12 or a22:
            candidates.append([a12, a22, 0, 0])

    for c in candidates:
        c1, c2, c3, c4 = c
        if c3 == 0 and c4 == 0:
            # subst = [x, c2*y, c2*z, -c1*y, -c1*z, 0]
            W = [
                [1, 0, 0, 0, 0, 0],
                [0, c2 % p, 0, (-c1) % p, 0, 0],
                [0, 0, c2 % p, 0, (-c1) % p, 0],
            ]
        else:
            # subst = [x, c4*y, -c3*y, c4*z, -c3*z, 0]
            W = [
                [1, 0, 0, 0, 0, 0],
                [0, c4 % p, (-c3) % p, 0, 0, 0],
                [0, 0, 0, c4 % p, (-c3) % p, 0],
            ]
        # Verify H1modp vanishes identically on W!
        H1_coeffs = [int(c_map[(i, j)] / p) % p if j < 5 else 0 for i, j in QUAD6_PAIRS]
        ok = True
        for i in range(3):
            if _qform_eval_modp(H1_coeffs, W[i], p) != 0:
                ok = False
                break
            for j in range(i + 1, 3):
                # Cross term H1(W[i] + W[j]) - H1(W[i]) - H1(W[j])
                s_vec = [(W[i][k] + W[j][k]) % p for k in range(6)]
                if _qform_eval_modp(H1_coeffs, s_vec, p) != 0:
                    ok = False
                    break
            if not ok:
                break
        if ok and _is_isotropic_modp(W, p):
            _, pivs = fp_rref(W, p)
            if len(pivs) == 3:
                return True, W
    return False, None


def _alg_2pt4(HH: MatQ, p: int) -> Tuple[bool, Optional[MatQ]]:
    """Port of Algorithm2pt4(H, resmap, p)."""
    P = mat_eye(4)
    T_inv = _T_involution()
    stepctr = 0
    while True:
        stepctr += 1
        rk, kerH = _rank_and_kernel_modp(HH, p)
        if rk == 0:
            return True, P
        if stepctr >= 5:
            return False, None
        if rk == 1:
            ff = _linear_factors_Hmodp(HH, p)
            if len(ff) == 1:
                mat = [ff[0]]
                if _is_isotropic_modp(mat, p):
                    matT = [[sum(mat[0][k] * int(T_inv[k][c]) for k in range(6)) % p for c in range(6)]]
                    P1, _ = _change_of_coordinates(matT, p)
                    H1 = _apply_pf(HH, P1)
                    flag, wmat = _remark_3pt2(H1, p)
                    if flag and wmat is not None:
                        PP = _alg_2pt3(H1, p, wmat)
                        if PP:
                            return True, mat_mul(mat_mul(P, P1), PP[0])
        if rk == 2:
            Wlist = _codim1_subspaces_modp(kerH, p)
            Plist: List[MatQ] = []
            for wmat in Wlist:
                Plist.extend(_alg_2pt3(HH, p, wmat))
            for P1 in Plist:
                rk1, _ = _rank_and_kernel_modp(_apply_pf(HH, P1), p)
                if rk1 == 0:
                    return True, mat_mul(P, P1)
        Plist = []
        if rk in (1, 2):
            for l in _linear_factors_Hmodp(HH, p):
                mat = [l]
                if _is_isotropic_modp(mat, p):
                    matT = [[sum(mat[0][k] * int(T_inv[k][c]) for k in range(6)) % p for c in range(6)]]
                    Plist.extend(_try_operation(HH, p, matT))
        if rk in (2, 3, 4, 5) and not Plist:
            Wlist = [kerH]
            if not _is_isotropic_modp(kerH, p):
                Wlist = [] if rk == 5 else _codim1_subspaces_modp(kerH, p)
            for wmat in Wlist:
                Plist.extend(_alg_2pt3(HH, p, wmat))
        if Plist:
            best_rk = 7
            best_P = Plist[0]
            for cand in Plist:
                r_c, _ = _rank_and_kernel_modp(_apply_pf(HH, cand), p)
                if r_c < best_rk:
                    best_rk = r_c
                    best_P = cand
            HH = _apply_pf(HH, best_P)
            P = mat_mul(P, best_P)
            continue
        break
    return False, None


def minimise_g2_model(
    f_coeffs: Sequence[Fraction],
    lam: Fraction,
    HH: MatQ,
) -> Tuple[Fraction, MatQ, Tuple[Fraction, MatQ]]:
    """Port of MinimiseG2Model(f, model) from genus2_model_tracking_1186.m."""
    D = [[Q(-1 if i == 4 else 1) if i == j else Q(0) for j in range(6)] for i in range(6)]
    assert is_model(f_coeffs, lam, HH, pf=False)
    HH1 = qform_transform(HH, D)
    lam1 = Q(lam)
    assert is_model(f_coeffs, lam1, HH1, pf=True)
    f6 = int(Q(f_coeffs[6]))
    la_int = int(lam1.numerator) * int(lam1.denominator)
    pp = sorted(set([2]) | set(prime_divisors(f6)) | set(prime_divisors(la_int)))
    tr_s = Q(1)
    tr_P = mat_eye(4)
    for p in pp:
        while True:
            if not _is_integral_qform(HH1):
                break
            flag, P = _alg_2pt4(HH1, p)
            if not flag or P is None:
                break
            HH1 = _apply_pf(HH1, P)
            lam1 = lam1 / Q(p)
            HH1 = mat_scale(HH1, Q(1, p))
            tr_s = tr_s / Q(p)
            tr_P = mat_mul(tr_P, P)
    HH_out = qform_transform(HH1, D)
    assert is_model(f_coeffs, lam1, HH_out, pf=False)
    return lam1, HH_out, (tr_s, tr_P)


def reduce_g2_model(
    f_coeffs: Sequence[Fraction],
    roots_e: Sequence[Fraction],
    lam: Fraction,
    HH: MatQ,
) -> Tuple[Fraction, MatQ, Tuple[Fraction, MatQ]]:
    """Port of ReduceG2Model(f, model) using exact rational roots e_i and LLLGram."""
    GG = fixed_G_matrix(pf=False)
    # For each rational root e_i, compute 1D right kernel of (lam * e_i * GG - HH)
    A_list: List[MatQ] = []
    A_star_list: List[MatQ] = []
    for ei in roots_e:
        M = [[lam * ei * GG[r][c] - HH[r][c] for c in range(6)] for r in range(6)]
        ker = mat_right_kernel(M)
        assert len(ker) == 1
        v, _ = primitivize_vec(ker[0])
        Ai = star4(asm4(v, pf=False))
        A_list.append(Ai)
        A_star_list.append(star4(Ai))

    # Build 4x4 positive-definite reduction covariant using mpmath for sqrt(|det(U)|).
    # 400 decimal digits is not enough for the largest-height curves: truncating the
    # covariant to a dyadic rational can make its leading minors non-positive, which
    # makes the Gram-Schmidt step undefined.  1600 digits keeps the exact reduction
    # covariant while keeping the exact dyadic conversion fast.
    import mpmath
    mpmath.mp.dps = 2800
    redcov = [[mpmath.mpf(1 if i == j else 0) for j in range(4)] for i in range(4)]
    for i in range(6):
        for j in range(i + 1, 6):
            U = mat_mul(A_star_list[i], A_list[j])
            det_U = mat_det(U)
            if det_U == 0:
                continue
            k_ij = mpmath.mpf(1) / mpmath.sqrt(mpmath.fabs(mpmath.mpf(det_U.numerator) / mpmath.mpf(det_U.denominator)))
            U_mp = [[mpmath.mpf(U[r][c].numerator) / mpmath.mpf(U[r][c].denominator) for c in range(4)] for r in range(4)]
            for r in range(4):
                for c in range(4):
                    s = sum(U_mp[t][r] * U_mp[t][c] for t in range(4))
                    redcov[r][c] += k_ij * s

    def _mpf_to_q(x: object) -> Fraction:
        sign, man, exp, _ = x._mpf_
        man = int(man)
        exp = int(exp)
        if man == 0:
            return Q(0)
        val = -man if sign else man
        return Q(val << exp, 1) if exp >= 0 else Q(val, 1 << (-exp))

    # Truncate each dyadic rational to ~400 bits of precision so LLLGram reduces rapidly
    mpmath.mp.prec = 8000
    G_gram = [
        [_mpf_to_q(+(redcov[r][c] + redcov[c][r])) for c in range(4)]
        for r in range(4)
    ]
    T_int = lll_gram(G_gram, delta=Q(99, 100))
    T_q = [[Q(x) for x in row] for row in T_int]
    det_T = mat_det(T_q)
    assert det_T in (Q(1), Q(-1))
    if det_T == Q(-1):
        T_q[0] = [-x for x in T_q[0]]
    T_q = mat_transpose(T_q)
    assert mat_det(T_q) == Q(1)
    HH_out = qform_transform(HH, wedge6(T_q, pf=False))
    assert is_model(f_coeffs, lam, HH_out, pf=False)
    return lam, HH_out, (Q(1), T_q)


@dataclass
class CoverModel:
    """2-covering model (lambda, H) with tracking matrix T from initial Lagrange coordinates."""

    lam: Fraction
    HH: MatQ              # 2 * Sym(H), integer coefficients
    coefficients: List[int]
    xi_vals: List[Fraction]   # 6 values [a1..a6] at roots e_1..e_6
    T_track: MatQ         # 6x6 transformation from initial (u_0..u_5) to final model coords


def build_cover_model(curve: CurveModel, class5: Sequence[Fraction], do_minred: bool = True) -> CoverModel:
    """Port of MinRedQuadricIntersection(C, <xi, m>) for a split-torsion Selmer class.
    class5 = [a_1, a_2, a_3, a_4, a_5]; appends a_6 = prod(class5), interpolates xi in L = Q[x]/(f/f6),
    builds (G, H), standardises G, and runs Reduce -> Minimise -> Reduce.
    """
    ee = curve.roots_e
    f_coeffs = [Q(c) for c in curve.integral_sextic]
    f5, f6 = f_coeffs[5], f_coeffs[6]
    a5 = [Q(x) for x in class5[:5]]
    a6 = prod(a5)
    xi_vals = a5 + [a6]
    # Norm(xi) = prod(xi_vals) = a6^2, so m = |a6| (or a6)
    m = a6
    assert prod(xi_vals) == m * m

    # Interpolate xi(x) = sum_{k=0..5} c_k x^k
    xi_poly = lagrange_interpolate(ee, xi_vals)
    f_monic = upoly_from_roots(ee, Q(1))

    # Build Lagrange basis matrix L_mat (columns are Lagrange polynomials l_i(x) in 1, x, ..., x^5)
    # In this basis, GG_raw and HH_raw are DIAGONAL with entries d_i = xi_vals[i] / f_monic'(e_i)
    # and e_i * d_i, so isotropic_subspace_3 sees only small Selmer-supported primes!
    from .arith import upoly_deriv
    df_monic = upoly_deriv(f_monic)
    L_cols: List[List[Fraction]] = []
    for i in range(6):
        unit_vec = [Q(1 if j == i else 0) for j in range(6)]
        li = lagrange_interpolate(ee, unit_vec)
        li = li + [Q(0)] * (6 - len(li))
        L_cols.append(li[:6])
    L_mat = mat_transpose(L_cols)  # 6x6: u = L_mat * v

    GG_diag = [[Q(0)] * 6 for _ in range(6)]
    HH_diag = [[Q(0)] * 6 for _ in range(6)]
    for i in range(6):
        di = xi_vals[i] / upoly_eval(df_monic, ee[i])
        GG_diag[i][i] = di
        HH_diag[i][i] = ee[i] * di

    # Standardise in the diagonal Lagrange basis!
    # Notice: det(L_mat)^2 * prod(GG_diag) == det(GG_raw), so target_det for T_lag = L_mat^{-1} * T
    # is (1 / m) / det(L_mat)!
    det_L = mat_det(L_mat)
    T_lag = standardise_quadratic_form(GG_diag, (Q(1) / m) / det_L)
    T = mat_mul(L_mat, T_lag)
    HH_std = qform_transform(HH_diag, T_lag)
    assert is_model(f_coeffs, Q(1), HH_std, pf=False)

    # Scale to primitive integer coefficients
    d = rational_gcd(qform_to_coeffs(HH_std))
    lam = Q(1) / d
    HH = mat_scale(HH_std, Q(1) / d)
    assert is_model(f_coeffs, lam, HH, pf=False)

    if do_minred:
        def _reduce_loop(lam_c: Fraction, HH_c: MatQ, T_c: MatQ, max_iter: int = 16) -> Tuple[Fraction, MatQ, MatQ]:
            for _ in range(max_iter):
                mx0 = max(abs(c) for c in qform_to_coeffs(HH_c))
                lam_n, HH_n, (_, P_n) = reduce_g2_model(f_coeffs, ee, lam_c, HH_c)
                mx1 = max(abs(c) for c in qform_to_coeffs(HH_n))
                if mx1 < mx0:
                    lam_c, HH_c = lam_n, HH_n
                    T_c = mat_mul(T_c, wedge6(P_n, pf=False))
                else:
                    break
            return lam_c, HH_c, T_c

        lam, HH, T = _reduce_loop(lam, HH, T, max_iter=40)
        lam, HH, (s2, P2) = minimise_g2_model(f_coeffs, lam, HH)
        T = mat_mul(T, wedge6(P2, pf=False))
        lam, HH, T = _reduce_loop(lam, HH, T, max_iter=30)

    if lam < 0:
        lam = -lam
        HH = mat_scale(HH, Q(-1))
    # Clear any remaining denominator in lam / HH
    all_vals = [lam] + qform_to_coeffs(HH)
    g_all = rational_gcd(all_vals)
    if g_all != 1:
        lam = lam / g_all
        HH = mat_scale(HH, Q(1) / g_all)
    assert lam > 0 and lam.denominator == 1
    assert _is_integral_qform(HH)
    assert is_model(f_coeffs, lam, HH, pf=False)

    coeffs_int = [int(c) for c in qform_to_coeffs(HH)]
    return CoverModel(lam=lam, HH=HH, coefficients=coeffs_int, xi_vals=xi_vals, T_track=T)


def torsion_auxiliary_point(
    curve: CurveModel,
    tor_model: CoverModel,
    torsion_index: int,
) -> List[Fraction]:
    """Compute a rational point z in P^3(Q) on the twisted Kummer surface of delta(T_i)
    that lifts to the full 2-covering J_{delta(T_i)}(Q) and maps to T_i under the covering map.
    """
    ee = curve.roots_e
    f6 = Q(curve.integral_sextic[6])
    idx = torsion_index
    # Pullback of W - w_idx under W = b + a/(e - e_6) is proportional to (e - e_idx)*(e - e_6)
    # Specifically, U(e) = (e - e_idx)*(e - e_6) scaled by c0 so that U(e_j) / xi_vals[j] is a square!
    # Pick any j0 not in {idx, 5}
    j0 = next(j for j in range(6) if j not in (idx, 5))
    U_raw = [(ee[j] - ee[idx]) * (ee[j] - ee[5]) for j in range(6)]
    scale = tor_model.xi_vals[j0] / U_raw[j0]
    ratios = [scale * U_raw[j] / tor_model.xi_vals[j] for j in range(6)]
    roots: List[Fraction] = []
    for j in range(6):
        if j in (idx, 5):
            assert ratios[j] == 0
            roots.append(Q(0))
        else:
            rt = is_square_q(ratios[j])
            if rt is None:
                raise ValueError(f"Torsion auxiliary ratio at root {j} is not a rational square")
            roots.append(rt)

    # Try both sign parities (flip sign of roots[j0]) to find the one that lifts to J_{delta(T_i)}
    GG = fixed_G_matrix(pf=False)
    HH_norm = mat_scale(tor_model.HH, Q(1) / tor_model.lam)
    T_inv_T = mat_transpose(mat_inv(tor_model.T_track))

    for parity in (0, 1):
        r_try = list(roots)
        if parity == 1:
            r_try[j0] = -r_try[j0]
        # Interpolate r_try(e) in monomial basis 1, e, ..., e^5 -> pt0
        pt0 = lagrange_interpolate(ee, r_try)
        pt0 = pt0 + [Q(0)] * (6 - len(pt0))
        # Transform to final model coordinates: pt = pt0 * T^{-T}
        pt = vec_mat(pt0, T_inv_T)
        pt, _ = primitivize_vec(pt)
        w = mat_vec(mat_mul(GG, HH_norm), pt)
        # Verify pt lies on G = H = 0 and w on G = 0
        assert sum(pt[a] * GG[a][b] * pt[b] for a in range(6) for b in range(6)) == 0
        assert sum(pt[a] * HH_norm[a][b] * pt[b] for a in range(6) for b in range(6)) == 0
        assert sum(w[a] * GG[a][b] * w[b] for a in range(6) for b in range(6)) == 0
        # 1D right kernel of [ASM(pt); ASM(w)] gives Kummer point z in P^3(Q)
        A_stack = asm4(pt, pf=False) + asm4(w, pf=False)
        ker = mat_right_kernel(A_stack)
        assert len(ker) == 1
        z, _ = primitivize_vec(ker[0])
        # Check lifting to full 2-covering: N(z) = -f6 * wedge(Push(z)) has a rational square diagonal
        x1, x2, x3, x4 = z
        LM = [
            [Q(0), Q(0), x4, Q(0), x3, x2],
            [Q(0), -x4, Q(0), x3, Q(0), -x1],
            [x4, Q(0), Q(0), -x2, -x1, Q(0)],
            [-x3, x2, -x1, Q(0), Q(0), Q(0)],
        ]
        Push = mat_mul(mat_mul(LM, HH_norm), mat_transpose(LM))
        N_z = mat_scale(wedge6(Push, pf=False), -f6)
        nz = [j for j in range(6) if N_z[j][j] != 0]
        if nz and is_square_q(N_z[nz[0]][nz[0]]) is not None:
            return z
    raise RuntimeError(f"Neither sign parity lifts torsion auxiliary point for T_{idx+1}")


def twisted_addition_biform(
    curve: CurveModel,
    k_eps: object,
    k_tor: object,
    k_sum: object,
    pt_tor: Sequence[Fraction],
) -> List[List[Poly4]]:
    """Port of CTP_FullForm (genus2ctp_calculator_1175.m + half_torsion_pairing_form_1196.py).
    Returns the 4x4 symmetric matrix B(x) of quadratic forms on K_eps.
    """
    ee = curve.roots_e
    f6 = Q(curve.integral_sextic[6])
    sel = [k_eps.selmer, k_tor.selmer, k_sum.selmer]
    # Each selmer is (xi_vals, xi_poly, m)
    xi_prod = [sel[0][0][i] * sel[1][0][i] * sel[2][0][i] for i in range(6)]
    m_prod = sel[0][2] * sel[1][2] * sel[2][2]

    # Solve <xi_prod, m_prod> == <r * nu^2, r^3 * prod(nu)> over Q^6
    r = xi_prod[0]
    nu: List[Fraction] = []
    for i in range(6):
        rt = is_square_q(xi_prod[i] / r)
        if rt is None:
            raise ValueError(f"Selmer product is not a square at root {i}")
        nu.append(rt)
    rhs_m = (r ** 3) * prod(nu)
    if rhs_m == -m_prod:
        nu[0] = -nu[0]
        rhs_m = -rhs_m
    if rhs_m != m_prod:
        raise ValueError(f"Selmer product norm mismatch: {rhs_m} != {m_prod}")

    g: List[List[Poly4]] = [[p4_zero() for _ in range(4)] for _ in range(4)]

    for ctr in range(10):
        part_idx = k_eps.partitions[ctr][0]  # 3 root indices of c1
        chi = [k_eps.quadforms[ctr][0], k_tor.quadforms[ctr][0], k_sum.quadforms[ctr][0]]
        alpha = [k_eps.quadforms[ctr][1], k_tor.quadforms[ctr][1], k_sum.quadforms[ctr][1]]
        Q1 = k_eps.quadforms[ctr][2]
        Q2 = k_tor.quadforms[ctr][2]
        Q3 = k_sum.quadforms[ctr][2]

        # Q3_sym_inv = (1 / alpha[2]) * SymmetricMatrix(Q3)^{-1}
        Q3_sym = [[Q(0)] * 4 for _ in range(4)]
        for ex, coeff in Q3.items():
            nz_vars = [i for i, e in enumerate(ex) if e > 0]
            if len(nz_vars) == 1:
                i = nz_vars[0]
                Q3_sym[i][i] = coeff
            else:
                i, j = nz_vars[0], nz_vars[1]
                Q3_sym[i][j] = Q3_sym[j][i] = coeff / 2
        Q3_mat = mat_scale(mat_inv(Q3_sym), Q(1) / alpha[2])

        # Resultant(c1, xi_s) = prod_{i in part_idx} xi_s(e_i)
        tau = [prod(sel[s][0][i] for i in part_idx) + sel[s][2] for s in range(3)]
        res_nu = prod(nu[i] for i in part_idx)
        mu = (tau[0] * tau[1] * tau[2] / res_nu) / (chi[0] * chi[1] * chi[2])

        # Exact Fisher-Yan identity check: -f6^3 * mu^2 == r^3 * alpha[0]*alpha[1]*alpha[2]
        if -(f6 ** 3) * (mu ** 2) != (r ** 3) * alpha[0] * alpha[1] * alpha[2]:
            raise ValueError(f"Twisted addition mu^2 identity failed at partition {ctr}")

        psi = mu * p4_eval(Q2, pt_tor)
        for i in range(4):
            for j in range(4):
                fac = psi * Q3_mat[i][j]
                if fac:
                    g[i][j] = p4_add(g[i][j], p4_scale(Q1, fac))

    # Primitivize the entire 4x4 matrix of quadratic forms
    all_coeffs = [c for row in g for poly in row for c in poly.values()]
    scale = rational_gcd(all_coeffs)
    if scale == 0:
        raise ValueError("Twisted addition biform vanished identically")
    inv_scale = Q(1) / scale
    return [[p4_scale(g[i][j], inv_scale) for j in range(4)] for i in range(4)]
