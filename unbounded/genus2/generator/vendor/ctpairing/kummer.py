"""4*Theta twisted Kummer surface model, odd-coordinate product matrix, and 10 split-algebra quadrics."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import prod
from typing import Dict, List, Sequence, Tuple

from .arith import (
    MatQ,
    Monom4,
    Poly4,
    Q,
    WEDGE_IDX_PF_FALSE,
    asm4,
    is_square_q,
    mat_det,
    mat_eye,
    mat_inv,
    mat_mul,
    mat_scale,
    mat_transpose,
    mat_vec,
    p4_add,
    p4_const,
    p4_mul,
    p4_scale,
    p4_sub,
    p4_var,
    p4_zero,
    rational_gcd,
    star4,
    upoly_eval,
    upoly_from_roots,
)
from .covers import CoverModel, fixed_G_matrix
from .curve import CurveModel

# Standard test points from genus2ctp_calculator_1175.m lines 623-627
_CANDIDATE_PTS: List[List[int]] = [
    [1, 0, 0, 0, 0, 0],
    [1, 1, 0, -1, 0, 0],
    [0, 0, 0, 0, 0, 1],
    [1, 0, 0, -1, -1, 1],
    [-1, -2, 2, 0, 2, -2],
    [-1, 1, -1, 1, 1, 1],
    [1, -1, -1, -1, 2, 0],
    [-2, -2, 0, 0, 1, -2],
    [-1, -1, 0, 1, 0, 0],
    [0, 1, 1, 0, 1, 1],
    [0, 0, 0, 0, -1, 0],
    [0, 2, -2, 0, 0, 1],
    [-1, -1, 0, 2, -1, 1],
    [1, 2, 3, -1, 1, 2],
    [2, -1, 1, 3, -2, 1],
]


def _p4_mat_mul(A: List[List[Poly4]], B: List[List[Poly4]]) -> List[List[Poly4]]:
    m, k, n = len(A), len(A[0]), len(B[0])
    out = [[p4_zero() for _ in range(n)] for _ in range(m)]
    for i in range(m):
        for t in range(k):
            if not A[i][t]:
                continue
            for j in range(n):
                if B[t][j]:
                    out[i][j] = p4_add(out[i][j], p4_mul(A[i][t], B[t][j]))
    return out


def _p4_det3(M: List[List[Poly4]]) -> Poly4:
    # 3x3 determinant of Poly4
    t0 = p4_mul(M[0][0], p4_sub(p4_mul(M[1][1], M[2][2]), p4_mul(M[1][2], M[2][1])))
    t1 = p4_mul(M[0][1], p4_sub(p4_mul(M[1][0], M[2][2]), p4_mul(M[1][2], M[2][0])))
    t2 = p4_mul(M[0][2], p4_sub(p4_mul(M[1][0], M[2][1]), p4_mul(M[1][1], M[2][0])))
    return p4_add(p4_sub(t0, t1), t2)


def _p4_div_x3_sq(poly: Poly4) -> Poly4:
    """Exact division of a Poly4 by x_3^2 (variable index 3)."""
    out: Poly4 = {}
    for (e0, e1, e2, e3), c in poly.items():
        if e3 < 2:
            raise ValueError(f"Polynomial not divisible by x_3^2: term {(e0, e1, e2, e3)} -> {c}")
        out[(e0, e1, e2, e3 - 2)] = c
    return out


def _p4_exact_div_monom(poly: Poly4, mon: Monom4) -> Poly4:
    out: Poly4 = {}
    for ex, c in poly.items():
        if any(ex[i] < mon[i] for i in range(4)):
            raise ValueError(f"Not divisible by {mon}")
        out[(ex[0] - mon[0], ex[1] - mon[1], ex[2] - mon[2], ex[3] - mon[3])] = c
    return out


def cubic_partitions(roots_e: Sequence[Fraction]) -> List[Tuple[Tuple[int, int, int], Tuple[int, int, int], List[Fraction], List[Fraction]]]:
    """Enumerate the 10 unordered {3,3}-partitions of the 6 rational roots."""
    parts = []
    # Fix 0 in the first triple so each unordered partition appears once
    for rest in combinations(range(1, 6), 2):
        s1 = (0, rest[0], rest[1])
        s2 = tuple(i for i in range(6) if i not in s1)
        c1 = upoly_from_roots([roots_e[i] for i in s1], Q(1))
        c2 = upoly_from_roots([roots_e[i] for i in s2], Q(1))
        parts.append((s1, s2, c1, c2))
    assert len(parts) == 10
    return parts


def get_lambdas(f6: Fraction, c1: Sequence[Fraction], c2: Sequence[Fraction]) -> List[Fraction]:
    """Port of GetLambdas(F, f6, cubics) from genus2ctp_calculator_1175.m lines 473-482."""
    r0, r1, r2, r3 = c1[0], c1[1], c1[2], c1[3]
    s0, s1, s2, s3 = c2[0], c2[1], c2[2], c2[3]
    assert r3 == 1 and s3 == 1
    la1 = f6 * (r0 * s2 + r2 * s0)
    la2 = f6 * (r0 + s0)
    la3 = f6 * (r1 + s1)
    return [la2 * la2 - la1 * la3, la1, la2, la3, Q(1)]


def quartic_square_root(quartic: Poly4) -> Tuple[Fraction, Poly4]:
    """Port of MySquareRoot(quartic): decompose quartic = alpha * Q^2 with Q a quadratic in 4 vars."""
    # Find a variable i with coeff(x_i^4) != 0 (fast direct formula)
    for pivot in range(4):
        ex4 = [0, 0, 0, 0]
        ex4[pivot] = 4
        a = quartic.get(tuple(ex4), Q(0))
        if a != 0:
            # Q = x_p^2 + (1/(2a)) * x_p * l + (1/(8a^2)) * (4*a*q - l^2)
            # where quartic = a*x_p^4 + x_p^3 * l + x_p^2 * q + ...
            l_poly: Poly4 = {}
            q_poly: Poly4 = {}
            for ex, c in quartic.items():
                if ex[pivot] == 3:
                    nex = list(ex)
                    nex[pivot] = 0
                    l_poly[tuple(nex)] = c
                elif ex[pivot] == 2:
                    nex = list(ex)
                    nex[pivot] = 0
                    q_poly[tuple(nex)] = c
            xp2_ex = [0, 0, 0, 0]
            xp2_ex[pivot] = 2
            xp_poly = p4_var(pivot)
            term1 = {tuple(xp2_ex): Q(1)}
            term2 = p4_scale(p4_mul(xp_poly, l_poly), Q(1) / (2 * a))
            diff = p4_sub(p4_scale(q_poly, 4 * a), p4_mul(l_poly, l_poly))
            term3 = p4_scale(diff, Q(1) / (8 * a * a))
            Q_poly = p4_add(p4_add(term1, term2), term3)
            # Verify exact identity quartic == a * Q_poly^2
            if p4_scale(p4_mul(Q_poly, Q_poly), a) == quartic:
                return a, Q_poly

    # Fallback: pick a pair (i, j) with coeff(x_i^2 * x_j^2) != 0 and solve for Q's 10 coeffs
    # Since quartic = alpha * Q^2, find highest lex monomial m_max = 2 * q_max
    m_max = max(quartic.keys())
    if any(e % 2 != 0 for e in m_max):
        raise ValueError(f"Quartic is not a scalar multiple of a square: max monom {m_max}")
    a = quartic[m_max]
    q_max = (m_max[0] // 2, m_max[1] // 2, m_max[2] // 2, m_max[3] // 2)
    # Compute Q term-by-term in reverse lex order
    from .arith import monoms4_of_degree
    mons2 = monoms4_of_degree(2)
    # Normalize quartic by 1/a so Q[q_max] = 1
    target = p4_scale(quartic, Q(1) / a)
    Q_poly = {q_max: Q(1)}
    for m in mons2:
        if m == q_max:
            continue
        # Product monomial q_max + m
        prod_m = (q_max[0] + m[0], q_max[1] + m[1], q_max[2] + m[2], q_max[3] + m[3])
        rem = target.get(prod_m, Q(0))
        # Subtract already-found pairs (m1, m2) with m1 + m2 == prod_m and m1, m2 > m
        for m1, c1 in Q_poly.items():
            if m1 == q_max:
                continue
            m2 = (prod_m[0] - m1[0], prod_m[1] - m1[1], prod_m[2] - m1[2], prod_m[3] - m1[3])
            if m2 in Q_poly:
                rem -= c1 * Q_poly[m2]
        c_m = rem / 2
        if c_m != 0:
            Q_poly[m] = c_m
    if p4_scale(p4_mul(Q_poly, Q_poly), a) != quartic:
        raise ValueError("quartic_square_root failed exact verification")
    return a, Q_poly


@dataclass
class KummerModel:
    """4*Theta twisted Kummer surface model for a 2-covering."""

    cover: CoverModel
    pushout: List[List[Poly4]]     # 4x4 symmetric matrix B(x) of quadratics
    F_K_raw: Poly4                 # standard Kummer quartic adj(B)[3,3] / x_3^2
    F_K: Poly4                     # primitive integral Kummer quartic
    fk_scale: Fraction             # F_K_raw = fk_scale * F_K
    N: List[List[Poly4]]           # 6x6 symmetric matrix -f6 * wedge(B) of quartics
    covariants: List[Poly4]        # [F0, F1, F2, F3, F4]
    selmer: Tuple[List[Fraction], List[Fraction], Fraction]  # (xi_vals, xi_poly, m)
    partitions: List[Tuple[Tuple[int, int, int], Tuple[int, int, int], List[Fraction], List[Fraction]]]
    quadforms: List[Tuple[Fraction, Fraction, Poly4]]        # 10 triples (chi, alpha, Qeps)


def build_kummer(curve: CurveModel, cover: CoverModel) -> KummerModel:
    """Port of TwistedKummerSurface(J, model) from genus2ctp_calculator_1175.m lines 546-680."""
    f_coeffs = [Q(c) for c in curve.integral_sextic]
    f0, f1, f2, f3, f4, f5, f6 = f_coeffs
    ee = curve.roots_e
    GG = fixed_G_matrix(pf=False)
    HH = mat_scale(cover.HH, Q(1) / cover.lam)

    # Lambda(x0, x1, x2, x3) matching Magma x1, x2, x3, x4
    x0, x1, x2, x3 = p4_var(0), p4_var(1), p4_var(2), p4_var(3)
    z0 = p4_zero()
    mx0, mx1, mx2, mx3 = p4_scale(x0, Q(-1)), p4_scale(x1, Q(-1)), p4_scale(x2, Q(-1)), p4_scale(x3, Q(-1))
    Lambda: List[List[Poly4]] = [
        [z0, z0, x3, z0, x2, x1],
        [z0, mx3, z0, x2, z0, mx0],
        [x3, z0, z0, mx1, mx0, z0],
        [mx2, x1, mx0, z0, z0, z0],
    ]
    LambdaT = [[Lambda[r][c] for r in range(4)] for c in range(6)]

    def lambda_conj(M_mat: MatQ) -> List[List[Poly4]]:
        M_p4 = [[p4_const(M_mat[r][c]) for c in range(6)] for r in range(6)]
        return _p4_mat_mul(_p4_mat_mul(Lambda, M_p4), LambdaT)

    # Pushout B(x) = Lambda * HH * Lambda^T
    B = lambda_conj(HH)
    # adj(B)[3, 3] = det(B[0..2, 0..2])
    B_minor33 = [[B[r][c] for c in range(3)] for r in range(3)]
    F_K_raw = _p4_div_x3_sq(_p4_det3(B_minor33))

    # Primitive integral Kummer quartic
    fk_scale = rational_gcd(F_K_raw.values())
    F_K = p4_scale(F_K_raw, Q(1) / fk_scale)

    # Odd product matrix N = -f6 * wedge(B)
    wedgeB: List[List[Poly4]] = [[p4_zero() for _ in range(6)] for _ in range(6)]
    for i, r in enumerate(WEDGE_IDX_PF_FALSE):
        for j, s in enumerate(WEDGE_IDX_PF_FALSE):
            wedgeB[i][j] = p4_sub(p4_mul(B[r[0]][s[0]], B[r[1]][s[1]]), p4_mul(B[r[0]][s[1]], B[r[1]][s[0]]))
    N = [[p4_scale(wedgeB[i][j], -f6) for j in range(6)] for i in range(6)]

    # Build mats[r] = GG * (GG^{-1} * HH)^r for r = 0..5
    GG_inv = mat_inv(GG)
    TT = mat_mul(GG_inv, HH)
    mats: List[MatQ] = [GG]
    cur_T = mat_eye(6)
    for _ in range(5):
        cur_T = mat_mul(cur_T, TT)
        mats.append(mat_mul(GG, cur_T))

    # Qlist[j] = (1/f6) * sum_{i=j+1..6} f_i * mats[i - j - 1]
    Qlist: List[MatQ] = []
    for j in range(6):
        acc = [[Q(0)] * 6 for _ in range(6)]
        for i in range(j + 1, 7):
            fi = f_coeffs[i]
            if fi:
                M_ij = mats[i - j - 1]
                for r in range(6):
                    for c in range(6):
                        acc[r][c] += fi * M_ij[r][c]
        Qlist.append(mat_scale(acc, Q(1) / f6))

    # QmH = sum_{i,j} Qlist[m][i][j] * wedgeB[i][j]
    QH: List[Poly4] = []
    for m_idx in range(6):
        acc_p = p4_zero()
        Qm = Qlist[m_idx]
        for i in range(6):
            for j in range(6):
                if Qm[i][j]:
                    acc_p = p4_add(acc_p, p4_scale(wedgeB[i][j], Qm[i][j]))
        QH.append(acc_p)
    Q0H, Q1H, Q2H, Q3H, Q4H, Q5H = QH

    # E1, E2, E3 from mats[1], mats[2], mats[3]
    E_list: List[Poly4] = []
    for r_idx in (1, 2, 3):
        Mr = lambda_conj(mats[r_idx])
        minor = [[Mr[r][c] for c in range(3)] for r in range(3)]
        E_list.append(_p4_div_x3_sq(_p4_det3(minor)))
    E1, E2, E3 = E_list
    assert E1 == F_K_raw

    F0 = p4_scale(E1, Q(1) / (2 * f6))
    F1 = p4_sub(Q2H, p4_scale(F0, 2 * f4))
    F2 = p4_add(p4_scale(Q1H, Q(-1)), p4_scale(F0, f3))
    F3 = Q0H
    F4 = p4_sub(
        p4_sub(
            p4_scale(E3, f6),
            p4_add(p4_sub(p4_scale(Q2H, f2), p4_scale(Q1H, f3)), p4_scale(Q0H, f4)),
        ),
        p4_scale(F0, f1 * f5 - 4 * f2 * f4 + 2 * f3 * f3),
    )
    # Exact Fisher-Yan covariant assertions
    assert F2 == p4_sub(p4_scale(E2, Q(-1)), p4_scale(F0, f3))
    assert Q3H == p4_scale(F0, 4 * f5)
    assert Q4H == p4_scale(F0, 6 * f6)
    assert Q5H == p4_zero()
    covariants = [F0, F1, F2, F3, F4]

    # Precompute the 10 quartics Peps and their square roots (alpha, Qeps)
    parts = cubic_partitions(ee)
    roots_data: List[Tuple[Fraction, Poly4, List[Fraction]]] = []
    pairs4 = [(i, j) for i in range(4) for j in range(i, 4)]
    for _, _, c1, c2 in parts:
        la_vec = get_lambdas(f6, c1, c2)
        Peps = p4_zero()
        for j in range(5):
            if la_vec[j]:
                Peps = p4_add(Peps, p4_scale(covariants[j], la_vec[j]))
        alpha, Qeps = quartic_square_root(Peps)
        ee_q: List[Fraction] = []
        for i, j in pairs4:
            ex = [0, 0, 0, 0]
            ex[i] += 1
            ex[j] += 1
            ee_q.append(Qeps.get(tuple(ex), Q(0)))
        roots_data.append((alpha, Qeps, ee_q))

    # Pick a point pt with JJ(pt) != 0 and all 10 chi != 0
    SS = mat_mul(mat_mul(HH, GG_inv), HH)
    chosen_selmer = None
    chosen_quadforms: List[Tuple[Fraction, Fraction, Poly4]] = []

    for pt_int in _CANDIDATE_PTS:
        pt = [Q(x) for x in pt_int]
        # Jacobian matrix Jmat[m][j] = d(Qlist1[m])/du_j at pt = 2 * (Qlist[m] * pt)[j]
        Jmat = [[2 * sum(Qlist[m][j][k] * pt[k] for k in range(6)) for j in range(6)] for m in range(6)]
        JJ_val = mat_det(Jmat)
        if JJ_val == 0:
            continue
        # Evaluate A(pt)
        Z = asm4(pt, pf=False)
        W = star4(asm4(mat_vec(HH, pt), pf=False))
        Y = star4(asm4(mat_vec(SS, pt), pf=False))
        A0 = mat_mul(mat_mul(star4(W), Z), star4(Y))
        A_mat = [[A0[i][j] + A0[j][i] for j in range(4)] for i in range(4)]
        ff = [A_mat[i][j] for i, j in pairs4]

        qfs: List[Tuple[Fraction, Fraction, Poly4]] = []
        ok = True
        for alpha, Qeps, ee_q in roots_data:
            chi = sum(ee_q[k] * ff[k] for k in range(10))
            if chi == 0:
                ok = False
                break
            qfs.append((chi, alpha, Qeps))
        if not ok:
            continue

        # Compute Selmer element <xi, m> at pt
        xi_poly = [sum(pt[r] * Qlist[j][r][c] * pt[c] for r in range(6) for c in range(6)) for j in range(6)]
        xi_vals = [upoly_eval(xi_poly, e) for e in ee]
        m_val = JJ_val / Q(64)
        assert prod(xi_vals) == m_val * m_val
        chosen_selmer = (xi_vals, xi_poly, m_val)
        chosen_quadforms = qfs
        break

    if chosen_selmer is None:
        raise RuntimeError("Failed to find non-degenerate point for TwistedKummerSurface")

    return KummerModel(
        cover=cover,
        pushout=B,
        F_K_raw=F_K_raw,
        F_K=F_K,
        fk_scale=fk_scale,
        N=N,
        covariants=covariants,
        selmer=chosen_selmer,
        partitions=parts,
        quadforms=chosen_quadforms,
    )
