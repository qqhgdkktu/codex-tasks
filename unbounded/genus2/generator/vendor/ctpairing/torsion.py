"""2-torsion subgroup, Weil pairing matrix, basis conversion, and rational torsion order."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import gcd, prod
from typing import Dict, List, Optional, Sequence, Tuple

from .arith import Q, is_prime, squarefree_part_q
from .curve import CurveModel


@dataclass
class TorsionData:
    basis_labels: List[str]          # ["T1", "T2", "T3", "T4"]
    weil_matrix: List[List[int]]     # 4x4 in {+1, -1}
    weil_inv_f2: List[List[int]]     # 4x4 over F_2
    all_16_checked: bool
    torsion_order: Optional[int]     # 16 if proved J(Q)_tors = J[2], else None
    torsion_bound_gcd: int           # gcd of good-prime Jacobian orders
    odd_factor: int                  # odd part of torsion_bound_gcd
    good_prime_orders: List[Tuple[int, int, int, int]]  # (p, #C(F_p), #C(F_{p^2}), #J(F_p))


def weil_pairing_matrix(curve: CurveModel) -> Tuple[List[List[int]], List[List[int]], bool]:
    """Compute the Weil pairing matrix on T_i = [(w_i, 0) - infinity], i = 0..3,
    and verify all 16 two-torsion points.
    Each T_i corresponds to the 2-element subset {i, 5} of the 6 branch points {0..5}.
    In Pic^0(C)[2], addition is symmetric difference of even-size subsets modulo complement,
    and the Weil pairing is e_2(S, T) = (-1)^{|S cap T|}.
    """
    basis_sets = [{i, 5} for i in range(4)]

    # Verify all 16 subsets generate 16 distinct elements of J[2] (mod complement {0..5})
    full = {0, 1, 2, 3, 4, 5}
    seen = set()
    for mask in range(16):
        s: set[int] = set()
        for i in range(4):
            if (mask >> i) & 1:
                s ^= basis_sets[i]
        # Canonicalize modulo complement
        comp = full - s
        canon = frozenset(s) if len(s) < len(comp) or (len(s) == len(comp) and min(s) < min(comp)) else frozenset(comp)
        if len(canon) % 2 != 0:
            raise ValueError("Invalid 2-torsion divisor parity")
        seen.add(canon)
    all_16 = len(seen) == 16

    W_mult = [[1 if (len(basis_sets[i] & basis_sets[j]) % 2 == 0) else -1 for j in range(4)] for i in range(4)]
    W_f2 = [[0 if W_mult[i][j] == 1 else 1 for j in range(4)] for i in range(4)]

    # Invert W_f2 over F_2 by Gaussian elimination
    aug = [W_f2[i][:] + [1 if i == j else 0 for j in range(4)] for i in range(4)]
    for col in range(4):
        piv = next((r for r in range(col, 4) if aug[r][col] == 1), None)
        if piv is None:
            raise ValueError("Weil pairing matrix is singular over F_2")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        for r in range(4):
            if r != col and aug[r][col] == 1:
                for c in range(8):
                    aug[r][c] ^= aug[col][c]
    W_inv = [row[4:] for row in aug]

    # Verify W_f2 * W_inv == I_4
    for i in range(4):
        for j in range(4):
            val = sum(W_f2[i][k] * W_inv[k][j] for k in range(4)) % 2
            if val != (1 if i == j else 0):
                raise ValueError("Weil matrix inverse verification failed")

    return W_mult, W_inv, all_16


def convert_descent_to_characters(
    a_coords: Sequence[Fraction],
    weil_inv_f2: Sequence[Sequence[int]],
) -> List[int]:
    """Convert 4 descent coordinates (a_1..a_4) to coefficient characters b_i in Q*/Q*^2.
    For the standard basis T_i = [(w_i,0) - inf], b_i = prod_{j != i} a_j (squarefree integer).
    """
    if len(a_coords) < 4:
        raise ValueError("Expected at least 4 descent coordinates")
    a4 = [Q(a_coords[i]) for i in range(4)]
    b: List[int] = []
    for i in range(4):
        p = Q(1)
        for j in range(4):
            if weil_inv_f2[i][j] == 1:
                p *= a4[j]
        b.append(squarefree_part_q(p))
    return b


def verify_double_conversion(
    a_coords: Sequence[Fraction],
    weil_inv_f2: Sequence[Sequence[int]],
) -> bool:
    """Verify applying the basis conversion twice returns a_coords modulo squares."""
    b = convert_descent_to_characters(a_coords, weil_inv_f2)
    a_back = convert_descent_to_characters([Q(x) for x in b], weil_inv_f2)
    a_orig = [squarefree_part_q(Q(a_coords[i])) for i in range(4)]
    return a_back == a_orig


def count_curve_fp_and_fp2(W: Sequence[int], p: int) -> Tuple[int, int, int]:
    """Exact point counts #C(F_p), #C(F_{p^2}), and #J(F_p) for U^2 = prod_{i=0..4}(W - w_i).
    Requires p odd and good reduction (all w_i distinct mod p).
    """
    wmod = [w % p for w in W]
    if len(set(wmod)) != 5:
        raise ValueError(f"Prime {p} is a bad prime for the quintic model")
    # Precompute quadratic character chi(a) in {-1, 0, +1} on F_p
    half = (p - 1) // 2
    chi = [0] * p
    for x in range(1, p):
        chi[(x * x) % p] = 1
    for x in range(1, p):
        if chi[x] == 0:
            chi[x] = -1

    # Count #C(F_p): 1 (infinity) + sum_{x in F_p} (1 + chi(F(x)))
    n1 = 1
    w0, w1, w2, w3, w4 = wmod
    for x in range(p):
        v = ((x - w0) * (x - w1) % p) * ((x - w2) * (x - w3) % p) % p * (x - w4) % p
        n1 += 1 + chi[v]

    # Count #C(F_{p^2}): represent F_{p^2} = F_p[t]/(t^2 - d) with d a non-square in F_p.
    # An element u + v*t in F_{p^2} is a square iff:
    #   v == 0: always a square in F_{p^2} (since every element of F_p has a sqrt in F_{p^2}!)
    #   v != 0: iff its norm N(u + v*t) = u^2 - d*v^2 is a square in F_p!
    # Wait: let's double check!
    #   If z in F_{p^2}^*, z is a square in F_{p^2}^* iff z^{(p^2-1)/2} = 1
    #   iff (z^{p+1})^{(p-1)/2} = 1 iff N_{F_{p^2}/F_p}(z) is a square in F_p^*!
    #   And for z = u in F_p^*, N(u) = u^2 is ALWAYS a square in F_p^*, so chi_2(u) = +1!
    #   So for ALL z = u + v*t in F_{p^2}, chi_2(z) = 0 if z==0 else chi( (u^2 - d*v^2) % p )!
    d = next(a for a in range(2, p) if chi[a] == -1)

    # For v = 0 (x in F_p): F(x) in F_p, so if F(x) == 0 -> +1 point, else +2 points
    n2 = 1  # infinity
    for x in range(p):
        v = ((x - w0) * (x - w1) % p) * ((x - w2) * (x - w3) % p) % p * (x - w4) % p
        n2 += 1 if v == 0 else 2

    # For v != 0: by Frobenius symmetry (u + v*t <-> u - v*t have the same norm of F(x)),
    # we only loop v in 1..(p-1)//2 and double!
    # Note: for v != 0, x = u + v*t is never a root of F (since all roots are in F_p), so F(x) != 0!
    # And N(F(u + v*t)) = prod_{k=0..4} N((u - w_k) + v*t) = prod_{k=0..4} ((u - w_k)^2 - d*v^2) mod p!
    # That's PURE F_p arithmetic!
    sq = [(a * a) % p for a in range(p)]
    extra = 0
    for v in range(1, half + 1):
        dv2 = (d * sq[v]) % p
        for u in range(p):
            n0 = (sq[(u - w0) % p] - dv2) % p
            n1_ = (sq[(u - w1) % p] - dv2) % p
            n2_ = (sq[(u - w2) % p] - dv2) % p
            n3_ = (sq[(u - w3) % p] - dv2) % p
            n4_ = (sq[(u - w4) % p] - dv2) % p
            norm_val = (n0 * n1_ % p) * (n2_ * n3_ % p) % p * n4_ % p
            # norm_val != 0 because dv2 is a non-square
            extra += 1 + chi[norm_val]
    n2 += 2 * extra

    num = n1 * n1 + n2
    assert num % 2 == 0
    nj = num // 2 - p
    return n1, n2, nj


def compute_torsion_data(
    curve: CurveModel,
    bad_primes: Optional[Sequence[int]] = None,
    max_good_primes: int = 12,
) -> TorsionData:
    """Compute Weil pairing matrix, check all 16 two-torsion points, and bound #J(Q)_tors
    using good-prime Jacobian orders.
    """
    W_mult, W_inv, all_16 = weil_pairing_matrix(curve)
    bad = set(bad_primes) if bad_primes is not None else set(curve.bad_primes_quintic())
    bad.add(2)

    orders: List[Tuple[int, int, int, int]] = []
    # Scan odd good primes >= 3
    p = 3
    proved_16 = False
    while len(orders) < max_good_primes:
        if p not in bad and is_prime(p):
            wmod = [w % p for w in curve.quintic_roots]
            if len(set(wmod)) == 5:
                n1, n2, nj = count_curve_fp_and_fp2(curve.quintic_roots, p)
                orders.append((p, n1, n2, nj))
                # Check if any pair (p_a, p_b) proves |J(Q)_tors| = 16:
                #   gcd(N_a, N_b) == 16 and p_a \nmid N_b and p_b \nmid N_a
                for p_a, _, _, n_a in orders[:-1]:
                    if gcd(n_a, nj) == 16 and (nj % p_a != 0) and (n_a % p != 0):
                        proved_16 = True
                        break
                if proved_16:
                    break
        p += 2

    g = 0
    for _, _, _, nj in orders:
        g = gcd(g, nj)
    odd = g
    while odd > 0 and odd % 2 == 0:
        odd //= 2

    torsion_order = 16 if proved_16 else None
    return TorsionData(
        basis_labels=["T1", "T2", "T3", "T4"],
        weil_matrix=W_mult,
        weil_inv_f2=W_inv,
        all_16_checked=all_16,
        torsion_order=torsion_order,
        torsion_bound_gcd=g,
        odd_factor=odd,
        good_prime_orders=orders,
    )
