"""Exact arithmetic primitives over Z, Q, F_p, and polynomial rings (no floats in exact paths)."""

from __future__ import annotations

from fractions import Fraction
from functools import reduce
from math import gcd, isqrt
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

Q = Fraction
Monom4 = Tuple[int, int, int, int]
Poly4 = Dict[Monom4, Fraction]

# ---------------------------------------------------------------------------
# Basic integer / rational arithmetic
# ---------------------------------------------------------------------------

def lcm(a: int, b: int) -> int:
    return abs(a * b) // gcd(a, b) if a and b else 0


def rational_gcd(vals: Iterable[Fraction]) -> Fraction:
    """Positive rational g such that vals / g are coprime integers."""
    num_g = 0
    den_l = 1
    for v in vals:
        q = Q(v)
        if q == 0:
            continue
        num_g = gcd(num_g, abs(q.numerator))
        den_l = lcm(den_l, q.denominator)
    if num_g == 0:
        return Q(0)
    return Q(num_g, den_l)


def primitivize_vec(vals: Sequence[Fraction]) -> Tuple[List[Fraction], Fraction]:
    g = rational_gcd(vals)
    if g == 0:
        return [Q(0) for _ in vals], Q(0)
    return [Q(v) / g for v in vals], g


def is_square_int(n: int) -> Optional[int]:
    if n < 0:
        return None
    r = isqrt(n)
    return r if r * r == n else None


def is_square_q(q: Fraction) -> Optional[Fraction]:
    q = Q(q)
    if q < 0:
        return None
    rn = is_square_int(q.numerator)
    if rn is None:
        return None
    rd = is_square_int(q.denominator)
    if rd is None:
        return None
    return Q(rn, rd)


def vp(n: int, p: int) -> Tuple[int, int]:
    """Return (v_p(n), n / p^{v_p(n)}) for nonzero integer n."""
    if n == 0:
        raise ValueError("vp(0) is infinite")
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v, n


def vp_q(q: Fraction, p: int) -> int:
    q = Q(q)
    if q == 0:
        return 10**9
    va, _ = vp(abs(q.numerator), p)
    vb, _ = vp(q.denominator, p)
    return va - vb


def unit_mod(q: Fraction, p: int, mod: int) -> int:
    q = Q(q)
    v = vp_q(q, p)
    if v >= 0:
        q = q / Q(p ** v)
    else:
        q = q * Q(p ** (-v))
    return (q.numerator % mod) * pow(q.denominator, -1, mod) % mod


def hilbert_symbol(a: Fraction, b: Fraction, p: int) -> int:
    """Exact Hilbert symbol (a, b)_p in {+1, -1}. p=0 means real place."""
    a, b = Q(a), Q(b)
    if a == 0 or b == 0:
        raise ValueError("Hilbert symbol requires nonzero arguments")
    if p == 0:
        return -1 if (a < 0 and b < 0) else 1
    av, bv = vp_q(a, p), vp_q(b, p)
    if p == 2:
        u = unit_mod(a, 2, 8)
        v = unit_mod(b, 2, 8)
        exp = ((u - 1) // 2) * ((v - 1) // 2) + av * ((v * v - 1) // 8) + bv * ((u * u - 1) // 8)
        return -1 if (exp & 1) else 1
    u = unit_mod(a, p, p)
    v = unit_mod(b, p, p)
    la = pow(u, (p - 1) // 2, p)
    lb = pow(v, (p - 1) // 2, p)
    la = -1 if la == p - 1 else 1
    lb = -1 if lb == p - 1 else 1
    s = -1 if ((av * bv * ((p - 1) // 2)) & 1) else 1
    if bv & 1:
        s *= la
    if av & 1:
        s *= lb
    return s


def factorint_exact(n: int) -> Dict[int, int]:
    """Exact prime factorization of |n| for nonzero integer n."""
    n = abs(int(n))
    if n == 0:
        raise ValueError("Cannot factor 0")
    if n == 1:
        return {}
    try:
        from sympy.ntheory import factorint
        return {int(p): int(e) for p, e in factorint(n).items()}
    except ImportError:
        pass
    # Fallback trial division + Pollard rho
    res: Dict[int, int] = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d = 3 if d == 2 else d + 2
    if n > 1:
        res[n] = res.get(n, 0) + 1
    return res


def prime_divisors(n: int) -> List[int]:
    if n == 0:
        return []
    return sorted(factorint_exact(abs(int(n))).keys())


def squarefree_part_q(q: Fraction) -> int:
    """Return squarefree integer in the same Q*/Q*^2 class as q."""
    q = Q(q)
    if q == 0:
        return 0
    sign = -1 if q < 0 else 1
    n = abs(q.numerator) * q.denominator
    fac = factorint_exact(n)
    out = sign
    for p, e in fac.items():
        if e & 1:
            out *= p
    return out


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n in (2, 3, 5, 7, 11, 13):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    try:
        from sympy.ntheory import isprime
        return bool(isprime(n))
    except ImportError:
        d = 5
        while d * d <= n:
            if n % d == 0 or n % (d + 2) == 0:
                return False
            d += 6
        return True


def sqrt_mod_p(a: int, p: int) -> Optional[int]:
    """Tonelli–Shanks square root of a mod prime p."""
    a %= p
    if a == 0:
        return 0
    if p == 2:
        return a
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 1
        tmp = (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


def sqrt_mod_pk(a: int, p: int, k: int) -> Optional[int]:
    """Square root of a mod p^k for odd prime p (or p=2) when a is a unit square."""
    if k <= 0:
        return 0
    if p == 2:
        if a % 8 != 1:
            return None
        r = 1
        mod = 8
        while mod < (1 << k):
            mod2 = min(1 << k, mod * mod // 2)
            # Hensel lift: r' = r - (r^2 - a)/(2r)
            diff = (r * r - a) // 2
            inv_r = pow(r, -1, mod2)
            r = (r - diff * inv_r) % mod2
            mod = mod2
        return r % (1 << k)
    r = sqrt_mod_p(a, p)
    if r is None:
        return None
    mod = p
    target = p ** k
    while mod < target:
        mod2 = min(target, mod * mod)
        inv2r = pow(2 * r, -1, mod2)
        r = (r - (r * r - a) * inv2r) % mod2
        mod = mod2
    return r % target


# ---------------------------------------------------------------------------
# Exact Matrix Algebra over Q
# ---------------------------------------------------------------------------

MatQ = List[List[Fraction]]


def mat_eye(n: int) -> MatQ:
    return [[Q(1 if i == j else 0) for j in range(n)] for i in range(n)]


def mat_zero(m: int, n: int) -> MatQ:
    return [[Q(0) for _ in range(n)] for _ in range(m)]


def mat_transpose(A: MatQ) -> MatQ:
    if not A:
        return []
    m, n = len(A), len(A[0])
    return [[A[i][j] for i in range(m)] for j in range(n)]


def mat_mul(A: MatQ, B: MatQ) -> MatQ:
    m, k = len(A), len(A[0])
    n = len(B[0])
    out = [[Q(0) for _ in range(n)] for _ in range(m)]
    for i in range(m):
        Ai = A[i]
        oi = out[i]
        for t in range(k):
            a = Ai[t]
            if a:
                Bt = B[t]
                for j in range(n):
                    if Bt[j]:
                        oi[j] += a * Bt[j]
    return out


def mat_vec(A: MatQ, v: Sequence[Fraction]) -> List[Fraction]:
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def vec_mat(v: Sequence[Fraction], A: MatQ) -> List[Fraction]:
    n = len(A[0])
    return [sum(v[i] * A[i][j] for i in range(len(v))) for j in range(n)]


def mat_scale(A: MatQ, c: Fraction) -> MatQ:
    c = Q(c)
    return [[x * c for x in row] for row in A]


def mat_add(A: MatQ, B: MatQ) -> MatQ:
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_sub(A: MatQ, B: MatQ) -> MatQ:
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_det(A: MatQ) -> Fraction:
    n = len(A)
    M = [list(row) for row in A]
    det = Q(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Q(0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        pv = M[col][col]
        det *= pv
        for r in range(col + 1, n):
            if M[r][col] != 0:
                fac = M[r][col] / pv
                for c in range(col + 1, n):
                    M[r][c] -= fac * M[col][c]
    return det


def mat_inv(A: MatQ) -> MatQ:
    n = len(A)
    M = [list(A[i]) + [Q(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ZeroDivisionError("Singular matrix")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                for c in range(col, 2 * n):
                    M[r][c] -= fac * M[col][c]
    return [row[n:] for row in M]


def mat_rref(A: MatQ) -> Tuple[MatQ, List[int]]:
    if not A:
        return [], []
    m, n = len(A), len(A[0])
    M = [list(row) for row in A]
    pivots: List[int] = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                for j in range(c, n):
                    M[i][j] -= fac * M[r][j]
        pivots.append(c)
        r += 1
        if r == m:
            break
    return M, pivots


def mat_right_kernel(A: MatQ) -> List[List[Fraction]]:
    """Basis of {x : A x = 0}."""
    if not A:
        return []
    n = len(A[0])
    R, pivots = mat_rref(A)
    piv_set = set(pivots)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis: List[List[Fraction]] = []
    for fc in free_cols:
        v = [Q(0)] * n
        v[fc] = Q(1)
        for row_idx, pc in enumerate(pivots):
            v[pc] = -R[row_idx][fc]
        basis.append(v)
    return basis


def mat_solve_right(A: MatQ, b: Sequence[Fraction]) -> List[Fraction]:
    """Solve A x = b over Q. Raises ValueError if inconsistent."""
    m = len(A)
    n = len(A[0])
    aug = [list(A[i]) + [Q(b[i])] for i in range(m)]
    R, pivots = mat_rref(aug)
    if any(p == n for p in pivots):
        raise ValueError("Inconsistent linear system")
    x = [Q(0)] * n
    for row_idx, pc in enumerate(pivots):
        x[pc] = R[row_idx][n]
    return x


def mat_rank(A: MatQ) -> int:
    _, pivots = mat_rref(A)
    return len(pivots)


# ---------------------------------------------------------------------------
# Exterior square, ASM, and Hodge star (Fisher-Yan conventions)
# ---------------------------------------------------------------------------

WEDGE_IDX_PF_FALSE = [(0, 1), (0, 2), (1, 2), (0, 3), (3, 1), (2, 3)]
WEDGE_IDX_PF_TRUE = [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3)]


def wedge6(M: MatQ, pf: bool = False) -> MatQ:
    ii = WEDGE_IDX_PF_TRUE if pf else WEDGE_IDX_PF_FALSE
    return [
        [M[r[0]][s[0]] * M[r[1]][s[1]] - M[r[0]][s[1]] * M[r[1]][s[0]] for s in ii]
        for r in ii
    ]


def asm4(x: Sequence[Fraction], pf: bool = False) -> MatQ:
    e = Q(1) if pf else Q(-1)
    return [
        [Q(0), Q(x[0]), Q(x[1]), Q(x[3])],
        [-Q(x[0]), Q(0), Q(x[2]), e * Q(x[4])],
        [-Q(x[1]), -Q(x[2]), Q(0), Q(x[5])],
        [-Q(x[3]), -e * Q(x[4]), -Q(x[5]), Q(0)],
    ]


def star4(A: MatQ) -> MatQ:
    return [
        [Q(0), A[3][2], A[1][3], A[2][1]],
        [A[2][3], Q(0), A[3][0], A[0][2]],
        [A[3][1], A[0][3], Q(0), A[1][0]],
        [A[1][2], A[2][0], A[0][1], Q(0)],
    ]


# ---------------------------------------------------------------------------
# Exact Matrix Algebra over F_p
# ---------------------------------------------------------------------------

def fp_rref(A: List[List[int]], p: int) -> Tuple[List[List[int]], List[int]]:
    if not A:
        return [], []
    m, n = len(A), len(A[0])
    M = [[x % p for x in row] for row in A]
    pivots: List[int] = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            M[r], M[piv] = M[piv], M[r]
        inv_pv = pow(M[r][c], -1, p)
        M[r] = [(x * inv_pv) % p for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                for j in range(c, n):
                    M[i][j] = (M[i][j] - fac * M[r][j]) % p
        pivots.append(c)
        r += 1
        if r == m:
            break
    return M, pivots


def fp_left_kernel(A: List[List[int]], p: int) -> List[List[int]]:
    """Basis of {v : v A = 0 mod p} (matches Magma KernelMatrix(A))."""
    if not A:
        return []
    m, n = len(A), len(A[0])
    AT = [[A[i][j] % p for i in range(m)] for j in range(n)]
    R, pivots = fp_rref(AT, p)
    piv_set = set(pivots)
    free_cols = [c for c in range(m) if c not in piv_set]
    basis: List[List[int]] = []
    for fc in free_cols:
        v = [0] * m
        v[fc] = 1
        for row_idx, pc in enumerate(pivots):
            v[pc] = (-R[row_idx][fc]) % p
        basis.append(v)
    return basis


# ---------------------------------------------------------------------------
# Smith Normal Form over Z (for small matrices: right unimodular U in U^-1)
# ---------------------------------------------------------------------------

def smith_right_unimodular(M_in: List[List[int]]) -> List[List[int]]:
    """Return unimodular Q (n x n) such that P * M * Q = D is in Smith normal form.
    Matches Magma's `_, _, S := SmithForm(M)` where `S` is the right multiplier.
    """
    m = len(M_in)
    n = len(M_in[0])
    A = [[int(x) for x in row] for row in M_in]
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def swap_rows(i: int, j: int) -> None:
        A[i], A[j] = A[j], A[i]
        U[i], U[j] = U[j], U[i]

    def swap_cols(i: int, j: int) -> None:
        for r in range(m):
            A[r][i], A[r][j] = A[r][j], A[r][i]
        for r in range(n):
            V[r][i], V[r][j] = V[r][j], V[r][i]

    def add_row(dst: int, src: int, k: int) -> None:
        for c in range(n):
            A[dst][c] += k * A[src][c]
        for c in range(m):
            U[dst][c] += k * U[src][c]

    def add_col(dst: int, src: int, k: int) -> None:
        for r in range(m):
            A[r][dst] += k * A[r][src]
        for r in range(n):
            V[r][dst] += k * V[r][src]

    k_max = min(m, n)
    for k in range(k_max):
        while True:
            # Find smallest nonzero entry in submatrix [k:, k:]
            best = None
            for i in range(k, m):
                for j in range(k, n):
                    if A[i][j] != 0:
                        if best is None or abs(A[i][j]) < best[0]:
                            best = (abs(A[i][j]), i, j)
            if best is None:
                return V
            _, bi, bj = best
            if bi != k:
                swap_rows(k, bi)
            if bj != k:
                swap_cols(k, bj)
            if A[k][k] < 0:
                for c in range(n):
                    A[k][c] = -A[k][c]
                for c in range(m):
                    U[k][c] = -U[k][c]
            # Eliminate row k and col k
            changed = False
            for i in range(k + 1, m):
                if A[i][k] != 0:
                    q = A[i][k] // A[k][k]
                    add_row(i, k, -q)
                    if A[i][k] != 0:
                        changed = True
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    q = A[k][j] // A[k][k]
                    add_col(j, k, -q)
                    if A[k][j] != 0:
                        changed = True
            if changed:
                continue
            # Check divisibility in submatrix
            div_fail = None
            for i in range(k + 1, m):
                for j in range(k + 1, n):
                    if A[i][j] % A[k][k] != 0:
                        div_fail = i
                        break
                if div_fail is not None:
                    break
            if div_fail is not None:
                add_row(k, div_fail, 1)
                continue
            break
    return V


# ---------------------------------------------------------------------------
# LLL on a positive-definite symmetric Gram matrix (returns unimodular T)
# ---------------------------------------------------------------------------

def lll_gram(G_in: List[List[Fraction]], delta: Fraction = Q(3, 4)) -> List[List[int]]:
    """LLL reduction of a positive-definite symmetric Gram matrix G over Q.
    Returns unimodular integer matrix T (rows are reduced basis in original coords),
    matching Magma's `_, T := LLLGram(G)`.
    """
    n = len(G_in)
    G = [[Q(G_in[i][j]) for j in range(n)] for i in range(n)]
    T = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def gram_entry(i: int, j: int) -> Fraction:
        return sum(T[i][a] * G[a][b] * T[j][b] for a in range(n) for b in range(n))

    def compute_gs() -> Tuple[List[List[Fraction]], List[Fraction]]:
        mu = [[Q(0)] * n for _ in range(n)]
        B = [Q(0)] * n
        for i in range(n):
            for j in range(i):
                s = gram_entry(i, j) - sum(mu[i][k] * mu[j][k] * B[k] for k in range(j))
                mu[i][j] = s / B[j]
            B[i] = gram_entry(i, i) - sum(mu[i][k] ** 2 * B[k] for k in range(i))
        return mu, B

    mu, B = compute_gs()
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Q(1, 2):
                # exact nearest integer
                num, den = mu[k][j].numerator, mu[k][j].denominator
                q = (num + den // 2) // den if num >= 0 else -((-num + den // 2) // den)
                if q != 0:
                    for c in range(n):
                        T[k][c] -= q * T[j][c]
                    mu, B = compute_gs()
        if B[k] >= (delta - mu[k][k - 1] ** 2) * B[k - 1]:
            k += 1
        else:
            T[k], T[k - 1] = T[k - 1], T[k]
            mu, B = compute_gs()
            k = max(k - 1, 1)
    return T


# ---------------------------------------------------------------------------
# Univariate polynomials over Q (low-degree first: c[0] + c[1]*x + ...)
# ---------------------------------------------------------------------------

def upoly_trim(a: List[Fraction]) -> List[Fraction]:
    out = [Q(x) for x in a]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def upoly_deg(a: Sequence[Fraction]) -> int:
    for i in range(len(a) - 1, -1, -1):
        if a[i] != 0:
            return i
    return -1


def upoly_add(a: Sequence[Fraction], b: Sequence[Fraction]) -> List[Fraction]:
    n = max(len(a), len(b))
    out = [Q(0)] * n
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] += v
    return upoly_trim(out)


def upoly_sub(a: Sequence[Fraction], b: Sequence[Fraction]) -> List[Fraction]:
    n = max(len(a), len(b))
    out = [Q(0)] * n
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] -= v
    return upoly_trim(out)


def upoly_mul(a: Sequence[Fraction], b: Sequence[Fraction]) -> List[Fraction]:
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return upoly_trim(out)


def upoly_divmod(a: Sequence[Fraction], b: Sequence[Fraction]) -> Tuple[List[Fraction], List[Fraction]]:
    a = upoly_trim(list(a))
    b = upoly_trim(list(b))
    db = upoly_deg(b)
    if db < 0:
        raise ZeroDivisionError("Polynomial division by zero")
    da = upoly_deg(a)
    if da < db:
        return [Q(0)], a
    q = [Q(0)] * (da - db + 1)
    r = list(a)
    lc = b[db]
    for i in range(da - db, -1, -1):
        if len(r) > i + db and r[i + db] != 0:
            c = r[i + db] / lc
            q[i] = c
            for j in range(db + 1):
                r[i + j] -= c * b[j]
    return upoly_trim(q), upoly_trim(r)


def upoly_eval(a: Sequence[Fraction], x: Fraction) -> Fraction:
    res = Q(0)
    x = Q(x)
    for c in reversed(a):
        res = res * x + c
    return res


def upoly_deriv(a: Sequence[Fraction]) -> List[Fraction]:
    if len(a) <= 1:
        return [Q(0)]
    return upoly_trim([Q(i) * a[i] for i in range(1, len(a))])


def upoly_from_roots(roots: Sequence[Fraction], lead: Fraction = Q(1)) -> List[Fraction]:
    p = [Q(lead)]
    for r in roots:
        p = upoly_mul(p, [-Q(r), Q(1)])
    return p


def upoly_resultant(a: Sequence[Fraction], b: Sequence[Fraction]) -> Fraction:
    """Exact resultant Res(a, b) via Sylvester determinant."""
    a = upoly_trim(list(a))
    b = upoly_trim(list(b))
    da = upoly_deg(a)
    db = upoly_deg(b)
    if da < 0 or db < 0:
        return Q(0)
    if da == 0 and db == 0:
        return Q(1)
    if da == 0:
        return a[0] ** db
    if db == 0:
        return b[0] ** da
    n = da + db
    M = [[Q(0)] * n for _ in range(n)]
    # Top db rows: coefficients of a (high degree first)
    for i in range(db):
        for j in range(da + 1):
            M[i][i + j] = a[da - j]
    # Bottom da rows: coefficients of b (high degree first)
    for i in range(da):
        for j in range(db + 1):
            M[db + i][i + j] = b[db - j]
    return mat_det(M)


def lagrange_interpolate(xs: Sequence[Fraction], ys: Sequence[Fraction]) -> List[Fraction]:
    """Return polynomial p (low-degree first) with p(xs[i]) = ys[i]."""
    n = len(xs)
    total = [Q(0)]
    for i in range(n):
        if ys[i] == 0:
            continue
        num = [Q(1)]
        den = Q(1)
        for j in range(n):
            if i == j:
                continue
            num = upoly_mul(num, [-Q(xs[j]), Q(1)])
            den *= Q(xs[i]) - Q(xs[j])
        scale = Q(ys[i]) / den
        total = upoly_add(total, [c * scale for c in num])
    return upoly_trim(total)


# ---------------------------------------------------------------------------
# Sparse 4-variable polynomials over Q
# ---------------------------------------------------------------------------

def p4_zero() -> Poly4:
    return {}


def p4_const(c: Fraction) -> Poly4:
    c = Q(c)
    return {(0, 0, 0, 0): c} if c else {}


def p4_var(i: int) -> Poly4:
    ex = [0, 0, 0, 0]
    ex[i] = 1
    return {tuple(ex): Q(1)}


def p4_add(a: Poly4, b: Poly4) -> Poly4:
    out = dict(a)
    for ex, v in b.items():
        nv = out.get(ex, Q(0)) + v
        if nv:
            out[ex] = nv
        elif ex in out:
            del out[ex]
    return out


def p4_sub(a: Poly4, b: Poly4) -> Poly4:
    out = dict(a)
    for ex, v in b.items():
        nv = out.get(ex, Q(0)) - v
        if nv:
            out[ex] = nv
        elif ex in out:
            del out[ex]
    return out


def p4_scale(a: Poly4, c: Fraction) -> Poly4:
    c = Q(c)
    if not c:
        return {}
    return {ex: v * c for ex, v in a.items()}


def p4_mul(a: Poly4, b: Poly4) -> Poly4:
    if not a or not b:
        return {}
    out: Poly4 = {}
    for ex, v in a.items():
        for ey, w in b.items():
            ez = (ex[0] + ey[0], ex[1] + ey[1], ex[2] + ey[2], ex[3] + ey[3])
            out[ez] = out.get(ez, Q(0)) + v * w
    return {ex: v for ex, v in out.items() if v}


def p4_eval(a: Poly4, pt: Sequence[Fraction]) -> Fraction:
    s = Q(0)
    x0, x1, x2, x3 = pt
    for (e0, e1, e2, e3), c in a.items():
        s += c * (x0 ** e0) * (x1 ** e1) * (x2 ** e2) * (x3 ** e3)
    return s


def p4_deriv(a: Poly4, var_idx: int) -> Poly4:
    out: Poly4 = {}
    for ex, c in a.items():
        e = ex[var_idx]
        if e:
            nex = list(ex)
            nex[var_idx] = e - 1
            out[tuple(nex)] = c * e
    return out


def p4_to_terms(a: Poly4) -> List[List[object]]:
    """Canonical sorted sparse term list [[e0,e1,e2,e3], 'num/den']."""
    return [[list(ex), str(a[ex])] for ex in sorted(a.keys()) if a[ex] != 0]


def p4_from_terms(terms: Sequence[Sequence[object]]) -> Poly4:
    out: Poly4 = {}
    for ex, c in terms:
        q = Q(str(c))
        if q:
            key = (int(ex[0]), int(ex[1]), int(ex[2]), int(ex[3]))
            out[key] = out.get(key, Q(0)) + q
    return {ex: v for ex, v in out.items() if v}


def p4_reduce_mod_quartic(poly: Poly4, FK: Poly4, lead_monom: Optional[Monom4] = None) -> Poly4:
    """Reduce a homogeneous polynomial modulo a degree-4 quartic FK in reverse lex order."""
    if not poly:
        return {}
    if lead_monom is None:
        lead_monom = max(FK.keys())
    lc = FK[lead_monom]
    lm0, lm1, lm2, lm3 = lead_monom
    fk_items = list(FK.items())
    res = dict(poly)
    # Single reverse-lex pass over all monomials of the same total degree that are divisible by lead_monom
    deg = sum(next(iter(res.keys())))
    if deg == 4:
        if lead_monom in res:
            fac = res[lead_monom] / lc
            for fex, fv in fk_items:
                nv = res.get(fex, Q(0)) - fac * fv
                if nv:
                    res[fex] = nv
                elif fex in res:
                    del res[fex]
        return res
    # General homogeneous degree > 4: iterate shift monomials of degree (deg - 4) in reverse lex order
    for shift in monoms4_of_degree(deg - 4):
        target = (shift[0] + lm0, shift[1] + lm1, shift[2] + lm2, shift[3] + lm3)
        val = res.get(target, Q(0))
        if val == 0:
            continue
        fac = val / lc
        s0, s1, s2, s3 = shift
        for (f0, f1, f2, f3), fv in fk_items:
            nex = (f0 + s0, f1 + s1, f2 + s2, f3 + s3)
            nv = res.get(nex, Q(0)) - fac * fv
            if nv:
                res[nex] = nv
            elif nex in res:
                del res[nex]
    return res


def monoms4_of_degree(deg: int) -> List[Monom4]:
    out: List[Monom4] = []
    for a in range(deg, -1, -1):
        for b in range(deg - a, -1, -1):
            for c in range(deg - a - b, -1, -1):
                out.append((a, b, c, deg - a - b - c))
    return out


# ---------------------------------------------------------------------------
# Exact Quadratic Form Isotropic Subspace Solver over Q
# ---------------------------------------------------------------------------

def _solve_ternary_diag(a: int, b: int, c: int) -> Optional[Tuple[int, int, int]]:
    """Solve a*x^2 + b*y^2 + c*z^2 = 0 in nonzero integers (x,y,z), or return None.
    Uses Legendre's descent / Cremona-Rusin LLL lattice reduction.
    """
    # Remove common gcd and square factors
    g = gcd(gcd(abs(a), abs(b)), abs(c))
    a //= g; b //= g; c //= g
    # Make a, b, c squarefree and track scale factors
    def sqfree(n: int) -> Tuple[int, int]:
        s = -1 if n < 0 else 1
        n = abs(n)
        fac = factorint_exact(n)
        sf = s
        rt = 1
        for p, e in fac.items():
            rt *= p ** (e // 2)
            if e & 1:
                sf *= p
        return sf, rt

    a0, ra = sqfree(a)
    b0, rb = sqfree(b)
    c0, rc = sqfree(c)
    # Check signs
    if (a0 > 0 and b0 > 0 and c0 > 0) or (a0 < 0 and b0 < 0 and c0 < 0):
        return None
    # Make pairwise coprime by transferring common prime factors
    # If p | gcd(a0, b0), replace z -> p*z and divide a0, b0 by p, multiply c0 by p
    scale_x, scale_y, scale_z = 1, 1, 1
    for _ in range(3):
        gab = gcd(abs(a0), abs(b0))
        if gab > 1:
            a0 //= gab; b0 //= gab; c0 *= gab; scale_z *= gab
        gac = gcd(abs(a0), abs(c0))
        if gac > 1:
            a0 //= gac; c0 //= gac; b0 *= gac; scale_y *= gac
        gbc = gcd(abs(b0), abs(c0))
        if gbc > 1:
            b0 //= gbc; c0 //= gbc; a0 *= gbc; scale_x *= gbc

    # Re-check squarefree after transfers
    a0, ra2 = sqfree(a0); ra *= ra2
    b0, rb2 = sqfree(b0); rb *= rb2
    c0, rc2 = sqfree(c0); rc *= rc2

    # Check local solubility via Hilbert symbols
    if hilbert_symbol(Q(-a0 * c0), Q(-b0 * c0), 0) != 1:
        return None
    bad = set([2]) | set(prime_divisors(a0)) | set(prime_divisors(b0)) | set(prime_divisors(c0))
    for p in bad:
        if hilbert_symbol(Q(-a0 * c0), Q(-b0 * c0), p) != 1:
            return None

    # Now a0, b0, c0 are squarefree, pairwise coprime, and locally soluble everywhere.
    # Quick trivial checks:
    if a0 + b0 == 0:
        sol = (1, 1, 0)
    elif a0 + c0 == 0:
        sol = (1, 0, 1)
    elif b0 + c0 == 0:
        sol = (0, 1, 1)
    elif a0 + b0 + c0 == 0:
        sol = (1, 1, 1)
    else:
        sol = _cremona_rusin_solve(a0, b0, c0)
        if sol is None:
            return None

    x0, y0, z0 = sol
    # Map back: a0*(ra*x/scale_x)^2 + ... => x = x0 * scale_x * rb * rc, etc.
    x = x0 * scale_x * rb * rc
    y = y0 * scale_y * ra * rc
    z = z0 * scale_z * ra * rb
    gg = gcd(gcd(abs(x), abs(y)), abs(z))
    x //= gg; y //= gg; z //= gg
    assert a * x * x + b * y * y + c * z * z == 0
    return (x, y, z)


def _crt_list(rems: List[Tuple[int, int]]) -> Tuple[int, int]:
    """CRT for list of (r, m) with pairwise coprime m."""
    R, M = 0, 1
    for r, m in rems:
        inv = pow(M, -1, m)
        k = ((r - R) * inv) % m
        R += M * k
        M *= m
    return R % M, M


def _sqrt_mod_squarefree(val: int, mod: int) -> int:
    """Square root of val mod squarefree positive integer mod."""
    if mod == 1:
        return 0
    fac = factorint_exact(mod)
    rems = []
    for p in fac:
        r = sqrt_mod_p(val % p, p)
        if r is None:
            raise ValueError(f"No sqrt of {val} mod {p}")
        rems.append((r, p))
    r, _ = _crt_list(rems)
    return r


def _cremona_rusin_solve(a: int, b: int, c: int) -> Optional[Tuple[int, int, int]]:
    """Solve squarefree pairwise-coprime a*x^2 + b*y^2 + c*z^2 = 0 by Cremona-Rusin lattice reduction."""
    # Permute so that a > 0, b > 0, c < 0 (or flip all signs)
    signs = [1 if v > 0 else -1 for v in (a, b, c)]
    if sum(signs) == -1:
        # two negatives, one positive -> flip all signs
        a, b, c = -a, -b, -c
    # Now two positives and one negative. Permute so c < 0, a > 0, b > 0.
    vals = [a, b, c]
    neg_idx = next(i for i, v in enumerate(vals) if v < 0)
    pos_idxs = [i for i in range(3) if i != neg_idx]
    perm = [pos_idxs[0], pos_idxs[1], neg_idx]
    A, B, C = vals[perm[0]], vals[perm[1]], vals[perm[2]]
    # Solve A*X^2 + B*Y^2 + C*Z^2 = 0 with A > 0, B > 0, C < 0, |C| = -C.
    # Find k_A, k_B, k_C such that:
    #   B*k_A^2 + C == 0 mod A   (so Y = k_A * Z mod A)
    #   C*k_B^2 + A == 0 mod B   (so Z = k_B * X mod B)
    #   A*k_C^2 + B == 0 mod |C| (so X = k_C * Y mod |C|)
    # Wait: even simpler! Solve in lattice L of (X, Y, Z) with A*X^2 + B*Y^2 + C*Z^2 == 0 mod ABC!
    # Specifically:
    #   mod A: B*Y^2 + C*Z^2 == 0 => Y == uA * Z mod A, where uA^2 == -C*B^-1 mod A
    #   mod B: A*X^2 + C*Z^2 == 0 => X == uB * Z mod B, where uB^2 == -C*A^-1 mod B
    #   mod |C|: A*X^2 + B*Y^2 == 0 => X == uC * Y mod |C|, where uC^2 == -B*A^-1 mod |C|
    absC = -C
    uA = _sqrt_mod_squarefree((-C * pow(B, -1, A)) % A, A) if A > 1 else 0
    uB = _sqrt_mod_squarefree((-C * pow(A, -1, B)) % B, B) if B > 1 else 0
    uC = _sqrt_mod_squarefree((-B * pow(A, -1, absC)) % absC, absC) if absC > 1 else 0

    # Lattice L = { (X, Y, Z) in Z^3 : Y == uA*Z mod A, X == uB*Z mod B, X == uC*Y mod |C| }
    # Basis of L:
    #   Z = 0, Y = A*m => X == 0 mod B, X == uC*A*m mod |C|
    #   For Y = 0, Z = 0: X = B*|C|
    #   For Z = 0, Y = A: X = CRT(0 mod B, uC*A mod |C|)
    #   For Z = 1, Y = uA: X = CRT(uB mod B, uC*uA mod |C|)
    x_y, _ = _crt_list([(0, B), ((uC * A) % absC, absC)])
    x_z, _ = _crt_list([(uB % B, B), ((uC * uA) % absC, absC)])
    basis = [
        [B * absC, 0, 0],
        [x_y, A, 0],
        [x_z, uA, 1],
    ]
    # Gram matrix for positive definite form A*X^2 + B*Y^2 + |C|*Z^2 on this lattice
    W = [A, B, absC]
    G = [
        [Q(sum(W[k] * basis[i][k] * basis[j][k] for k in range(3))) for j in range(3)]
        for i in range(3)
    ]
    T = lll_gram(G, delta=Q(99, 100))
    # Check reduced basis vectors and small combinations
    vecs = [
        [sum(T[i][j] * basis[j][k] for j in range(3)) for k in range(3)]
        for i in range(3)
    ]
    for v in vecs:
        if any(v) and A * v[0] * v[0] + B * v[1] * v[1] + C * v[2] * v[2] == 0:
            out = [0, 0, 0]
            for idx, p_i in enumerate(perm):
                out[p_i] = v[idx]
            return (out[0], out[1], out[2])
    for c0 in range(-5, 6):
        for c1 in range(-5, 6):
            for c2 in range(-5, 6):
                if c0 == 0 and c1 == 0 and c2 == 0:
                    continue
                v = [c0 * vecs[0][k] + c1 * vecs[1][k] + c2 * vecs[2][k] for k in range(3)]
                if A * v[0] * v[0] + B * v[1] * v[1] + C * v[2] * v[2] == 0:
                    out = [0, 0, 0]
                    for idx, p_i in enumerate(perm):
                        out[p_i] = v[idx]
                    return (out[0], out[1], out[2])
    return None


def _diagonalize_sym(G: MatQ) -> Tuple[List[Fraction], MatQ]:
    """Return (diag, P) such that P^T G P = diag(d_0, ..., d_{n-1})."""
    n = len(G)
    M = [[Q(G[i][j]) for j in range(n)] for i in range(n)]
    P = mat_eye(n)
    for k in range(n):
        # Ensure M[k][k] != 0
        if M[k][k] == 0:
            piv = None
            for i in range(k + 1, n):
                if M[i][i] != 0:
                    piv = i
                    break
            if piv is not None:
                # swap k and piv
                M[k], M[piv] = M[piv], M[k]
                for r in range(n):
                    M[r][k], M[r][piv] = M[r][piv], M[r][k]
                    P[r][k], P[r][piv] = P[r][piv], P[r][k]
            else:
                # find off-diagonal nonzero M[k][j]
                j = next((j for j in range(k + 1, n) if M[k][j] != 0), None)
                if j is None:
                    continue
                # col k += col j, row k += row j
                for r in range(n):
                    M[r][k] += M[r][j]
                    P[r][k] += P[r][j]
                for c in range(n):
                    M[k][c] += M[j][c]
        dk = M[k][k]
        for j in range(k + 1, n):
            if M[k][j] != 0:
                fac = M[k][j] / dk
                for r in range(n):
                    M[r][j] -= fac * M[r][k]
                    P[r][j] -= fac * P[r][k]
                for c in range(n):
                    M[j][c] -= fac * M[k][c]
    return [M[i][i] for i in range(n)], P


def _sqfree_and_root_q(q: Fraction) -> Tuple[int, Fraction]:
    """Decompose nonzero rational q = sf * r^2 with sf a squarefree integer and r > 0 rational."""
    q = Q(q)
    assert q != 0
    sign = -1 if q < 0 else 1
    fac_n = factorint_exact(abs(q.numerator))
    fac_d = factorint_exact(q.denominator)
    sf = sign
    r_num = 1
    r_den = 1
    for p, e in fac_n.items():
        r_num *= p ** (e // 2)
        if e & 1:
            sf *= p
    for p, e in fac_d.items():
        # 1 / p^e = p^{e%2} / p^{2 * ((e+1)//2)}
        r_den *= p ** ((e + 1) // 2)
        if e & 1:
            sf *= p
    r = Q(r_num, r_den)
    assert Q(sf) * r * r == q
    return sf, r


def _find_isotropic_vector(G: MatQ) -> List[Fraction]:
    """Find a nonzero rational vector v with v^T G v = 0 for a split/isotropic symmetric form G."""
    n = len(G)
    for i in range(n):
        if G[i][i] == 0:
            v = [Q(0)] * n
            v[i] = Q(1)
            return v
    try:
        import cypari2
        pari = cypari2.Pari()
        den = 1
        for row in G:
            for c in row:
                den = lcm(den, c.denominator)
        Gi = [[int(c * den) for c in row] for row in G]
        sol = pari.qfsolve(Gi)
        if sol.type() == "t_COL":
            v = [Q(int(x)) for x in sol]
            if any(v):
                v, _ = primitivize_vec(v)
                return v
    except Exception:
        pass

    diag, P = _diagonalize_sym(G)
    for i, d in enumerate(diag):
        if d == 0:
            return [P[r][i] for r in range(n)]

    # Reduce each diagonal entry d_i = sf_i * r_i^2
    sfs: List[int] = []
    rts: List[Fraction] = []
    for d in diag:
        sf, rt = _sqfree_and_root_q(d)
        sfs.append(sf)
        rts.append(rt)

    def lift_u(u_scaled: Sequence[Fraction]) -> List[Fraction]:
        u = [u_scaled[i] / rts[i] for i in range(n)]
        v = mat_vec(P, u)
        v, _ = primitivize_vec(v)
        assert sum(v[r] * G[r][c] * v[c] for r in range(n) for c in range(n)) == 0
        return v

    # Check pairwise: sf_i + sf_j == 0
    for i in range(n):
        for j in range(i + 1, n):
            if sfs[i] + sfs[j] == 0:
                u = [Q(0)] * n
                u[i] = Q(1)
                u[j] = Q(1)
                return lift_u(u)

    # Check any 3-variable subform
    from itertools import combinations
    for i, j, k in combinations(range(n), 3):
        sol = _solve_ternary_diag(sfs[i], sfs[j], sfs[k])
        if sol is not None:
            u = [Q(0)] * n
            u[i], u[j], u[k] = Q(sol[0]), Q(sol[1]), Q(sol[2])
            return lift_u(u)

    # For n >= 4: iterate over all 4-variable subforms with mixed signs that are locally isotropic
    def _is_4var_locally_isotropic(vals4: Sequence[int]) -> bool:
        if all(v > 0 for v in vals4) or all(v < 0 for v in vals4):
            return False
        d = vals4[0] * vals4[1] * vals4[2] * vals4[3]
        ps = set([2])
        for v in vals4:
            ps.update(prime_divisors(v))
        for p in ps:
            # Check if d is a square in Q_p
            qd = Q(d)
            vp_d = vp_q(qd, p)
            if vp_d & 1:
                continue
            if p == 2:
                if unit_mod(qd, 2, 8) != 1:
                    continue
            else:
                if pow(unit_mod(qd, p, p), (p - 1) // 2, p) != 1:
                    continue
            # d is a square in Q_p: isotropic iff Hasse invariant == (-1, -1)_p
            h = 1
            for a_i in range(4):
                for b_i in range(a_i + 1, 4):
                    h *= hilbert_symbol(Q(vals4[a_i]), Q(vals4[b_i]), p)
            if h != hilbert_symbol(Q(-1), Q(-1), p):
                return False
        return True

    sub4_list = [c for c in combinations(range(n), 4) if _is_4var_locally_isotropic([sfs[i] for i in c])]
    for bound in (5, 25, 100, 400):
        for comb in sub4_list:
            # Order so (i0, i1) have opposite signs if possible (so t = a0*x^2 + a1*y^2 hits both signs)
            pos_c = [i for i in comb if sfs[i] > 0]
            neg_c = [i for i in comb if sfs[i] < 0]
            i0, i1 = pos_c[0], neg_c[0]
            rem = [i for i in comb if i not in (i0, i1)]
            i2, i3 = rem[0], rem[1]
            a0, a1, a2, a3 = sfs[i0], sfs[i1], sfs[i2], sfs[i3]
            bad23 = set([2]) | set(prime_divisors(a2)) | set(prime_divisors(a3))
            for x in range(0, bound + 1):
                for y in range(0, bound + 1):
                    if x == 0 and y == 0:
                        continue
                    if x > 0 and y > 0 and gcd(x, y) != 1:
                        continue
                    t = a0 * x * x + a1 * y * y
                    if t == 0:
                        u = [Q(0)] * n
                        u[i0], u[i1] = Q(x), Q(y)
                        return lift_u(u)
                    if (a2 > 0 and a3 > 0 and t > 0) or (a2 < 0 and a3 < 0 and t < 0):
                        continue
                    # Fast filter: skip t if |t| has a hard-to-factor large composite cofactor.
                    # We only need ONE t that is prime or smooth*prime!
                    at = abs(t)
                    if at > 10**12:
                        try:
                            from sympy.ntheory import factorint as _sp_fi, isprime as _sp_ip
                            part = _sp_fi(at, limit=10**5)
                            if any(not _sp_ip(pf) for pf in part.keys()):
                                continue
                        except Exception:
                            pass
                    ok = True
                    for p in bad23:
                        if hilbert_symbol(Q(-a2 * t), Q(-a3 * t), p) != 1:
                            ok = False
                            break
                    if not ok:
                        continue
                    sol = _solve_ternary_diag(a2, a3, t)
                    if sol is not None:
                        z, w, r = sol
                        u = [Q(0)] * n
                        u[i0] = Q(x * r)
                        u[i1] = Q(y * r)
                        u[i2] = Q(z)
                        u[i3] = Q(w)
                        return lift_u(u)
    raise RuntimeError("Failed to find isotropic vector for quadratic form")


def _find_isotropic_diag_step(
    sfs: List[int],
    basis_vecs: List[List[Fraction]],
) -> Tuple[List[Fraction], List[int], List[List[Fraction]]]:
    """Given an n-dimensional orthogonal basis `basis_vecs` (each a 6-vector) with
    squarefree norms `sfs` (i.e. basis_vecs[i]^T G basis_vecs[j] = sfs[i] * delta_{ij}),
    find an isotropic vector v AND an explicit orthogonal basis of v^perp / <v>
    whose norms are ALREADY squarefree-factored (zero hard composite factoring!).
    """
    n = len(sfs)
    assert n >= 2

    def combine(coeffs: Dict[int, Fraction]) -> List[Fraction]:
        out = [Q(0)] * 6
        for idx, c in coeffs.items():
            if c:
                bv = basis_vecs[idx]
                for k in range(6):
                    out[k] += c * bv[k]
        return out

    def scale_sqfree_vec(vec: List[Fraction], norm_q: Fraction) -> Tuple[int, List[Fraction]]:
        sf, rt = _sqfree_and_root_q(norm_q)
        return sf, [c / rt for c in vec]

    # 1. Pairwise check: sf_i + sf_j == 0
    for i in range(n):
        for j in range(i + 1, n):
            if sfs[i] + sfs[j] == 0:
                v = combine({i: Q(1), j: Q(1)})
                v, _ = primitivize_vec(v)
                rem_sfs = [sfs[k] for k in range(n) if k not in (i, j)]
                rem_vecs = [basis_vecs[k] for k in range(n) if k not in (i, j)]
                return v, rem_sfs, rem_vecs

    # 2. 3-variable subform: sfs[i]*x^2 + sfs[j]*y^2 + sfs[k]*z^2 = 0
    from itertools import combinations
    for i, j, k in combinations(range(n), 3):
        sol = _solve_ternary_diag(sfs[i], sfs[j], sfs[k])
        if sol is not None:
            x, y, z = sol
            v = combine({i: Q(x), j: Q(y), k: Q(z)})
            v, _ = primitivize_vec(v)
            # Pick a nonzero pair (say x, y; if z==0 it would have been caught by pairwise)
            if x == 0:
                i, j, k = j, k, i
                x, y, z = y, z, x
            elif y == 0:
                j, k = k, j
                y, z = z, y
            # u_A = sfs[j]*y * e_i - sfs[i]*x * e_j has norm sfs[i]*sfs[j]*(sfs[i]*x^2 + sfs[j]*y^2) = -sfs[i]*sfs[j]*sfs[k]*z^2
            uA = combine({i: Q(sfs[j] * y), j: Q(-sfs[i] * x)})
            norm_A = Q(-sfs[i] * sfs[j] * sfs[k]) * Q(z * z)
            sfA, uA_s = scale_sqfree_vec(uA, norm_A)
            rem_sfs = [sfA] + [sfs[m] for m in range(n) if m not in (i, j, k)]
            rem_vecs = [uA_s] + [basis_vecs[m] for m in range(n) if m not in (i, j, k)]
            return v, rem_sfs, rem_vecs

    # 3. 4-variable subform with smooth-or-prime t = a0*x^2 + a1*y^2
    def _is_4var_locally_isotropic(vals4: Sequence[int]) -> bool:
        if all(val > 0 for val in vals4) or all(val < 0 for val in vals4):
            return False
        d = vals4[0] * vals4[1] * vals4[2] * vals4[3]
        ps = {2}
        for val in vals4:
            ps.update(prime_divisors(val))
        for p in ps:
            qd = Q(d)
            if vp_q(qd, p) & 1:
                continue
            if p == 2:
                if unit_mod(qd, 2, 8) != 1:
                    continue
            else:
                if pow(unit_mod(qd, p, p), (p - 1) // 2, p) != 1:
                    continue
            h = 1
            for a_i in range(4):
                for b_i in range(a_i + 1, 4):
                    h *= hilbert_symbol(Q(vals4[a_i]), Q(vals4[b_i]), p)
            if h != hilbert_symbol(Q(-1), Q(-1), p):
                return False
        return True

    def _find_4var_crt(a0: int, a1: int, a2: int, a3: int) -> Optional[Tuple[int, int, int, int, int]]:
        """Find (x, y, z, w, r) solving a0*(x*r)^2 + a1*(y*r)^2 + a2*z^2 + a3*w^2 = 0
        using projective CRT over all constraining primes in 2*a2*a3 + 2D LLL!
        Works in milliseconds even with 44+ bad primes.
        """
        bad23 = sorted({2} | set(prime_divisors(a2)) | set(prime_divisors(a3)))
        # For each prime p in bad23, find a projective direction (x_p, y_p) mod m_p
        # such that t_p = a0*x_p^2 + a1*y_p^2 satisfies hilbert(-a2*t_p, -a3*t_p, p) == 1.
        # Only constrain primes where (x, y) can actually fail the Hilbert symbol!
        congs: List[Tuple[int, int, int]] = []  # (A_p, B_p, m_p) for A_p*x + B_p*y == 0 mod m_p
        for p in bad23:
            # Quick test: does (1, 0), (0, 1), or (1, 1) already fail? Check if ALL directions pass.
            mp = 8 if p == 2 else p
            found_good = None
            all_pass = True
            # Sample small pairs (xp, yp)
            cands = [(1, 0), (0, 1)] + [(1, y) for y in range(1, min(mp, 40))] + [(x, 1) for x in range(2, min(mp, 20))]
            for xp, yp in cands:
                tp = a0 * xp * xp + a1 * yp * yp
                if tp == 0:
                    continue
                ok_p = (hilbert_symbol(Q(-a2 * tp), Q(-a3 * tp), p) == 1)
                if ok_p and found_good is None:
                    # Prefer tp coprime to p so mod-p lift is clean
                    if tp % p != 0:
                        found_good = (xp % mp, yp % mp)
                elif not ok_p:
                    all_pass = False
                if found_good is not None and not all_pass:
                    break
            if found_good is None:
                # Try wider search mod p (including tp divisible by p if needed)
                for xp in range(mp):
                    for yp in range(mp):
                        if gcd(gcd(xp, yp), p) != 1:
                            continue
                        tp = a0 * xp * xp + a1 * yp * yp
                        if tp != 0 and hilbert_symbol(Q(-a2 * tp), Q(-a3 * tp), p) == 1:
                            found_good = (xp, yp)
                            break
                    if found_good is not None:
                        break
            if found_good is None:
                return None
            if not all_pass:
                xp, yp = found_good
                # Linear relation yp*x - xp*y == 0 mod mp
                congs.append((yp % mp, (-xp) % mp, mp))

        # Combine congs via CRT into a 2D lattice L = {(x, y) : A*x + B*y == 0 mod M}
        # Basis of L: if we compute for each prime p a vector (xp, yp) mod mp, then
        # any (x, y) == u*(X0, Y0) mod M satisfies all congruences!
        if not congs:
            b1, b2 = [1, 0], [0, 1]
            M_mod = 1
        else:
            # Recover (xp, yp) = (-B_p, A_p) mod mp, CRT them to (X0, Y0) mod M
            rx = [((-B_p) % mp, mp) for A_p, B_p, mp in congs]
            ry = [(A_p % mp, mp) for A_p, B_p, mp in congs]
            X0, M_mod = _crt_list(rx)
            Y0, _ = _crt_list(ry)
            # Lattice spanned by (X0, Y0), (M_mod, 0), (0, M_mod) -> 2D basis:
            # Actually L = { u*(X0, Y0) + (M*k, M*l) }!
            # Compute Hermite/2D basis of {(X0, Y0), (M, 0), (0, M)}:
            g_x = gcd(X0, M_mod)
            # Standard 2D reduction using xgcd
            def _egcd(u: int, v: int) -> Tuple[int, int, int]:
                o_r, r = u, v
                o_s, s = 1, 0
                o_t, t = 0, 1
                while r:
                    q = o_r // r
                    o_r, r = r, o_r - q * r
                    o_s, s = s, o_s - q * s
                    o_t, t = t, o_t - q * t
                return o_r, o_s, o_t

            g_xm, s1, _ = _egcd(X0, M_mod)
            # v1 = (g_xm, (s1 * Y0) % M_mod), v2 = (0, gcd((M_mod // g_xm) * Y0, M_mod))
            y1 = (s1 * Y0) % M_mod
            y2 = gcd((M_mod // g_xm) * Y0, M_mod)
            b1 = [g_xm, y1]
            b2 = [0, y2]
            # 2D LLL with weights (|a0|, |a1|)
            W0, W1 = abs(a0), abs(a1)
            G2 = [
                [Q(W0 * b1[0] * b1[0] + W1 * b1[1] * b1[1]), Q(W0 * b1[0] * b2[0] + W1 * b1[1] * b2[1])],
                [Q(W0 * b1[0] * b2[0] + W1 * b1[1] * b2[1]), Q(W0 * b2[0] * b2[0] + W1 * b2[1] * b2[1])],
            ]
            T2 = lll_gram(G2, delta=Q(99, 100))
            nb1 = [T2[0][0] * b1[0] + T2[0][1] * b2[0], T2[0][0] * b1[1] + T2[0][1] * b2[1]]
            nb2 = [T2[1][0] * b1[0] + T2[1][1] * b2[0], T2[1][0] * b1[1] + T2[1][1] * b2[1]]
            b1, b2 = nb1, nb2

        # Fast pure-Python trial division (primes up to 5000) + gmpy2 primality check
        _sieve = bytearray(b"\x01") * 5001
        _sieve[0] = _sieve[1] = 0
        for _p in range(2, 72):
            if _sieve[_p]:
                _sieve[_p * _p : 5001 : _p] = b"\x00" * ((5000 - _p * _p) // _p + 1)
        _small_ps = [i for i in range(2, 5001) if _sieve[i]]
        try:
            import gmpy2 as _gmpy2
            _fast_isprime = lambda n: bool(_gmpy2.is_prime(n))
        except ImportError:
            _fast_isprime = is_prime

        def _is_easy_to_factor(n: int) -> bool:
            if n <= 10**12:
                return True
            for sp in _small_ps:
                while n % sp == 0:
                    n //= sp
            return n <= 10**12 or _fast_isprime(n)

        for lim_c in (12, 40, 120, 350):
            for c1 in range(-lim_c, lim_c + 1):
                for c2 in range(0, lim_c + 1):
                    if c1 == 0 and c2 == 0:
                        continue
                    if c1 != 0 and c2 != 0 and gcd(abs(c1), c2) != 1:
                        continue
                    x = c1 * b1[0] + c2 * b2[0]
                    y = c1 * b1[1] + c2 * b2[1]
                    if x == 0 and y == 0:
                        continue
                    t = a0 * x * x + a1 * y * y
                    if t == 0:
                        return (x, y, 0, 0, 1)
                    if (a2 > 0 and a3 > 0 and t > 0) or (a2 < 0 and a3 < 0 and t < 0):
                        continue
                    if not all(hilbert_symbol(Q(-a2 * t), Q(-a3 * t), p) == 1 for p in bad23):
                        continue
                    if not _is_easy_to_factor(abs(t)):
                        continue
                    sol = _solve_ternary_diag(a2, a3, t)
                    if sol is not None:
                        z, w, r = sol
                        return (x, y, z, w, r)
        return None

    sub4_list = [c for c in combinations(range(n), 4) if _is_4var_locally_isotropic([sfs[i] for i in c])]
    for comb in sub4_list:
        pos_c = [i for i in comb if sfs[i] > 0]
        neg_c = [i for i in comb if sfs[i] < 0]
        pairings = [(p_i, n_i) for p_i in pos_c for n_i in neg_c]
        for i0, i1 in pairings:
            rem = [i for i in comb if i not in (i0, i1)]
            i2, i3 = rem[0], rem[1]
            a0, a1, a2, a3 = sfs[i0], sfs[i1], sfs[i2], sfs[i3]
            res4 = _find_4var_crt(a0, a1, a2, a3)
            if res4 is not None:
                x, y, z, w, r = res4
                t = a0 * x * x + a1 * y * y
                if t == 0:
                    v = combine({i0: Q(x), i1: Q(y)})
                    v, _ = primitivize_vec(v)
                    rem_sfs = [sfs[m] for m in range(n) if m not in (i0, i1)]
                    rem_vecs = [basis_vecs[m] for m in range(n) if m not in (i0, i1)]
                    return v, rem_sfs, rem_vecs
                v = combine({i0: Q(x * r), i1: Q(y * r), i2: Q(z), i3: Q(w)})
                v, _ = primitivize_vec(v)
                uA = combine({i0: Q(a1 * y), i1: Q(-a0 * x)})
                sfA, uA_s = scale_sqfree_vec(uA, Q(a0 * a1 * t))
                uB = combine({i2: Q(a3 * w), i3: Q(-a2 * z)})
                sfB, uB_s = scale_sqfree_vec(uB, Q(-a2 * a3 * t) * Q(r * r))
                rem_sfs = [sfA, sfB] + [sfs[m] for m in range(n) if m not in comb]
                rem_vecs = [uA_s, uB_s] + [basis_vecs[m] for m in range(n) if m not in comb]
                return v, rem_sfs, rem_vecs

    raise RuntimeError("Failed to find isotropic vector in factored diagonal step")


def isotropic_subspace_3(G: MatQ) -> MatQ:
    """Return a 3 x 6 rational matrix whose rows span a 3D maximal isotropic subspace of G."""
    assert len(G) == 6 and len(G[0]) == 6
    # Fast path when G is already diagonal (e.g. Lagrange basis): keeps all norms completely factored!
    if all(G[i][j] == 0 for i in range(6) for j in range(6) if i != j):
        sfs: List[int] = []
        bvecs: List[List[Fraction]] = []
        for i in range(6):
            sf, rt = _sqfree_and_root_q(G[i][i])
            sfs.append(sf)
            v = [Q(0)] * 6
            v[i] = Q(1) / rt
            bvecs.append(v)
        iso_rows: List[List[Fraction]] = []
        for _ in range(3):
            v, sfs, bvecs = _find_isotropic_diag_step(sfs, bvecs)
            iso_rows.append(v)
        check = mat_mul(mat_mul(iso_rows, G), mat_transpose(iso_rows))
        assert all(check[i][j] == 0 for i in range(3) for j in range(3)), "Isotropic subspace check failed"
        return iso_rows

    iso_rows = []
    cur_basis = mat_eye(6)
    for step in range(3):
        BT = mat_transpose(cur_basis)
        G_sub = mat_mul(mat_mul(BT, G), cur_basis)
        u = _find_isotropic_vector(G_sub)
        v = mat_vec(cur_basis, u)
        v, _ = primitivize_vec(v)
        assert sum(v[r] * G[r][c] * v[c] for r in range(6) for c in range(6)) == 0
        iso_rows.append(v)
        if step == 2:
            break
        perp_eqs = [mat_vec(G, row) for row in iso_rows]
        perp_basis = mat_right_kernel(perp_eqs)
        quot_vecs: List[List[Fraction]] = []
        aug_rows = [list(r) for r in iso_rows]
        for cand in perp_basis:
            if mat_rank(aug_rows + [cand]) > len(aug_rows):
                aug_rows.append(cand)
                quot_vecs.append(cand)
                if len(quot_vecs) == 6 - 2 * (step + 1):
                    break
        cur_basis = mat_transpose(quot_vecs)
    check = mat_mul(mat_mul(iso_rows, G), mat_transpose(iso_rows))
    assert all(check[i][j] == 0 for i in range(3) for j in range(3)), "Isotropic subspace check failed"
    return iso_rows
