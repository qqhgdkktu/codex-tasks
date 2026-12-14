#!/usr/bin/env python3
"""Standard-library-only verifier for ctpairing/1 certificates.

Zero third-party imports (only Python standard library).
Exit codes:
  0: certificate verified and stated conclusion follows
  2: certificate verified, pairing is zero (NO_INFORMATION)
  3: refused input (unsupported schema, missing witness, margin < 32)
  4: certificate failed (tampered data, failed polynomial identity, support mismatch, etc.)
"""

from __future__ import annotations

import hashlib
import json
import sys
from datetime import datetime, timezone

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)
from fractions import Fraction as Q
from math import gcd, isqrt, prod
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

INF = 10**9


class VerifyError(Exception):
    def __init__(self, message: str, code: int = 4) -> None:
        super().__init__(message)
        self.code = code


# ---------------------------------------------------------------------------
# Stdlib-only exact arithmetic helpers
# ---------------------------------------------------------------------------

def _check_no_floats(obj: Any, path: str = "$") -> None:
    if isinstance(obj, float):
        raise VerifyError(f"Float found in certificate at {path}: {obj!r}", 4)
    if isinstance(obj, dict):
        for k, v in obj.items():
            _check_no_floats(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _check_no_floats(v, f"{path}[{i}]")


def _val(q: Q, p: int) -> int:
    q = Q(q)
    if q == 0:
        return INF
    a, b = abs(q.numerator), q.denominator
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    while b % p == 0:
        b //= p
        v -= 1
    return v


def _unit(q: Q, p: int, mod: int) -> int:
    q = Q(q)
    v = _val(q, p)
    if v >= 0:
        q = q / Q(p ** v)
    else:
        q = q * Q(p ** (-v))
    return (q.numerator % mod) * pow(q.denominator, -1, mod) % mod


def _hilbert(a: Q, b: Q, p: int) -> int:
    a, b = Q(a), Q(b)
    if a == 0 or b == 0:
        raise VerifyError("Zero argument in Hilbert symbol", 4)
    if p == 0:
        return -1 if (a < 0 and b < 0) else 1
    av, bv = _val(a, p), _val(b, p)
    if p == 2:
        u, v = _unit(a, 2, 8), _unit(b, 2, 8)
        exp = ((u - 1) // 2) * ((v - 1) // 2) + av * ((v * v - 1) // 8) + bv * ((u * u - 1) // 8)
        return -1 if (exp & 1) else 1
    u, v = _unit(a, p, p), _unit(b, p, p)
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


def _sqclass(q: Q, p: int) -> Tuple[int, ...]:
    q = Q(q)
    if q == 0:
        raise VerifyError("Zero in sqclass", 4)
    if p == 0:
        return (1 if q < 0 else 0,)
    a, b = abs(q.numerator), q.denominator
    va = 0
    while a % p == 0:
        a //= p
        va += 1
    vb = 0
    while b % p == 0:
        b //= p
        vb += 1
    v = (va - vb) & 1
    u = (a * b) * (-1 if q < 0 else 1)
    if p == 2:
        u %= 8
        return (v, 1 if u in (3, 7) else 0, 1 if u in (3, 5) else 0)
    return (v, 0 if pow(u % p, (p - 1) // 2, p) == 1 else 1)


def _tobits(t: Sequence[int]) -> int:
    r = 0
    for i, b in enumerate(t):
        if b:
            r |= 1 << i
    return r


def _is_square_q(q: Q) -> Optional[Q]:
    q = Q(q)
    if q < 0:
        return None
    rn = isqrt(q.numerator)
    rd = isqrt(q.denominator)
    if rn * rn == q.numerator and rd * rd == q.denominator:
        return Q(rn, rd)
    return None


def _supported(n: int, primes: Sequence[int]) -> bool:
    n = abs(int(n))
    if n == 0:
        return False
    for p in primes:
        while n % p == 0:
            n //= p
    return n == 1


def _poly(terms: Sequence[Sequence[Any]]) -> Dict[Tuple[int, int, int, int], Q]:
    out: Dict[Tuple[int, int, int, int], Q] = {}
    for ex, c in terms:
        q = Q(str(c))
        if q:
            k = (int(ex[0]), int(ex[1]), int(ex[2]), int(ex[3]))
            out[k] = out.get(k, Q(0)) + q
    return {k: v for k, v in out.items() if v}


def _padd(a: Dict[Tuple[int, int, int, int], Q], b: Dict[Tuple[int, int, int, int], Q]) -> Dict[Tuple[int, int, int, int], Q]:
    d = dict(a)
    for k, v in b.items():
        nv = d.get(k, Q(0)) + v
        if nv:
            d[k] = nv
        elif k in d:
            del d[k]
    return d


def _pscale(a: Dict[Tuple[int, int, int, int], Q], s: Q) -> Dict[Tuple[int, int, int, int], Q]:
    if not s:
        return {}
    return {k: v * s for k, v in a.items()}


def _pmul(a: Dict[Tuple[int, int, int, int], Q], b: Dict[Tuple[int, int, int, int], Q]) -> Dict[Tuple[int, int, int, int], Q]:
    d: Dict[Tuple[int, int, int, int], Q] = {}
    for ex, v in a.items():
        for ey, w in b.items():
            ez = (ex[0] + ey[0], ex[1] + ey[1], ex[2] + ey[2], ex[3] + ey[3])
            d[ez] = d.get(ez, Q(0)) + v * w
    return {k: v for k, v in d.items() if v}


def _peval(terms: Sequence[Sequence[Any]], z: Sequence[Q]) -> Q:
    s = Q(0)
    for ex, c in terms:
        s += Q(str(c)) * prod(x ** int(e) for x, e in zip(z, ex))
    return s


def _pdiff(terms: Sequence[Sequence[Any]], j: int) -> List[Tuple[List[int], Q]]:
    out = []
    for ex, c in terms:
        ej = int(ex[j])
        if ej:
            ee = [int(e) for e in ex]
            ee[j] -= 1
            out.append((ee, Q(str(c)) * ej))
    return out


def _count_jacobian_fp(W: Sequence[int], p: int) -> Tuple[int, int, int]:
    wmod = [w % p for w in W]
    if len(set(wmod)) != 5:
        raise VerifyError(f"Prime {p} is not a good prime for quintic model", 4)
    half = (p - 1) // 2
    chi = [0] * p
    for x in range(1, p):
        chi[(x * x) % p] = 1
    for x in range(1, p):
        if chi[x] == 0:
            chi[x] = -1
    w0, w1, w2, w3, w4 = wmod
    n1 = 1
    for x in range(p):
        v = ((x - w0) * (x - w1) % p) * ((x - w2) * (x - w3) % p) % p * (x - w4) % p
        n1 += 1 + chi[v]
    d = next(a for a in range(2, p) if chi[a] == -1)
    n2 = 1
    for x in range(p):
        v = ((x - w0) * (x - w1) % p) * ((x - w2) * (x - w3) % p) % p * (x - w4) % p
        n2 += 1 if v == 0 else 2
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
            extra += 1 + chi[norm_val]
    n2 += 2 * extra
    return n1, n2, (n1 * n1 + n2) // 2 - p


def _f2_rank_mult(M: Sequence[Sequence[int]]) -> int:
    piv: Dict[int, int] = {}
    for row_vals in M:
        r = 0
        for j, v in enumerate(row_vals):
            if v == -1:
                r |= 1 << j
        for pc in sorted(piv.keys(), reverse=True):
            if (r >> pc) & 1:
                r ^= piv[pc]
        if r:
            piv[r.bit_length() - 1] = r
    return len(piv)


def _f2_reduce(basis: Dict[int, int], v: int) -> int:
    """Reduce v modulo the span of an F_2 pivot basis."""
    x = v
    for pc in sorted(basis.keys(), reverse=True):
        if (x >> pc) & 1:
            x ^= basis[pc]
    return x


def _f2_add_to_span(basis: Dict[int, int], v: int) -> bool:
    """Add v to an F_2 pivot basis; return True iff v was independent."""
    x = _f2_reduce(basis, v)
    if not x:
        return False
    c = x.bit_length() - 1
    for k in list(basis.keys()):
        if (basis[k] >> c) & 1:
            basis[k] ^= x
    basis[c] = x
    return True


def _f2_kernel_basis(rows: Sequence[int], nvars: int) -> List[int]:
    """Return an F_2 basis of {x in F_2^nvars : row . x = 0 for all row in rows}."""
    piv: Dict[int, int] = {}
    for r in rows:
        x = r
        for pc in sorted(piv.keys(), reverse=True):
            if (x >> pc) & 1:
                x ^= piv[pc]
        if x:
            c = x.bit_length() - 1
            for k in list(piv.keys()):
                if (piv[k] >> c) & 1:
                    piv[k] ^= x
            piv[c] = x
    piv_cols = set(piv.keys())
    free_cols = [c for c in range(nvars) if c not in piv_cols]
    basis: List[int] = []
    for fc in free_cols:
        v = 1 << fc
        for pc, prow in piv.items():
            if (prow >> fc) & 1:
                v |= 1 << pc
        basis.append(v)
    return basis


def _global_bits(coords4: Sequence[Q], support: Sequence[int]) -> int:
    """Encode four rational squareclasses supported in {-1} U support as a bitmask."""
    gens = [-1] + list(support)
    ng = len(gens)
    out = 0
    for i in range(4):
        q = Q(coords4[i])
        if q == 0:
            raise ValueError("Zero coordinate in Selmer class")
        base = i * ng
        if q < 0:
            out |= 1 << base
        n = abs(q.numerator) * q.denominator
        for j, p in enumerate(support):
            e = 0
            while n % p == 0:
                n //= p
                e ^= 1
            if e:
                out |= 1 << (base + 1 + j)
        if n != 1 and _is_square_q(Q(n)) is None:
            raise ValueError(f"Coordinate {q} not supported in S={list(support)} (leftover {n})")
    return out


def _upoly_mul(a: List[Q], b: List[Q]) -> List[Q]:
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def _parse_decimal_to_q(s: str) -> Q:
    """Parse a decimal or scientific-notation string into an exact Fraction (no float)."""
    s = s.strip()
    if "/" in s:
        return Q(s)
    return Q(s)


def verify_certificate(cert_path: Path, verbose: bool = True) -> Tuple[int, Dict[str, Any]]:
    """Verify a ctpairing/1 certificate and its companion data file using stdlib only.
    Returns (exit_code, report_dict).
    """
    checks = 0
    failures = 0
    log: List[str] = []

    def say(msg: str) -> None:
        log.append(msg)
        if verbose:
            print(msg, flush=True)

    def check(cond: bool, msg: str, code: int = 4) -> None:
        nonlocal checks, failures
        checks += 1
        if not cond:
            failures += 1
            say(f"FAIL: {msg}")
            raise VerifyError(msg, code)

    try:
        cert_path = Path(cert_path)
        cert = json.loads(cert_path.read_text(encoding="utf-8"))
        _check_no_floats(cert, "cert")
        check(cert.get("schema") == "ctpairing/1", "schema must be ctpairing/1", 3)
        check(cert.get("environment", {}).get("magma_used") is False, "magma_used must be false", 4)

        # Load companion file and verify SHA-256 first
        comp_name = cert["certificate"]["companion_file"]
        comp_path = cert_path.parent / comp_name
        check(comp_path.exists(), f"companion file missing: {comp_path}", 4)
        comp_bytes = comp_path.read_bytes()
        actual_sha = hashlib.sha256(comp_bytes).hexdigest()
        check(actual_sha == cert["certificate"]["companion_sha256"], "companion SHA-256 mismatch", 4)
        comp = json.loads(comp_bytes.decode("utf-8"))
        _check_no_floats(comp, "cert_data")
        say(f"CHECK companion SHA-256 PASS ({actual_sha[:16]}...)")

        # 2. Rebuild and verify curve models from roots_e / sextuple
        c_obj = cert["curve"]
        ee = [Q(r) for r in c_obj["roots_e"]]
        check(len(ee) == 6 and len(set(ee)) == 6, "6 distinct rational roots required", 3)
        if c_obj.get("sextuple") is not None:
            X = [Q(x) for x in c_obj["sextuple"]]
            check(len(X) == 6 and len(set(X)) == 6 and all(x != 0 for x in X), "invalid sextuple", 3)
            for i in range(6):
                check(ee[i] == -Q(1) / X[i], f"root e_{i} != -1/x_{i}", 4)
            lead_raw = prod(X)
        else:
            lead_raw = Q(c_obj["sextic_lead_raw"])
        check(lead_raw == Q(c_obj["sextic_lead_raw"]), "sextic_lead_raw mismatch", 4)

        W = [int(w) for w in c_obj["quintic_roots"]]
        a_sc = Q(c_obj["quintic_scale"])
        b_off = Q(c_obj["quintic_offset"])
        s2 = Q(c_obj["curve_scale"])
        check(_is_square_q(s2) is not None and s2 > 0, "curve_scale is not a positive rational square", 4)
        for i in range(5):
            check(b_off + a_sc / (ee[i] - ee[5]) == Q(W[i]), f"root mapping failed at i={i}", 4)
        # Verify (e - e6)^6 * F(b + a/(e - e6)) == s2 * f_raw(e)
        lhs = [-ee[5], Q(1)]
        for wi in W:
            lhs = _upoly_mul(lhs, [a_sc - (b_off - Q(wi)) * ee[5], b_off - Q(wi)])
        f_raw = [lead_raw]
        for ei in ee:
            f_raw = _upoly_mul(f_raw, [-ei, Q(1)])
        for k in range(7):
            check(lhs[k] == s2 * f_raw[k], f"quintic transform identity failed at deg {k}", 4)

        # Verify the 15 pair conditions 1 + x_i*x_j is a rational square.
        if c_obj.get("sextuple") is not None:
            xs = [Q(x) for x in c_obj["sextuple"]]
            check(len(xs) == 6, "sextuple must have six entries", 4)
            pair_count = 0
            for i in range(6):
                for j in range(i + 1, 6):
                    check(_is_square_q(1 + xs[i] * xs[j]) is not None,
                          f"sextuple pair ({i},{j}) is not a rational square", 4)
                    pair_count += 1
            check(pair_count == int(c_obj["pair_squares"]), "pair_squares mismatch", 4)
            check(bool(c_obj["is_diophantine_sextuple"]) == (pair_count == 15),
                  "is_diophantine_sextuple mismatch", 4)

        # Verify integral sextic Y^2 = scale_y^2 * f_raw(e)
        sy = Q(c_obj["sextic_y_scale"])
        f_int = [Q(x) for x in c_obj["integral_sextic"]]
        for k in range(7):
            check(f_int[k].denominator == 1 and f_int[k] == sy * sy * f_raw[k], f"integral sextic mismatch at deg {k}", 4)
        say("CHECK curve models and birational identities PASS")

        # 3. Torsion basis, Weil matrix, and good-prime torsion order
        t_obj = cert["torsion"]
        check(t_obj["all_16_checked"] is True, "all_16_checked must be true", 4)
        expected_weil = [[1 if i == j else -1 for j in range(4)] for i in range(4)]
        check(t_obj["weil_matrix"] == expected_weil, "Weil matrix mismatch", 4)
        g_orders = t_obj["good_prime_orders"]
        check(len(g_orders) >= 2, "at least 2 good-prime Jacobian orders required", 3)
        proved_16 = False
        g_acc = 0
        recomputed_orders = []
        for rec in g_orders:
            p = int(rec["p"])
            n1, n2, nj = _count_jacobian_fp(W, p)
            check(n1 == int(rec["C_Fp"]) and n2 == int(rec["C_Fp2"]) and nj == int(rec["J_Fp"]),
                  f"good-prime Jacobian order mismatch at p={p}", 4)
            recomputed_orders.append((p, nj))
            g_acc = gcd(g_acc, nj)
        for i in range(len(recomputed_orders)):
            pi, ni = recomputed_orders[i]
            for j in range(i + 1, len(recomputed_orders)):
                pj, nj = recomputed_orders[j]
                if gcd(ni, nj) == 16 and (nj % pi != 0) and (ni % pj != 0):
                    proved_16 = True
        if t_obj["torsion_order"] == 16:
            check(proved_16, "certificate claims torsion_order=16 without valid two-prime proof", 4)
        say(f"CHECK torsion basis, Weil matrix, and good-prime orders PASS (proved_16={proved_16})")

        # 4. Selmer witnesses and basis conversion
        s_obj = cert["selmer"]
        check(s_obj["complete"] is True, "Selmer descent not complete", 3)
        S_sel = [int(p) for p in s_obj["support"]]
        # Group witnesses by place and check each witness image matches W
        wits_by_place: Dict[int, Dict[int, int]] = {}
        for wit in s_obj["local_witnesses"]:
            pl = int(wit["place"])
            wv = Q(wit["w"])
            # Recompute x-T image of wv
            img = [
                Q(prod(W[k] - W[j] for j in range(5) if j != k)) if wv == Q(W[k]) else wv - Q(W[k])
                for k in range(4)
            ]
            # Check point lies on curve locally if not torsion
            if wit["kind"] != "torsion":
                fv = prod(wv - Q(wi) for wi in W)
                check(fv != 0 and not any(_sqclass(fv, pl)), f"witness w={wv} not locally on curve at place={pl}", 4)
            vec = _tobits(tuple(b for q in img for b in _sqclass(q, pl)))
            check(vec == int(wit["vector"]), f"witness vector mismatch at place={pl}, w={wv}", 4)
            b = wits_by_place.setdefault(pl, {})
            x = vec
            for piv in sorted(b, reverse=True):
                if (x >> piv) & 1:
                    x ^= b[piv]
            if x:
                b[x.bit_length() - 1] = x

        # Check every place achieved target dim and every basis element lies in every local image
        for pl in [0] + S_sel:
            td = 2 if pl == 0 else (6 if pl == 2 else 4)
            check(len(wits_by_place.get(pl, {})) == td, f"local image incomplete at place={pl}", 3)

        basis_chars_by_label: Dict[str, List[Q]] = {}
        basis_global_bits: List[Tuple[str, int]] = []
        for item in s_obj["basis"]:
            lbl = item["label"]
            coords = [Q(c) for c in item["coords"]]
            check(len(coords) >= 4, f"basis element {lbl} missing coords", 4)
            # Check product of 5 coords is a square
            if len(coords) >= 5:
                check(_is_square_q(prod(coords[:5])) is not None, f"product-square condition failed for {lbl}", 4)
            # Check local membership at every place
            for pl in [0] + S_sel:
                vec = _tobits(tuple(b for q in coords[:4] for b in _sqclass(q, pl)))
                b = wits_by_place[pl]
                x = vec
                for piv in sorted(b, reverse=True):
                    if (x >> piv) & 1:
                        x ^= b[piv]
                check(x == 0, f"Selmer basis element {lbl} fails local condition at place={pl}", 4)
            # 5. Check basis conversion b_i == prod_{j != i} a_j (mod Q*^2)
            chars = [Q(c) for c in item["characters"]]
            check(len(chars) == 4, f"missing characters for {lbl}", 4)
            for i in range(4):
                expected_bi = prod(coords[j] for j in range(4) if j != i)
                check(_is_square_q(chars[i] / expected_bi) is not None,
                      f"basis conversion mismatch for {lbl} index {i}", 4)
            basis_chars_by_label[lbl] = chars
            basis_global_bits.append((lbl, _global_bits(coords[:4], S_sel)))

        # Recompute the global 2-Selmer dimension from the local images, rather than
        # trusting selmer.dim.  The row space is the same one built by descent.py:
        # four squareclass coordinates per generator in {-1} U support.
        dim_sel = int(s_obj["dim"])
        gens = [-1] + S_sel
        nvars = 4 * len(gens)
        rows: List[int] = []
        for pl in [0] + S_sel:
            b = wits_by_place[pl]
            nb = len(_sqclass(Q(1), pl))
            cols = []
            for i in range(4):
                for g in gens:
                    vals = [Q(1)] * 4
                    vals[i] = Q(g)
                    vec = _tobits(tuple(x for q in vals for x in _sqclass(q, pl)))
                    cols.append(_f2_reduce(b, vec))
            for bit in range(4 * nb):
                row = 0
                for j, c in enumerate(cols):
                    if (c >> bit) & 1:
                        row |= 1 << j
                if row:
                    rows.append(row)
        ker = _f2_kernel_basis(rows, nvars)
        check(len(ker) == dim_sel,
              f"global Selmer dimension recomputed as {len(ker)}, certificate says {dim_sel}", 4)
        ker_span: Dict[int, int] = {}
        for v in ker:
            _f2_add_to_span(ker_span, v)
        for lbl, bits in basis_global_bits:
            check(_f2_reduce(ker_span, bits) == 0,
                  f"basis element {lbl} is not in the recomputed global Selmer kernel", 4)
        span: Dict[int, int] = {}
        rank = 0
        for _, bits in basis_global_bits:
            if _f2_add_to_span(span, bits):
                rank += 1
        check(rank == dim_sel,
              f"Selmer basis rank {rank} does not equal dimension {dim_sel}", 4)
        say(f"CHECK global 2-Selmer dimension {dim_sel} (recomputed) PASS")
        say(f"CHECK Selmer witnesses ({len(s_obj['local_witnesses'])}) and basis conversions PASS")

        # 6, 7, 8, 10. Verify every left block in companion file:
        #   - 16 exact polynomial norm identities E^2 - v^T N v = k*q^2 + t*F_K
        #   - Independent support derivation S' (reject proper subset!)
        #   - Finite Hensel neighborhoods, margins >= 32, Hilbert symbols, sheet agreement
        #   - Real interval balls (no ball contains zero), sheet/variant agreement
        #   - Reconstruct full matrix entries
        left_blocks = comp.get("left_blocks", [])
        f6_int = int(f_int[6].numerator)
        # Compute exact sextic discriminant
        disc_f_q = Q(f6_int) ** 10
        for i in range(6):
            for j in range(i + 1, 6):
                disc_f_q *= (ee[i] - ee[j]) ** 2
        check(disc_f_q.denominator == 1, "sextic discriminant not integral", 4)
        disc_f_int = abs(int(disc_f_q.numerator))
        disc_F_int = 1
        for i in range(5):
            for j in range(i + 1, 5):
                disc_F_int *= (W[i] - W[j]) ** 2

        full_labels = cert["pairing"]["full_basis"]
        n_basis = len(full_labels)
        recomputed_M = [[1 for _ in range(n_basis)] for _ in range(n_basis)]
        min_margin_seen = INF

        for blk in left_blocks:
            S_blk = [int(p) for p in blk["support"]]
            check(len(S_blk) == len(set(S_blk)) and S_blk == sorted(S_blk), "support must be sorted unique primes", 4)

            # Independent support completeness check (FR-7 / A2):
            # Every prime dividing 2*f6*disc(f)*disc(F), fk_scale, H/lam denominators, N denominators,
            # norm scalars k (num & den), Kummer multiple t (den), aux lambdas, and characters MUST be in S_blk!
            check(_supported(2 * abs(f6_int), S_blk), "2*f6 has prime factor omitted from support S'", 4)
            check(_supported(disc_f_int, S_blk), "disc(f) has prime factor omitted from support S'", 4)
            check(_supported(disc_F_int, S_blk), "disc(F) has prime factor omitted from support S'", 4)
            fk_sc = Q(blk["kummer_fk_scale"])
            check(_supported(fk_sc.numerator, S_blk) and _supported(fk_sc.denominator, S_blk),
                  "kummer_fk_scale has prime outside S'", 4)
            eps_lam = Q(blk["epsilon_model"]["lambda"])
            check(_supported(eps_lam.numerator, S_blk) and _supported(eps_lam.denominator, S_blk),
                  "epsilon model lambda has prime outside S'", 4)
            for aux in blk.get("aux_models", []):
                for key in ("torsion_lambda", "sum_lambda"):
                    al = Q(aux[key])
                    check(_supported(al.numerator, S_blk) and _supported(al.denominator, S_blk),
                          f"auxiliary {key} has prime outside S'", 4)
            for lbl_t, ch_list in basis_chars_by_label.items():
                for ch in ch_list:
                    check(_supported(ch.numerator, S_blk) and _supported(ch.denominator, S_blk),
                          f"character of {lbl_t} has prime outside S'", 4)

            FK = _poly(blk["kummer_terms"])
            check(bool(FK) and all(v.denominator == 1 for v in FK.values()), "F_K must be integral", 4)
            fk_content = 0
            for v in FK.values():
                fk_content = gcd(fk_content, abs(v.numerator))
            check(fk_content == 1, "F_K must be primitive", 4)

            N_polys = [_poly(t) for t in blk["odd_product_terms"]]
            check(len(N_polys) == 36, "expected 36 odd_product_terms", 4)
            for npoly in N_polys:
                for v in npoly.values():
                    check(_supported(v.denominator, S_blk), "odd product denominator outside S'", 4)

            # 6. Check all 16 exact polynomial norm identities
            funcs = blk["functions"]
            check(len(funcs) == 16, f"expected 16 functions, got {len(funcs)}", 4)
            fn_grid: List[List[Dict[str, Any]]] = [[{} for _ in range(4)] for _ in range(4)]
            for fn in funcs:
                ti = int(fn["torsion_index"])
                hi = int(fn["hyperplane"])
                fn_grid[ti][hi] = fn
                E = _poly(fn["even_terms"])
                v = [Q(c) for c in fn["odd_coefficients"]]
                q = _poly(fn["primitive_norm_quadratic_terms"])
                k = Q(fn["norm_scalar"])
                t_mul = Q(fn["kummer_multiple"])
                check(bool(q) and all(sum(ex) == 2 for ex in q), f"q not quadratic at ({ti},{hi})", 4)
                q_cont = 0
                for co in q.values():
                    check(co.denominator == 1, f"q not integral at ({ti},{hi})", 4)
                    q_cont = gcd(q_cont, abs(co.numerator))
                check(q_cont == 1, f"q not primitive at ({ti},{hi})", 4)
                check(_supported(k.numerator, S_blk) and _supported(k.denominator, S_blk),
                      f"norm scalar k outside S' at ({ti},{hi})", 4)
                check(_supported(t_mul.denominator, S_blk), f"kummer multiple t den outside S' at ({ti},{hi})", 4)
                for co in list(E.values()) + v:
                    check(_supported(co.denominator, S_blk), f"function coeff den outside S' at ({ti},{hi})", 4)
                norm = _pmul(E, E)
                for i in range(6):
                    if v[i]:
                        for j in range(6):
                            if v[j]:
                                norm = _padd(norm, _pscale(N_polys[6 * i + j], -v[i] * v[j]))
                rhs = _padd(_pscale(_pmul(q, q), k), _pscale(FK, t_mul))
                check(norm == rhs, f"norm identity E^2 - v^T N v == k*q^2 + t*F_K FAILED at ({ti},{hi})", 4)
            say(f"CHECK 16 exact norm identities and support S' ({len(S_blk)} primes) for {blk['left_label']} PASS")

            # 7. Recompute every finite Hilbert symbol from Hensel data
            local_rows = blk["local_rows"]
            row_primes = [int(r["p"]) for r in local_rows]
            check(set(row_primes) == set(S_blk) and len(row_primes) == len(S_blk),
                  "local_rows primes do not match support S'", 4)
            totals_h = [{lbl: 1 for lbl in full_labels} for _ in range(4)]
            F_terms = blk["kummer_terms"]
            N_terms = blk["odd_product_terms"]

            for row in local_rows:
                p = int(row["p"])
                z = [Q(c) for c in row["coordinates"]]
                normal = int(row["fixed_affine_coordinate"])
                hvar = int(row["hensel_variable"])
                check(z[normal] == 1 and hvar != normal and all(_val(q, p) >= 0 for q in z),
                      f"invalid Hensel coordinates at p={p}", 4)
                fv = _peval(F_terms, z)
                dv = _peval(_pdiff(F_terms, hvar), z)
                vf, vd = _val(fv, p), _val(dv, p)
                check(vd < INF and vf > 2 * vd, f"Hensel condition vf > 2*vd failed at p={p}", 4)
                delta = int(row["coordinate_error_valuation"])
                check(delta <= vf - vd and delta > vd, f"invalid coordinate_error_valuation at p={p}", 4)
                nmin = min(_val(Q(str(c)), p) for terms in N_terms for _, c in terms)
                N_vals = [_peval(terms, z) for terms in N_terms]
                pivot = int(row["odd_pivot"])
                r_app = Q(row["odd_root_approximation"])
                vr = _val(r_app, p)
                center = N_vals[6 * pivot + pivot]
                v2 = _val(Q(2), p)
                err_rsq = min(_val(r_app * r_app - center, p), delta + nmin)
                check(err_rsq > 2 * (v2 + vr), f"odd root Hensel condition failed at p={p}", 4)
                dr = err_rsq - v2 - vr
                y = [N_vals[6 * i + pivot] / r_app for i in range(6)]
                dy = [min(delta + nmin - vr, _val(N_vals[6 * i + pivot], p) + dr - 2 * vr) for i in range(6)]

                for h in range(4):
                    sheet_prods = []
                    for sign in (1, -1):
                        fs: List[Q] = []
                        for ti in range(4):
                            fn = fn_grid[ti][h]
                            ev = _peval(fn["even_terms"], z)
                            co = [Q(c) for c in fn["odd_coefficients"]]
                            val = ev + sign * sum(a * b for a, b in zip(co, y))
                            check(val != 0, f"function vanished at p={p}, h={h}, t={ti}", 4)
                            ev_min = min(_val(Q(str(c)), p) for _, c in fn["even_terms"])
                            odd_errs = [_val(a, p) + e for a, e in zip(co, dy) if a != 0]
                            err = min([delta + ev_min] + odd_errs)
                            margin = err - _val(val, p) - 2 * v2
                            check(margin >= 32, f"stability margin {margin} < 32 at p={p}, h={h}, t={ti}", 3)
                            min_margin_seen = min(min_margin_seen, margin)
                            fs.append(val)
                        hs = {
                            lbl: prod(_hilbert(a, b, p) for a, b in zip(fs, basis_chars_by_label[lbl]))
                            for lbl in full_labels
                        }
                        sheet_prods.append(hs)
                    check(sheet_prods[0] == sheet_prods[1], f"finite odd-sheet mismatch at p={p}, h={h}", 4)
                    # Also check recorded hyperplane_products matches recomputed
                    if "hyperplane_products" in row:
                        for lbl, val in sheet_prods[0].items():
                            if lbl in row["hyperplane_products"][h]:
                                check(int(row["hyperplane_products"][h][lbl]) == val,
                                      f"recorded prime contribution mismatch at p={p}, h={h}, {lbl}", 4)
                    for lbl, val in sheet_prods[0].items():
                        totals_h[h][lbl] *= val

            # 8. Recompute real signs from recorded balls; reject any ball containing zero
            real_rows = blk["real_rows"]
            check(len(real_rows) >= 1, "missing real_rows", 4)
            real_totals_h: List[Optional[Dict[str, int]]] = [None, None, None, None]
            for rrow in real_rows:
                for hp in rrow["hyperplanes"]:
                    h = int(hp["hyperplane"])
                    sheets = hp["sheets"]
                    check(len(sheets) == 2, f"expected 2 real sheets at h={h}", 4)
                    sheet_prods = []
                    for sh in sheets:
                        balls = sh["balls"]
                        check(len(balls) == 4, f"expected 4 real balls at h={h}", 4)
                        fsigns: List[int] = []
                        for lo_s, hi_s in balls:
                            lo = _parse_decimal_to_q(str(lo_s))
                            hi = _parse_decimal_to_q(str(hi_s))
                            check(lo <= hi, f"inverted real ball [{lo_s}, {hi_s}]", 4)
                            check(not (lo <= 0 <= hi), f"real ball contains zero: [{lo_s}, {hi_s}]", 4)
                            fsigns.append(1 if lo > 0 else -1)
                        check(fsigns == [int(x) for x in sh["function_signs"]], "real function_signs mismatch", 4)
                        hs = {
                            lbl: int(prod(-1 if (s < 0 and ch < 0) else 1 for s, ch in zip(fsigns, basis_chars_by_label[lbl])))
                            for lbl in full_labels
                        }
                        sheet_prods.append(hs)
                    check(sheet_prods[0] == sheet_prods[1], f"real odd-sheet mismatch at h={h}", 4)
                    if real_totals_h[h] is None:
                        real_totals_h[h] = sheet_prods[0]
                    else:
                        check(real_totals_h[h] == sheet_prods[0], f"real variant mismatch at h={h}", 4)

            # Combine finite and real per hyperplane and check all 4 hyperplanes agree
            for h in range(4):
                rt_h = real_totals_h[h]
                assert rt_h is not None
                for lbl in full_labels:
                    totals_h[h][lbl] *= rt_h[lbl]
            for lbl in full_labels:
                vals = {totals_h[h][lbl] for h in range(4)}
                check(len(vals) == 1, f"hyperplane disagreement for <{blk['left_label']}, {lbl}>", 4)

            li = full_labels.index(blk["left_label"])
            for lj, lbl in enumerate(full_labels):
                val = totals_h[0][lbl]
                recomputed_M[li][lj] = val
                recomputed_M[lj][li] = val

            say(f"CHECK finite ({len(local_rows)} primes) + real ({len(real_rows)} variants) Hilbert replay for {blk['left_label']} PASS")

        # 9. Check matrix, rank, and conclusion arithmetic
        claimed_full = cert["pairing"]["full_matrix"]
        check(recomputed_M == claimed_full, "recomputed full matrix disagrees with certificate", 4)
        for i in range(n_basis):
            check(recomputed_M[i][i] == 1, f"nonzero diagonal at {full_labels[i]}", 4)
            for j in range(n_basis):
                check(recomputed_M[i][j] * recomputed_M[j][i] == 1, f"non-symmetric matrix at ({i},{j})", 4)
        for i in range(4):
            check(all(recomputed_M[i][j] == 1 for j in range(n_basis)), f"torsion row {full_labels[i]} nonzero", 4)
        if "D0" in full_labels:
            d0_i = full_labels.index("D0")
            check(all(recomputed_M[d0_i][j] == 1 for j in range(n_basis)), "D0 row nonzero", 4)

        q_mat = [[recomputed_M[i][j] for j in range(4, n_basis)] for i in range(4, n_basis)]
        check(q_mat == cert["pairing"]["matrix"], "quotient matrix mismatch", 4)
        ct_rank = _f2_rank_mult(q_mat)
        check(ct_rank % 2 == 0, f"odd CT rank {ct_rank}", 4)
        check(ct_rank == int(cert["pairing"]["rank"]), "CT rank mismatch", 4)

        concl = cert["conclusion"]
        dim_sel = int(s_obj["dim"])
        check(dim_sel == int(concl["dim_selmer"]) and int(concl["dim_j2"]) == 4, "dim mismatch", 4)
        check(int(concl["ct_rank"]) == ct_rank, "conclusion ct_rank mismatch", 4)
        rank_upper = dim_sel - 4 - ct_rank
        check(int(concl["rank_upper"]) == rank_upper, "rank_upper mismatch", 4)

        status = concl["status"]
        has_nontors = bool(c_obj["has_P0"]) and (t_obj["torsion_order"] == 16)
        if t_obj["torsion_order"] != 16:
            check(status == "TORSION_UNRESOLVED", f"expected TORSION_UNRESOLVED, got {status}", 4)
        elif has_nontors and (rank_upper <= 0 or ct_rank > (dim_sel - 4) - 1):
            check(status == "CONTRADICTION", f"expected CONTRADICTION, got {status}", 4)
        elif ct_rank == 0:
            check(status == "NO_INFORMATION", f"expected NO_INFORMATION, got {status}", 4)
        elif rank_upper == 1 and has_nontors:
            check(status == "RANK_ONE", f"expected RANK_ONE, got {status}", 4)
        elif rank_upper == 2:
            check(status == "RANK_AT_MOST_TWO", f"expected RANK_AT_MOST_TWO, got {status}", 4)

        # Also check summary prime_contributions if present
        if left_blocks:
            check(int(cert["pairing"]["min_stability_bits"]) == min_margin_seen,
                  f"min_stability_bits mismatch: cert={cert['pairing']['min_stability_bits']}, recomputed={min_margin_seen}", 4)

        exit_code = 2 if status == "NO_INFORMATION" else 0
        ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        say(f"PASS status={status} ct_rank={ct_rank} rank_upper={rank_upper} min_margin={min_margin_seen}")
        say(f"checks: {checks}, failures: {failures}  utc={ts}")
        return exit_code, {
            "ok": True,
            "exit_code": exit_code,
            "status": status,
            "ct_rank": ct_rank,
            "rank_upper": rank_upper,
            "min_stability_bits": min_margin_seen if min_margin_seen < INF else 0,
            "checks": checks,
            "failures": failures,
            "utc": ts,
        }
    except VerifyError as ex:
        ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        say(f"checks: {checks}, failures: {failures}  utc={ts}")
        return ex.code, {
            "ok": False,
            "exit_code": ex.code,
            "error": str(ex),
            "checks": checks,
            "failures": failures,
            "utc": ts,
        }


def main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse
    ap = argparse.ArgumentParser(description="Stdlib-only verifier for ctpairing/1 certificates.")
    ap.add_argument("cert", help="Path to cert.json")
    ap.add_argument("--json", action="store_true", help="Emit JSON result only")
    args = ap.parse_args(argv)
    code, report = verify_certificate(Path(args.cert), verbose=not args.json)
    if args.json:
        print(json.dumps(report, sort_keys=True, indent=2))
    return code


if __name__ == "__main__":
    sys.exit(main())
