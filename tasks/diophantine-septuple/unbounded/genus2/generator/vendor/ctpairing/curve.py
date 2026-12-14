"""Curve models, roots, and exact birational transformations for split genus-2 curves."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import gcd, prod
from typing import Dict, List, Optional, Sequence, Tuple

from .arith import (
    Q,
    factorint_exact,
    is_square_q,
    lcm,
    prime_divisors,
    upoly_add,
    upoly_deriv,
    upoly_eval,
    upoly_from_roots,
    upoly_mul,
    upoly_trim,
)


@dataclass
class CurveModel:
    """Exact models of a split genus-2 curve C: y^2 = lead * prod_{i=1..6}(e - e_i)."""

    sextuple: Optional[List[Fraction]]
    roots_e: List[Fraction]          # [e_1, ..., e_6] in Q
    sextic_lead_raw: Fraction        # prod(x_i) for sextuple, or lead for general sextic
    integral_sextic: List[int]       # [f_0, f_1, ..., f_6] in Z, Y^2 = f(e)
    sextic_y_scale: Fraction         # Y = sextic_y_scale * y, so f(e) = sextic_y_scale^2 * f_raw(e)
    quintic_roots: List[int]         # [w_1, ..., w_5] in Z, U^2 = F(W) = prod(W - w_i)
    quintic_scale: Fraction          # a in W = b + a / (e - e_6)
    quintic_offset: Fraction         # b in W = b + a / (e - e_6)
    curve_scale: Fraction            # s^2 in (e - e_6)^6 * F(W) = s^2 * f_raw(e)
    u_scale: Fraction                # s > 0 with s^2 = curve_scale, U = -s * y / (e - e_6)^3
    has_P0: bool                     # whether (0, y0) is a rational non-Weierstrass point
    P0_e: Optional[Fraction]         # 0 for sextuple curves
    P0_y: Optional[Fraction]         # 1 for sextuple curves
    P0_W: Optional[Fraction]         # W-coordinate of P0
    P0_U: Optional[Fraction]         # U-coordinate of P0
    models_verified: bool
    is_diophantine_sextuple: bool
    pair_squares: int

    def e_to_W(self, e: Fraction) -> Fraction:
        return self.quintic_offset + self.quintic_scale / (Q(e) - self.roots_e[5])

    def W_to_e(self, W: Fraction) -> Fraction:
        return self.roots_e[5] + self.quintic_scale / (Q(W) - self.quintic_offset)

    def F_poly(self) -> List[Fraction]:
        return upoly_from_roots([Q(w) for w in self.quintic_roots], Q(1))

    def f_poly(self) -> List[Fraction]:
        return [Q(c) for c in self.integral_sextic]

    def f_monic_poly(self) -> List[Fraction]:
        return upoly_from_roots(self.roots_e, Q(1))

    def quintic_discriminant(self) -> int:
        W = self.quintic_roots
        d = 1
        for i in range(5):
            for j in range(i + 1, 5):
                d *= (W[i] - W[j]) ** 2
        return d

    def sextic_discriminant(self) -> int:
        f6 = self.integral_sextic[6]
        ee = self.roots_e
        d = Q(f6) ** 10
        for i in range(6):
            for j in range(i + 1, 6):
                d *= (ee[i] - ee[j]) ** 2
        assert d.denominator == 1
        return int(d.numerator)

    def bad_primes_quintic(self) -> List[int]:
        s = {2}
        W = self.quintic_roots
        for i in range(5):
            for j in range(i + 1, 5):
                s.update(prime_divisors(abs(W[i] - W[j])))
        return sorted(s)

    @classmethod
    def from_sextuple(cls, entries: Sequence[object]) -> "CurveModel":
        X = [Q(str(x)) for x in entries]
        if len(X) != 6 or len(set(X)) != 6 or any(x == 0 for x in X):
            raise ValueError("Sextuple must have 6 distinct nonzero rational entries")
        pair_sq = sum(1 for a, b in combinations(X, 2) if is_square_q(1 + a * b) is not None)
        roots_e = [-Q(1) / x for x in X]
        lead_raw = prod(X)
        return cls._build(
            sextuple=X,
            roots_e=roots_e,
            lead_raw=lead_raw,
            is_dioph=(pair_sq == 15),
            pair_squares=pair_sq,
            P0_e=Q(0),
            P0_y=Q(1),
        )

    @classmethod
    def from_sextic(
        cls,
        roots_e: Sequence[object],
        lead: object = 1,
        P0_e: Optional[object] = None,
    ) -> "CurveModel":
        ee = [Q(str(r)) for r in roots_e]
        if len(ee) != 6 or len(set(ee)) != 6:
            raise ValueError("Sextic must have 6 distinct rational roots")
        lead_q = Q(str(lead))
        if lead_q == 0:
            raise ValueError("Leading coefficient must be nonzero")
        # Check if P0_e (or e=0) gives a rational non-Weierstrass point
        p0e: Optional[Fraction] = None
        p0y: Optional[Fraction] = None
        cand_e = Q(str(P0_e)) if P0_e is not None else Q(0)
        if cand_e not in ee:
            val = lead_q * prod(cand_e - r for r in ee)
            rt = is_square_q(val)
            if rt is not None and rt != 0:
                p0e = cand_e
                p0y = rt
        return cls._build(
            sextuple=None,
            roots_e=ee,
            lead_raw=lead_q,
            is_dioph=False,
            pair_squares=0,
            P0_e=p0e,
            P0_y=p0y,
        )

    @classmethod
    def _build(
        cls,
        sextuple: Optional[List[Fraction]],
        roots_e: List[Fraction],
        lead_raw: Fraction,
        is_dioph: bool,
        pair_squares: int,
        P0_e: Optional[Fraction],
        P0_y: Optional[Fraction],
    ) -> "CurveModel":
        e6 = roots_e[5]
        # Exact quintic reduction matching Paper 110 §2.1 and descent.py:
        #   f_raw(e) = lead_raw * prod_{i=0..5}(e - e_i)
        #   Put z = 1 / (e - e_6), so e - e_i = (1 - (e_i - e_6) z) / z.
        #   (e - e_6)^6 f_raw(e) = lead_raw * prod_{i=0..4}(e_6 - e_i) * prod_{i=0..4}(z - 1/(e_i - e_6))
        #   Multiply by L^5 where L = lead_raw * prod_{i=0..4}(e_6 - e_i), set w = L * z.
        z = [Q(1) / (roots_e[i] - e6) for i in range(5)]
        L = lead_raw * prod(e6 - roots_e[i] for i in range(5))
        w = [L * zi for zi in z]
        M = 1
        for wi in w:
            M = lcm(M, wi.denominator)
        W_raw = [int(M * M * wi) for wi in w]
        W0 = W_raw[0]
        G = 0
        for x in W_raw:
            G = gcd(G, abs(x - W0))
        g = 1
        if G > 0:
            for p, exp in factorint_exact(G).items():
                g *= p ** (exp // 2)
        W = [(x - W0) // (g * g) for x in W_raw]

        # Transformation: W = b + a / (e - e_6)
        a = Q(M * M) * L / Q(g * g)
        b = -Q(W0, g * g)

        # Verify exact polynomial identity:
        # (e - e_6)^6 * F(b + a / (e - e_6)) == s^2 * f_raw(e)
        # Note: (e - e_6) * (b + a/(e - e_6) - w_i) = (b - w_i)*(e - e_6) + a
        lhs_poly = [-e6, Q(1)]  # extra factor (e - e_6) from degree 6 vs degree 5
        for wi in W:
            fac = [a - (b - Q(wi)) * e6, b - Q(wi)]
            lhs_poly = upoly_mul(lhs_poly, fac)
        f_raw = upoly_from_roots(roots_e, lead_raw)
        # Compute scale s^2 = lhs_poly[6] / f_raw[6]
        s2 = lhs_poly[6] / f_raw[6]
        s = is_square_q(s2)
        if s is None or s <= 0:
            raise ValueError(f"Curve transformation scale is not a positive rational square: {s2}")
        for k in range(7):
            c_lhs = lhs_poly[k] if k < len(lhs_poly) else Q(0)
            c_rhs = s2 * (f_raw[k] if k < len(f_raw) else Q(0))
            if c_lhs != c_rhs:
                raise ValueError(f"Quintic transformation identity failed at degree {k}: {c_lhs} != {c_rhs}")

        # Verify roots map: e_i -> w_i for i=0..4
        for i in range(5):
            wi_mapped = b + a / (roots_e[i] - e6)
            if wi_mapped != Q(W[i]):
                raise ValueError(f"Root mapping mismatch at i={i}: {wi_mapped} != {W[i]}")

        # Build integral sextic Y^2 = f(e) = scale_y^2 * f_raw(e) with f in Z[e]
        den_lcm = 1
        for c in f_raw:
            den_lcm = lcm(den_lcm, c.denominator)
        # Minimal integer scale_y such that scale_y^2 is divisible by den_lcm
        scale_y_num = 1
        if den_lcm > 1:
            for p, exp in factorint_exact(den_lcm).items():
                scale_y_num *= p ** ((exp + 1) // 2)
        scale_y = Q(scale_y_num)
        f_int_q = [c * scale_y * scale_y for c in f_raw]
        if any(c.denominator != 1 for c in f_int_q):
            raise ValueError("Failed to clear denominators of integral sextic")
        f_int = [int(c.numerator) for c in f_int_q]
        # Verify integral sextic has the exact same roots
        for i, ei in enumerate(roots_e):
            if upoly_eval([Q(c) for c in f_int], ei) != 0:
                raise ValueError(f"Integral sextic does not vanish at root e_{i}")

        # Map P_0 if present
        has_P0 = False
        P0_W = None
        P0_U = None
        if P0_e is not None and P0_y is not None and P0_e != e6:
            P0_W = b + a / (P0_e - e6)
            P0_U = -s * P0_y / ((P0_e - e6) ** 3)
            F_at_P0 = prod(P0_W - Q(wi) for wi in W)
            if P0_U * P0_U != F_at_P0:
                raise ValueError("Mapped P_0 does not lie on quintic model")
            if P0_U == 0:
                raise ValueError("P_0 is a Weierstrass point")
            has_P0 = True

        return cls(
            sextuple=sextuple,
            roots_e=roots_e,
            sextic_lead_raw=lead_raw,
            integral_sextic=f_int,
            sextic_y_scale=scale_y,
            quintic_roots=W,
            quintic_scale=a,
            quintic_offset=b,
            curve_scale=s2,
            u_scale=s,
            has_P0=has_P0,
            P0_e=P0_e if has_P0 else None,
            P0_y=P0_y if has_P0 else None,
            P0_W=P0_W,
            P0_U=P0_U,
            models_verified=True,
            is_diophantine_sextuple=is_dioph,
            pair_squares=pair_squares,
        )
