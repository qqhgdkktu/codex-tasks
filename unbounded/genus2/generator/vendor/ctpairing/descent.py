"""Exact 2-descent for split genus-2 curves: Selmer basis, local witnesses, and dependency rank."""

from __future__ import annotations

import random
from dataclasses import dataclass
from fractions import Fraction
from math import prod
from typing import Dict, List, Optional, Sequence, Tuple

from .arith import Q, squarefree_part_q, vp
from .curve import CurveModel


def sqclass(q: Fraction, p: int) -> Tuple[int, ...]:
    """Square class of nonzero rational q in Q_p*/Q_p*^2 as a tuple of bits; p=0 means R."""
    q = Q(q)
    if q == 0:
        raise ValueError("sqclass(0) is undefined")
    if p == 0:
        return (1 if q < 0 else 0,)
    a, b = abs(q.numerator), q.denominator
    va, a = vp(a, p)
    vb, b = vp(b, p)
    v = (va - vb) & 1
    u = (a * b) * (-1 if q < 0 else 1)
    if p == 2:
        u %= 8
        # u = (-1)^s1 * 5^s2 mod 8: 1->(0,0), 5->(0,1), 7->(1,0), 3->(1,1)
        return (v, 1 if u in (3, 7) else 0, 1 if u in (3, 5) else 0)
    return (v, 0 if pow(u % p, (p - 1) // 2, p) == 1 else 1)


def is_sq_local(q: Fraction, p: int) -> bool:
    if q == 0:
        return False
    return not any(sqclass(q, p))


def image_pt(w: Fraction, W: Sequence[int]) -> List[Fraction]:
    """x-T map (all 5 components) of a point with W-coordinate w on U^2 = prod(W - W_i)."""
    w = Q(w)
    out: List[Fraction] = []
    for k in range(5):
        if w == W[k]:
            out.append(Q(prod(W[k] - W[j] for j in range(5) if j != k)))
        else:
            out.append(w - Q(W[k]))
    return out


def fvalue(w: Fraction, W: Sequence[int]) -> Fraction:
    w = Q(w)
    return prod(w - Q(wi) for wi in W)


def vecloc(vals: Sequence[Fraction], p: int) -> Tuple[int, ...]:
    return tuple(b for q in vals[:4] for b in sqclass(q, p))


def tobits(t: Sequence[int]) -> int:
    r = 0
    for i, b in enumerate(t):
        if b:
            r |= 1 << i
    return r


def _span_add(basis: Dict[int, int], v: int) -> bool:
    x = v
    for piv in sorted(basis, reverse=True):
        if (x >> piv) & 1:
            x ^= basis[piv]
    if x == 0:
        return False
    basis[x.bit_length() - 1] = x
    return True


def _f2_reduce(basis: Dict[int, int], v: int) -> int:
    x = v
    for piv in sorted(basis, reverse=True):
        if (x >> piv) & 1:
            x ^= basis[piv]
    return x


def _f2_rank(vecs: Sequence[int]) -> int:
    b: Dict[int, int] = {}
    for v in vecs:
        _span_add(b, v)
    return len(b)


@dataclass
class LocalWitness:
    place: int
    w: str
    vector: int
    kind: str  # "torsion", "point", "quadratic"
    image: List[str]


@dataclass
class LocalCertificate:
    place: int
    target_dimension: int
    dimension: int
    witnesses: List[LocalWitness]


@dataclass
class SelmerBasisElement:
    label: str
    coords: List[int]  # 5 squarefree integers [d1, d2, d3, d4, d5] with d1*d2*d3*d4*d5 = square
    bits: int


@dataclass
class SelmerResult:
    dim: int
    bound: int
    support: List[int]
    complete: bool
    local_certificates: List[LocalCertificate]
    torsion_images: List[List[int]]  # 5 lists of 5 squarefree ints (T1..T5)
    D0_image: Optional[List[int]]    # 5 squarefree ints if has_P0
    delta_D0_independent: bool
    known_span_rank: int
    basis: List[SelmerBasisElement]  # ordered: T1..T4, [D0 if indep], eps_1..eps_r
    residual_classes: List[List[int]]


def _local_image_with_witnesses(
    W: Sequence[int],
    p: int,
    target: int,
    tries: int = 30000,
    seed: int = 1,
) -> LocalCertificate:
    rng = random.Random(seed)
    basis: Dict[int, int] = {}
    witnesses: List[LocalWitness] = []

    def try_add(w: Fraction, kind: str) -> bool:
        img = image_pt(w, W)
        vec = tobits(vecloc(img, p))
        if _span_add(basis, vec):
            witnesses.append(
                LocalWitness(
                    place=p,
                    w=str(w),
                    vector=vec,
                    kind=kind,
                    image=[str(q) for q in img[:4]],
                )
            )
            return True
        return False

    # 1. Torsion points (Weierstrass points)
    for k in range(5):
        try_add(Q(W[k]), "torsion")
        if len(basis) == target:
            break

    if p == 0:
        if len(basis) < target:
            Ws = sorted(W)
            for a, b in zip(Ws, Ws[1:]):
                w = Q(a + b, 2)
                if fvalue(w, W) > 0:
                    try_add(w, "point")
                    if len(basis) == target:
                        break
        if len(basis) < target:
            w = Q(max(W) + 1)
            if fvalue(w, W) > 0:
                try_add(w, "point")
        if len(basis) < target:
            scale = max(abs(x) for x in W) or 1
            for _ in range(tries):
                if len(basis) == target:
                    break
                w = Q(rng.randint(-10**6, 10**6), rng.randint(1, 1000)) * scale / 1000
                if w not in W and fvalue(w, W) > 0:
                    try_add(w, "point")
        return LocalCertificate(place=0, target_dimension=target, dimension=len(basis), witnesses=witnesses)

    # Finite prime p
    depth = 6 + max(vp(abs(W[i] - W[j]), p)[0] for i in range(5) for j in range(i + 1, 5))
    for _ in range(tries):
        if len(basis) == target:
            break
        mode = rng.random()
        if mode < 0.5:
            k = rng.randrange(5)
            j = rng.randint(0, depth)
            w = Q(W[k]) + Q(rng.randint(1, p**3)) * (Q(p) ** j) * (1 if rng.random() < 0.5 else -1)
        elif mode < 0.8:
            j = rng.randint(-6, 6)
            w = Q(rng.randint(-(p**4), p**4)) * (Q(p) ** j)
        else:
            w = Q(rng.randint(-(p**4), p**4), p ** rng.randint(1, 4))
        if w in W:
            continue
        if is_sq_local(fvalue(w, W), p):
            try_add(w, "point")

    return LocalCertificate(place=p, target_dimension=target, dimension=len(basis), witnesses=witnesses)


def _global_bits(coords4: Sequence[Fraction], support: Sequence[int]) -> int:
    """Encode 4 rational squareclasses supported in {-1} U support as a bitmask."""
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
        if n != 1:
            # Verify remaining factor is a square
            from .arith import is_square_int
            if is_square_int(n) is None:
                raise ValueError(f"Coordinate {q} not supported in S={support} (leftover {n})")
    return out


def _bits_to_coords5(bits: int, support: Sequence[int]) -> List[int]:
    gens = [-1] + list(support)
    ng = len(gens)
    coords: List[int] = []
    for i in range(4):
        val = 1
        base = i * ng
        for j, g in enumerate(gens):
            if (bits >> (base + j)) & 1:
                val *= g
        coords.append(val)
    c5 = squarefree_part_q(Q(prod(coords)))
    coords.append(c5)
    return coords


def _coords_to_squarefree5(vals: Sequence[Fraction]) -> List[int]:
    c4 = [squarefree_part_q(Q(vals[i])) for i in range(4)]
    c5 = squarefree_part_q(Q(prod(c4)))
    return c4 + [c5]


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


def compute_selmer(curve: CurveModel, seed: int = 1) -> SelmerResult:
    """Compute the exact 2-Selmer group, explicit F_2 basis, and local witnesses."""
    W = curve.quintic_roots
    S = curve.bad_primes_quintic()
    places = [0] + S
    tdim = {0: 2}
    for p in S:
        tdim[p] = 6 if p == 2 else 4

    local_certs: List[LocalCertificate] = []
    imgs: Dict[int, Dict[int, int]] = {}
    complete = True
    for v in places:
        cert = _local_image_with_witnesses(W, v, tdim[v], seed=seed)
        local_certs.append(cert)
        b: Dict[int, int] = {}
        for wit in cert.witnesses:
            _span_add(b, wit.vector)
        imgs[v] = b
        if cert.dimension != cert.target_dimension:
            complete = False

    # Build global linear constraint matrix over F_2
    gens = [-1] + S
    nv = 4 * len(gens)
    rows: List[int] = []
    for v in places:
        b = imgs[v]
        nb = len(sqclass(Q(1), v))
        amb = 4 * nb
        cols: List[int] = []
        for i in range(4):
            for g in gens:
                vals = [Q(1)] * 4
                vals[i] = Q(g)
                cols.append(_f2_reduce(b, tobits(vecloc(vals, v))))
        for bit in range(amb):
            row = 0
            for j, c in enumerate(cols):
                if (c >> bit) & 1:
                    row |= 1 << j
            if row:
                rows.append(row)

    ker_basis = _f2_kernel_basis(rows, nv)
    sel_dim = len(ker_basis)
    bound = sel_dim - 4

    # Compute images of T_1..T_5 and D_0
    tors_imgs = [_coords_to_squarefree5(image_pt(Q(W[i]), W)) for i in range(5)]
    tors_bits = [_global_bits([Q(c) for c in t[:4]], S) for t in tors_imgs[:4]]

    D0_img: Optional[List[int]] = None
    D0_bits: Optional[int] = None
    delta_D0_indep = False
    if curve.has_P0 and curve.P0_W is not None:
        D0_img = _coords_to_squarefree5(image_pt(curve.P0_W, W))
        D0_bits = _global_bits([Q(c) for c in D0_img[:4]], S)
        delta_D0_indep = _f2_rank(tors_bits + [D0_bits]) == 5

    # Verify all torsion images (and D0) lie in the kernel
    ker_span: Dict[int, int] = {}
    for kb in ker_basis:
        _span_add(ker_span, kb)
    for idx, tb in enumerate(tors_bits):
        if _f2_reduce(ker_span, tb) != 0:
            raise RuntimeError(f"Torsion image T_{idx+1} not in computed Selmer kernel")
    if D0_bits is not None and _f2_reduce(ker_span, D0_bits) != 0:
        raise RuntimeError("D_0 image not in computed Selmer kernel")

    # Assemble ordered Selmer basis: T1, T2, T3, T4, [D0 if indep], eps_1, ..., eps_r
    ordered: List[SelmerBasisElement] = []
    span: Dict[int, int] = {}
    for i in range(4):
        assert _span_add(span, tors_bits[i])
        ordered.append(SelmerBasisElement(label=f"T{i+1}", coords=tors_imgs[i], bits=tors_bits[i]))

    if D0_bits is not None and delta_D0_indep:
        assert _span_add(span, D0_bits)
        ordered.append(SelmerBasisElement(label="D0", coords=D0_img, bits=D0_bits))

    known_rank = len(span)
    residuals: List[List[int]] = []
    res_idx = 0
    for kb in ker_basis:
        if _span_add(span, kb):
            res_idx += 1
            coords5 = _bits_to_coords5(kb, S)
            ordered.append(SelmerBasisElement(label=f"eps_{res_idx}", coords=coords5, bits=kb))
            residuals.append(coords5)

    assert len(ordered) == sel_dim

    return SelmerResult(
        dim=sel_dim,
        bound=bound,
        support=S,
        complete=complete,
        local_certificates=local_certs,
        torsion_images=tors_imgs,
        D0_image=D0_img,
        delta_D0_independent=delta_D0_indep,
        known_span_rank=known_rank,
        basis=ordered,
        residual_classes=residuals,
    )
