"""Cassels-Tate pairing matrix assembly, F_2 rank, controls, and exact conclusion logic."""

from __future__ import annotations

import time
from dataclasses import dataclass
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

from .arith import Q, squarefree_part_q
from .covers import (
    CoverModel,
    build_cover_model,
    torsion_auxiliary_point,
    twisted_addition_biform,
)
from .curve import CurveModel
from .descent import SelmerResult
from .functions import (
    PairingFunctionData,
    build_odd_lift_cache,
    derive_evaluation_support,
    extract_and_certify_functions,
    lift_odd_terms,
)
from .kummer import KummerModel, build_kummer
from .local import build_finite_local_certificate, evaluate_real_place
from .torsion import TorsionData, convert_descent_to_characters, verify_double_conversion


@dataclass
class LeftClassPairing:
    label: str
    class5: List[int]
    kummer: KummerModel
    aux_models: List[Tuple[CoverModel, CoverModel]]
    all_functions: List[List[PairingFunctionData]]  # 4 x 4
    translation_matrices: List[Tuple[List[List[Fraction]], str]]
    support: List[int]
    support_sources: List[Dict[str, object]]
    local_rows: List[Dict[str, object]]
    real_rows: List[Dict[str, object]]
    finite_products: List[Dict[str, int]]           # 4 hyperplanes -> {target: +1/-1}
    real_products: List[Dict[str, int]]             # 4 hyperplanes -> {target: +1/-1}
    global_products: List[Dict[str, int]]           # 4 hyperplanes -> {target: +1/-1}
    prime_contributions: Dict[str, Dict[str, int]]  # str(p) -> {target: +1/-1} (hyperplane 0)
    min_stability_bits: int
    stage_timings: Dict[str, float]


@dataclass
class PairingResult:
    curve: CurveModel
    torsion: TorsionData
    selmer: SelmerResult
    full_basis_labels: List[str]
    full_basis_coords: List[List[int]]
    full_matrix: List[List[int]]          # dim x dim in {+1, -1}
    quotient_basis_labels: List[str]
    quotient_matrix: List[List[int]]      # (dim-4) x (dim-4) in {+1, -1}
    ct_rank: int
    rank_upper: int
    rank_lower: int
    status: str                           # RANK_ONE, RANK_AT_MOST_TWO, NO_INFORMATION, TORSION_UNRESOLVED, CONTRADICTION
    primary_left: Optional[LeftClassPairing]
    all_left: List[LeftClassPairing]
    support: List[int]
    min_stability_bits: int
    total_seconds: float


def _f2_matrix_rank(M_mult: Sequence[Sequence[int]]) -> int:
    """Rank over F_2 of a multiplicative {+1, -1} matrix."""
    n = len(M_mult)
    piv: Dict[int, int] = {}
    for i in range(n):
        row = 0
        for j in range(n):
            if M_mult[i][j] == -1:
                row |= 1 << j
        for pc in sorted(piv.keys(), reverse=True):
            if (row >> pc) & 1:
                row ^= piv[pc]
        if row:
            piv[row.bit_length() - 1] = row
    return len(piv)


def compute_left_class_pairing(
    curve: CurveModel,
    torsion: TorsionData,
    selmer: SelmerResult,
    left_label: str,
    left_class5: Sequence[int],
    targets_raw: Dict[str, Sequence[int]],
    prec_bits_real: int = 1024,
    min_margin_bits: int = 32,
    override_primes: Optional[Sequence[int]] = None,
) -> LeftClassPairing:
    """Compute pairing functions for one left-hand Selmer class `epsilon` and evaluate
    `<epsilon, target>` for all right-hand classes in `targets_raw`.
    """
    timings: Dict[str, float] = {}
    t_start = time.monotonic()

    eps5 = [Q(x) for x in left_class5[:5]]
    # Verify basis conversion (FR-4) on all targets
    targets_chars: Dict[str, List[int]] = {}
    all_char_vals: List[int] = []
    for name, cls5 in targets_raw.items():
        a4 = [Q(x) for x in cls5[:4]]
        if not verify_double_conversion(a4, torsion.weil_inv_f2):
            raise RuntimeError(f"Basis double-conversion failed for target {name}")
        b4 = convert_descent_to_characters(a4, torsion.weil_inv_f2)
        targets_chars[name] = b4
        all_char_vals.extend(b4)
        all_char_vals.extend([int(Q(x)) for x in cls5[:5]])

    t0 = time.monotonic()
    eps_model = build_cover_model(curve, eps5)
    k_eps = build_kummer(curve, eps_model)
    timings["eps_cover_kummer"] = round(time.monotonic() - t0, 3)

    t0 = time.monotonic()
    odd_cache = build_odd_lift_cache(k_eps)
    all_functions: List[List[PairingFunctionData]] = []
    aux_models: List[Tuple[CoverModel, CoverModel]] = []
    trans_mats: List[Tuple[List[List[Fraction]], str]] = []
    for idx in range(4):
        t_cls = [Q(x) for x in selmer.torsion_images[idx]]
        sum_cls = [Q(squarefree_part_q(eps5[k] * t_cls[k])) for k in range(5)]
        tor_m = build_cover_model(curve, t_cls)
        sum_m = build_cover_model(curve, sum_cls)
        aux_models.append((tor_m, sum_m))
        k_tor = build_kummer(curve, tor_m)
        k_sum = build_kummer(curve, sum_m)
        pt_tor = torsion_auxiliary_point(curve, tor_m, idx)
        B_mat = twisted_addition_biform(curve, k_eps, k_tor, k_sum, pt_tor)
        O_mats = lift_odd_terms(k_eps, B_mat, cache=odd_cache)
        funcs, Mt, orient = extract_and_certify_functions(curve, k_eps, B_mat, O_mats, sum_m, idx)
        all_functions.append(funcs)
        trans_mats.append((Mt, orient))
    timings["torsion_functions_16"] = round(time.monotonic() - t0, 3)

    t0 = time.monotonic()
    derived_S, sources = derive_evaluation_support(
        curve, k_eps, all_functions, aux_models, all_char_vals + [int(x) for x in left_class5[:5]]
    )
    eval_primes = list(override_primes) if override_primes is not None else derived_S
    timings["support"] = round(time.monotonic() - t0, 3)

    t0 = time.monotonic()
    local_rows, finite_prods, min_margin = build_finite_local_certificate(
        curve, k_eps, selmer, eps5, all_functions, eval_primes, targets_chars, min_margin_bits=min_margin_bits
    )
    timings["finite_local"] = round(time.monotonic() - t0, 3)

    t0 = time.monotonic()
    real_rows, real_prods = evaluate_real_place(
        curve, k_eps, selmer, eps5, all_functions, targets_chars, prec_bits=prec_bits_real
    )
    timings["real_local"] = round(time.monotonic() - t0, 3)

    # Combine finite and real products per hyperplane
    global_prods: List[Dict[str, int]] = []
    for h in range(4):
        gp = {name: finite_prods[h][name] * real_prods[h][name] for name in targets_chars}
        global_prods.append(gp)

    # Verify all 4 hyperplanes agree for every target!
    for name in targets_chars:
        vals = {gp[name] for gp in global_prods}
        if len(vals) != 1:
            raise RuntimeError(f"Hyperplane disagreement for <{left_label}, {name}>: {[gp[name] for gp in global_prods]}")

    prime_contribs: Dict[str, Dict[str, int]] = {}
    for row in local_rows:
        prime_contribs[str(row["p"])] = dict(row["hyperplane_products"][0])

    timings["total"] = round(time.monotonic() - t_start, 3)
    return LeftClassPairing(
        label=left_label,
        class5=[int(x) for x in left_class5[:5]],
        kummer=k_eps,
        aux_models=aux_models,
        all_functions=all_functions,
        translation_matrices=trans_mats,
        support=eval_primes,
        support_sources=sources,
        local_rows=local_rows,
        real_rows=real_rows,
        finite_products=finite_prods,
        real_products=real_prods,
        global_products=global_prods,
        prime_contributions=prime_contribs,
        min_stability_bits=min_margin,
        stage_timings=timings,
    )


def compute_pairing_matrix(
    curve: CurveModel,
    torsion: TorsionData,
    selmer: SelmerResult,
    override_residuals: Optional[List[Tuple[str, List[int]]]] = None,
    prec_bits_real: int = 1024,
    min_margin_bits: int = 32,
    override_primes: Optional[Sequence[int]] = None,
    compute_all_rows: bool = False,
) -> PairingResult:
    """Compute the full Cassels-Tate pairing matrix on Sel^2(J), check all diagonal/kernel
    controls, compute the F_2 rank, and emit the exact conclusion status.
    """
    t0 = time.monotonic()
    if not selmer.complete:
        raise RuntimeError("Selmer descent is incomplete; refusing to compute pairing")

    # Assemble ordered basis: T1..T4, [D0 if indep], residual classes
    basis_items: List[Tuple[str, List[int]]] = []
    for b in selmer.basis:
        if override_residuals is not None and b.label.startswith("eps_"):
            continue
        basis_items.append((b.label, b.coords))
    if override_residuals is not None:
        basis_items.extend(override_residuals)

    n = len(basis_items)
    assert n == selmer.dim
    labels = [lbl for lbl, _ in basis_items]
    targets_raw = {lbl: cls5 for lbl, cls5 in basis_items}

    # Initialize full matrix with +1
    M = [[1 for _ in range(n)] for _ in range(n)]

    # Identify residual indices (anything after T1..T4 and D0)
    known_labels = {"T1", "T2", "T3", "T4", "D0"}
    res_indices = [i for i, lbl in enumerate(labels) if lbl not in known_labels]

    all_left: List[LeftClassPairing] = []
    # We only need to compute left-hand pairing functions for residual classes!
    # Wait: if there are <= 1 residual classes, the alternating matrix on Sel^2 / <J[2], D0> is 1x1 -> zero!
    # If there are >= 2 residual classes:
    #   For each i in res_indices[:-1] (or all res_indices if compute_all_rows), compute <b_i, all targets>.
    #   Notice: if compute_all_rows is False, we compute i = res_indices[0..len-2] (for bound 3, just 1 left class!)
    #   and fill M[j][i] = M[i][j] (since the pairing is alternating, symmetric in {+1,-1}!).
    #   If compute_all_rows is True, we compute all res_indices and verify M[i][j] * M[j][i] == +1!
    left_indices = res_indices if compute_all_rows else res_indices[:-1]
    if len(res_indices) == 1:
        # Still run the single residual class to verify diagonal and kernel controls (A6)
        left_indices = res_indices

    for i in left_indices:
        lbl_i, cls_i = basis_items[i]
        lp = compute_left_class_pairing(
            curve=curve,
            torsion=torsion,
            selmer=selmer,
            left_label=lbl_i,
            left_class5=cls_i,
            targets_raw=targets_raw,
            prec_bits_real=prec_bits_real,
            min_margin_bits=min_margin_bits,
            override_primes=override_primes,
        )
        all_left.append(lp)
        gp0 = lp.global_products[0]
        # Verify kernel controls (T1..T4, D0) and diagonal control (lbl_i) are all +1 (A6)!
        for ctrl in ("T1", "T2", "T3", "T4", "D0", lbl_i):
            if ctrl in gp0 and gp0[ctrl] != 1:
                raise RuntimeError(f"Kernel/diagonal control failed: <{lbl_i}, {ctrl}> = {gp0[ctrl]}")
        for j, lbl_j in enumerate(labels):
            val = gp0[lbl_j]
            if compute_all_rows and j in left_indices and j < i:
                if M[j][i] * val != 1:
                    raise RuntimeError(f"Alternating symmetry failed: M[{i}][{j}]={val}, M[{j}][{i}]={M[j][i]}")
            M[i][j] = val
            if not compute_all_rows:
                M[j][i] = val

    # Check full matrix properties (§2.9)
    for i in range(n):
        if M[i][i] != 1:
            raise RuntimeError(f"Non-unit diagonal entry at {labels[i]}")
        for j in range(n):
            if M[i][j] * M[j][i] != 1:
                raise RuntimeError(f"Matrix not symmetric at ({i},{j})")
    for i in range(4):
        if any(M[i][j] != 1 or M[j][i] != 1 for j in range(n)):
            raise RuntimeError(f"Torsion row/col {labels[i]} is nonzero")
    if "D0" in labels:
        d0_idx = labels.index("D0")
        if any(M[d0_idx][j] != 1 or M[j][d0_idx] != 1 for j in range(n)):
            raise RuntimeError("D0 row/col is nonzero")

    # Drop J[2] block for quotient matrix and rank
    q_labels = labels[4:]
    q_mat = [[M[i][j] for j in range(4, n)] for i in range(4, n)]
    ct_rank = _f2_matrix_rank(q_mat)
    if ct_rank % 2 != 0:
        raise RuntimeError(f"Alternating CT matrix has odd rank {ct_rank}")

    dim_sel = selmer.dim
    bound = selmer.bound
    rank_upper = dim_sel - 4 - ct_rank
    has_nontorsion_D0 = (torsion.torsion_order == 16) and curve.has_P0
    rank_lower = 1 if has_nontorsion_D0 else 0

    if torsion.torsion_order != 16:
        status = "TORSION_UNRESOLVED"
    elif has_nontorsion_D0 and (rank_upper <= 0 or ct_rank > bound - 1):
        status = "CONTRADICTION"
    elif ct_rank == 0:
        status = "NO_INFORMATION"
    elif rank_upper == 1 and has_nontorsion_D0:
        status = "RANK_ONE"
    elif rank_upper == 2:
        status = "RANK_AT_MOST_TWO"
    else:
        status = "PARTIAL_IMPROVEMENT"

    primary = all_left[0] if all_left else None
    support = sorted(set().union(*(lp.support for lp in all_left))) if all_left else selmer.support
    min_margin = min((lp.min_stability_bits for lp in all_left), default=0)

    return PairingResult(
        curve=curve,
        torsion=torsion,
        selmer=selmer,
        full_basis_labels=labels,
        full_basis_coords=[list(cls5) for _, cls5 in basis_items],
        full_matrix=M,
        quotient_basis_labels=q_labels,
        quotient_matrix=q_mat,
        ct_rank=ct_rank,
        rank_upper=rank_upper,
        rank_lower=rank_lower,
        status=status,
        primary_left=primary,
        all_left=all_left,
        support=support,
        min_stability_bits=min_margin,
        total_seconds=round(time.monotonic() - t0, 3),
    )
