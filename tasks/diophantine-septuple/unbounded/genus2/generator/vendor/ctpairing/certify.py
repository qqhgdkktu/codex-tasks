"""Deterministic JSON certificate writer (schema ctpairing/1) and companion cert_data.json."""

from __future__ import annotations

import hashlib
import json
import platform
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from .arith import Q, p4_to_terms
from .matrix import LeftClassPairing, PairingResult
from .torsion import convert_descent_to_characters


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _canonical_json(obj: object) -> str:
    return json.dumps(obj, sort_keys=True, indent=2) + "\n"


def _serialize_left_data(lp: LeftClassPairing, result: PairingResult) -> Dict[str, object]:
    k_eps = lp.kummer
    targets_chars: Dict[str, List[str]] = {}
    for lbl, coords in zip(result.full_basis_labels, result.full_basis_coords):
        ch = convert_descent_to_characters([Q(c) for c in coords[:4]], result.torsion.weil_inv_f2)
        targets_chars[lbl] = [str(c) for c in ch]

    funcs_out: List[Dict[str, object]] = []
    for tors_idx in range(4):
        for fn in lp.all_functions[tors_idx]:
            funcs_out.append({
                "torsion_index": fn.torsion_index,
                "hyperplane": fn.hyperplane,
                "even_terms": p4_to_terms(fn.even_terms),
                "odd_coefficients": [str(c) for c in fn.odd_coefficients],
                "norm_scalar": str(fn.norm_scalar),
                "primitive_norm_quadratic_terms": p4_to_terms(fn.primitive_norm_quadratic),
                "kummer_multiple": str(fn.kummer_multiple),
            })

    return {
        "left_label": lp.label,
        "left_class": [str(c) for c in lp.class5],
        "epsilon_model": {
            "lambda": str(k_eps.cover.lam),
            "coefficients": [str(c) for c in k_eps.cover.coefficients],
        },
        "aux_models": [
            {
                "torsion_index": idx,
                "torsion_lambda": str(tor_m.lam),
                "sum_lambda": str(sum_m.lam),
            }
            for idx, (tor_m, sum_m) in enumerate(lp.aux_models)
        ],
        "kummer_terms": p4_to_terms(k_eps.F_K),
        "kummer_fk_scale": str(k_eps.fk_scale),
        "odd_product_terms": [p4_to_terms(k_eps.N[i][j]) for i in range(6) for j in range(6)],
        "functions": funcs_out,
        "support": list(lp.support),
        "support_sources": lp.support_sources,
        "local_rows": lp.local_rows,
        "real_rows": lp.real_rows,
        "global_products": lp.global_products,
        "target_characters": targets_chars,
    }


def write_certificate(
    result: PairingResult,
    cert_path: Path,
    companion_path: Optional[Path] = None,
    seed: int = 0,
) -> Tuple[Path, Path]:
    """Write deterministic `cert.json` and companion `cert_data.json`.
    All numbers are strings or integers; zero floats anywhere.
    """
    cert_path = Path(cert_path)
    if companion_path is None:
        companion_path = cert_path.with_name(cert_path.stem + "_data.json")
    else:
        companion_path = Path(companion_path)

    C = result.curve
    T = result.torsion
    S = result.selmer

    # Build companion heavy polynomial data
    left_blocks = [_serialize_left_data(lp, result) for lp in result.all_left]
    primary_block = left_blocks[0] if left_blocks else None

    companion = {
        "schema": "ctpairing-data/1",
        "kummer_terms": primary_block["kummer_terms"] if primary_block else [],
        "odd_product_terms": primary_block["odd_product_terms"] if primary_block else [],
        "functions": primary_block["functions"] if primary_block else [],
        "local_rows": primary_block["local_rows"] if primary_block else [],
        "real_rows": primary_block["real_rows"] if primary_block else [],
        "left_blocks": left_blocks,
    }
    companion_str = _canonical_json(companion)
    companion_bytes = companion_str.encode("utf-8")
    companion_sha256 = _sha256_bytes(companion_bytes)

    # Norm identity hashes for summary certificate
    norm_hashes: List[Dict[str, object]] = []
    if primary_block:
        for fn in primary_block["functions"]:
            h_val = _sha256_bytes(_canonical_json(fn).encode("utf-8"))
            norm_hashes.append({
                "function": fn["torsion_index"],
                "hyperplane": fn["hyperplane"],
                "hash": h_val,
            })

    model_hashes: Dict[str, str] = {}
    if primary_block:
        model_hashes["epsilon_model"] = _sha256_bytes(_canonical_json(primary_block["epsilon_model"]).encode("utf-8"))
        model_hashes["kummer"] = _sha256_bytes(_canonical_json(primary_block["kummer_terms"]).encode("utf-8"))

    # Primary prime contributions (for the first residual pair, or all targets)
    primary = result.primary_left
    prime_contribs_summary: Dict[str, int] = {}
    real_contrib_summary = 1
    if primary is not None:
        # Pick the primary target (second residual class if present, else first)
        res_labels = [lbl for lbl in result.quotient_basis_labels if lbl != "D0"]
        target_lbl = res_labels[1] if len(res_labels) >= 2 else (res_labels[0] if res_labels else result.full_basis_labels[0])
        for p in primary.support:
            prime_contribs_summary[str(p)] = int(primary.prime_contributions[str(p)][target_lbl])
        real_contrib_summary = int(primary.real_products[0][target_lbl])

    # Local witnesses serialized
    witnesses_out: List[Dict[str, object]] = []
    for lc in S.local_certificates:
        for w in lc.witnesses:
            witnesses_out.append({
                "place": lc.place,
                "w": w.w,
                "kind": w.kind,
                "vector": w.vector,
                "image": w.image,
            })

    basis_out: List[Dict[str, object]] = []
    for lbl, raw_coords in zip(result.full_basis_labels, result.full_basis_coords):
        coords = [str(c) for c in raw_coords]
        basis_out.append({
            "label": lbl,
            "coords": coords,
            "characters": [
                str(c) for c in convert_descent_to_characters([Q(x) for x in coords[:4]], T.weil_inv_f2)
            ] if len(coords) >= 4 else [],
        })

    py_ver = f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}"

    cert = {
        "schema": "ctpairing/1",
        "curve": {
            "sextuple": [str(x) for x in C.sextuple] if C.sextuple is not None else None,
            "roots_e": [str(r) for r in C.roots_e],
            "sextic_lead_raw": str(C.sextic_lead_raw),
            "sextic_y_scale": str(C.sextic_y_scale),
            "quintic_roots": [int(w) for w in C.quintic_roots],
            "quintic_scale": str(C.quintic_scale),
            "quintic_offset": str(C.quintic_offset),
            "curve_scale": str(C.curve_scale),
            "integral_sextic": [str(c) for c in C.integral_sextic],
            "has_P0": bool(C.has_P0),
            "P0_e": str(C.P0_e) if C.P0_e is not None else None,
            "P0_W": str(C.P0_W) if C.P0_W is not None else None,
            "is_diophantine_sextuple": bool(C.is_diophantine_sextuple),
            "pair_squares": int(C.pair_squares),
            "models_verified": bool(C.models_verified),
        },
        "torsion": {
            "basis": list(T.basis_labels),
            "weil_matrix": [[int(x) for x in row] for row in T.weil_matrix],
            "all_16_checked": bool(T.all_16_checked),
            "torsion_order": int(T.torsion_order) if T.torsion_order is not None else None,
            "torsion_bound_gcd": int(T.torsion_bound_gcd),
            "odd_factor": int(T.odd_factor),
            "good_prime_orders": [
                {"p": int(p), "C_Fp": int(n1), "C_Fp2": int(n2), "J_Fp": int(nj)}
                for p, n1, n2, nj in T.good_prime_orders
            ],
        },
        "selmer": {
            "dim": int(S.dim),
            "bound": int(S.bound),
            "support": [int(p) for p in S.support],
            "complete": bool(S.complete),
            "basis": basis_out,
            "torsion_order": int(T.torsion_order) if T.torsion_order is not None else None,
            "D0_nontorsion": bool(C.has_P0 and T.torsion_order == 16),
            "delta_D0_independent": bool(S.delta_D0_independent),
            "known_span_rank": int(S.known_span_rank),
            "local_witnesses": witnesses_out,
        },
        "pairing": {
            "full_basis": list(result.full_basis_labels),
            "full_matrix": [[int(x) for x in row] for row in result.full_matrix],
            "quotient_basis": list(result.quotient_basis_labels),
            "matrix": [[int(x) for x in row] for row in result.quotient_matrix],
            "rank": int(result.ct_rank),
            "support": [int(p) for p in result.support],
            "prime_contributions": prime_contribs_summary,
            "real_contribution": int(real_contrib_summary),
            "min_stability_bits": int(result.min_stability_bits),
        },
        "conclusion": {
            "dim_selmer": int(S.dim),
            "dim_j2": 4,
            "ct_rank": int(result.ct_rank),
            "rank_upper": int(result.rank_upper),
            "rank_lower": int(result.rank_lower),
            "status": result.status,
        },
        "certificate": {
            "companion_file": companion_path.name,
            "companion_sha256": companion_sha256,
            "norm_identities": norm_hashes,
            "model_hashes": model_hashes,
            "verifier_version": "1.0",
        },
        "environment": {
            "python": py_ver,
            "platform": platform.system(),
            "magma_used": False,
            "seed": int(seed),
        },
    }

    cert_path.parent.mkdir(parents=True, exist_ok=True)
    companion_path.parent.mkdir(parents=True, exist_ok=True)
    companion_path.write_bytes(companion_bytes)
    cert_path.write_text(_canonical_json(cert), encoding="utf-8")
    return cert_path, companion_path
