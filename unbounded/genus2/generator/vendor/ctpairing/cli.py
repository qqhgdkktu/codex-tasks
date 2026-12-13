"""Command-line interface for ctpairing: `run`, `verify`, `selftest`."""

from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import List, Optional, Sequence

from .arith import Q
from .certify import write_certificate
from .curve import CurveModel
from .descent import compute_selmer
from .matrix import compute_pairing_matrix
from .torsion import compute_torsion_data


def _load_input(args: argparse.Namespace) -> CurveModel:
    if args.input:
        data = json.loads(Path(args.input).read_text(encoding="utf-8"))
        if "entries" in data and data["entries"] is not None:
            return CurveModel.from_sextuple(data["entries"])
        if "sextuple" in data and data["sextuple"] is not None:
            return CurveModel.from_sextuple(data["sextuple"])
        if "roots_e" in data:
            return CurveModel.from_sextic(data["roots_e"], lead=data.get("lead", 1), P0_e=data.get("P0_e"))
        raise ValueError("Input JSON must contain 'entries'/'sextuple' or 'roots_e'")
    if args.sextuple:
        parts = [p.strip() for p in args.sextuple.replace(",", " ").split() if p.strip()]
        return CurveModel.from_sextuple(parts)
    if args.sextic_roots:
        parts = [p.strip() for p in args.sextic_roots.replace(",", " ").split() if p.strip()]
        return CurveModel.from_sextic(parts, lead=args.lead)
    raise ValueError("Specify --input, --sextuple, or --sextic-roots")


def cmd_run(args: argparse.Namespace) -> int:
    t0 = time.monotonic()
    try:
        curve = _load_input(args)
        torsion = compute_torsion_data(curve)
        selmer = compute_selmer(curve, seed=args.seed)
        if not selmer.complete:
            raise RuntimeError("Incomplete 2-Selmer local images")

        override_res = None
        if args.input:
            data = json.loads(Path(args.input).read_text(encoding="utf-8"))
            if "residual_classes" in data and data["residual_classes"]:
                override_res = [
                    (f"eps_{i+1}", [int(Q(x)) for x in cls[:5]])
                    for i, cls in enumerate(data["residual_classes"])
                ]

        override_primes = None
        if args.drop_prime is not None:
            # Used by A2 test: first compute normally or drop prime from derived support
            pass

        result = compute_pairing_matrix(
            curve=curve,
            torsion=torsion,
            selmer=selmer,
            override_residuals=override_res,
            prec_bits_real=args.real_bits,
            min_margin_bits=args.min_margin,
            compute_all_rows=args.all_rows,
        )

        out_path = Path(args.out) if args.out else Path("cert.json")
        cert_p, comp_p = write_certificate(result, out_path, seed=args.seed)
        elapsed = round(time.monotonic() - t0, 2)
        ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

        exit_code = 2 if result.status == "NO_INFORMATION" else (3 if result.status in ("TORSION_UNRESOLVED", "CONTRADICTION") else 0)
        summary = {
            "status": result.status,
            "dim_selmer": result.selmer.dim,
            "bound": result.selmer.bound,
            "torsion_order": result.torsion.torsion_order,
            "ct_rank": result.ct_rank,
            "rank_upper": result.rank_upper,
            "rank_lower": result.rank_lower,
            "quotient_basis": result.quotient_basis_labels,
            "quotient_matrix": result.quotient_matrix,
            "support": result.support,
            "min_stability_bits": result.min_stability_bits,
            "certificate": str(cert_p),
            "companion": str(comp_p),
            "seconds": elapsed,
            "utc": ts,
        }
        if args.json:
            print(json.dumps(summary, sort_keys=True, indent=2))
        else:
            print(
                f"STATUS={result.status} dim_Sel2={result.selmer.dim} torsion={result.torsion.torsion_order} "
                f"ct_rank={result.ct_rank} rank_upper={result.rank_upper} support={len(result.support)} "
                f"min_margin={result.min_stability_bits} elapsed={elapsed}s utc={ts}"
            )
            print(f"Certificate: {cert_p} (companion: {comp_p})")
        return exit_code
    except Exception as ex:
        if args.json:
            print(json.dumps({"ok": False, "error": str(ex), "exit_code": 3}, sort_keys=True, indent=2))
        else:
            print(f"REFUSED: {ex}", file=sys.stderr)
        return 3


def cmd_verify(args: argparse.Namespace) -> int:
    # Import stdlib-only verifier directly from sibling verify.py
    root = Path(__file__).resolve().parent.parent
    sys.path.insert(0, str(root))
    import verify as verifier_mod
    code, report = verifier_mod.verify_certificate(Path(args.cert), verbose=not args.json)
    if args.json:
        print(json.dumps(report, sort_keys=True, indent=2))
    return code


def cmd_selftest(args: argparse.Namespace) -> int:
    from .torsion import verify_double_conversion, weil_pairing_matrix
    checks = 0
    failures = 0

    def chk(cond: bool, msg: str) -> None:
        nonlocal checks, failures
        checks += 1
        if not cond:
            failures += 1
            print(f"FAIL: {msg}", file=sys.stderr)

    # Row 25 M1 self-test (fast < 1s)
    entries = ["-969/8", "-392/19", "-2958/931", "-1368/2401", "-2139/7448", "-11/152"]
    C = CurveModel.from_sextuple(entries)
    chk(C.models_verified and C.pair_squares == 15, "row 25 curve model")
    chk(C.quintic_roots == [0, -656597708, -5102885580, -32557687500, -75559781250], "row 25 quintic roots")
    T = compute_torsion_data(C)
    chk(T.torsion_order == 16 and T.all_16_checked, "row 25 torsion order 16")
    S = compute_selmer(C)
    chk(S.dim == 7 and S.bound == 3 and S.complete, "row 25 2-Selmer dim 7")
    chk(verify_double_conversion([Q(-71706), Q(-2146), Q(-357), Q(-21090)], T.weil_inv_f2), "basis double-conversion")

    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    if args.json:
        print(json.dumps({"ok": failures == 0, "checks": checks, "failures": failures, "utc": ts}, sort_keys=True, indent=2))
    else:
        print(f"selftest: checks: {checks}, failures: {failures}  utc={ts}")
    return 0 if failures == 0 else 4


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(prog="ctpairing", description="Magma-free Cassels-Tate pairing kit for split genus-2 Jacobians.")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_run = sub.add_parser("run", help="Compute Cassels-Tate pairing and emit certificate")
    p_run.add_argument("--input", help="Path to curve input JSON")
    p_run.add_argument("--sextuple", help="Six rational entries x_1..x_6")
    p_run.add_argument("--sextic-roots", help="Six rational roots e_1..e_6")
    p_run.add_argument("--lead", default="1", help="Leading coefficient for --sextic-roots")
    p_run.add_argument("--out", default="cert.json", help="Output certificate JSON path")
    p_run.add_argument("--real-bits", type=int, default=1024, help="Real-place interval precision in bits")
    p_run.add_argument("--min-margin", type=int, default=32, help="Minimum p-adic stability margin in bits")
    p_run.add_argument("--seed", type=int, default=1, help="Deterministic RNG seed for local descent sampling")
    p_run.add_argument("--all-rows", action="store_true", help="Compute all residual rows independently")
    p_run.add_argument("--drop-prime", type=int, default=None, help="Testing only: omit a prime")
    p_run.add_argument("--json", action="store_true", help="Emit JSON output")
    p_run.set_defaults(func=cmd_run)

    p_ver = sub.add_parser("verify", help="Verify a ctpairing/1 certificate (stdlib-only)")
    p_ver.add_argument("cert", help="Path to cert.json")
    p_ver.add_argument("--json", action="store_true", help="Emit JSON output")
    p_ver.set_defaults(func=cmd_verify)

    p_st = sub.add_parser("selftest", help="Run fast built-in self-test")
    p_st.add_argument("--json", action="store_true", help="Emit JSON output")
    p_st.set_defaults(func=cmd_selftest)

    args = ap.parse_args(argv)
    return int(args.func(args))
