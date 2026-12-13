"""Generate reduced models for the 96 classes outside the known subspace."""

import hashlib
import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

from prepare_cover import encode


def main(base, out):
    sys.path.insert(0, str(base / "generator"))
    sys.path.insert(0, str(base / "generator" / "vendor"))
    from ctpairing import certify, kummer
    from rebuild import co, curve, p

    crt = json.loads((base / "certificates" / "fast_cert.json").read_text())
    C = curve.CurveModel.from_sextuple(crt["curve"]["sextuple"])
    B = crt["selmer"]["basis"]
    assert [r["label"] for r in B] == ["T1", "T2", "T3", "T4", "D0", "eps_1", "eps_2"]
    labels = [int(t) for t in crt["selmer"]["support"] if int(t) > 1]

    def reduce(x):
        a = x.numerator * x.denominator
        k = abs(a)
        y = -1 if a < 0 else 1
        for ell in labels:
            assert k
            while k % ell == 0:
                k //= ell
                y = y // ell if y % ell == 0 else y * ell
        assert k == 1, k
        return Q(y)

    basis = [tuple(reduce(Q(x)) for x in b["coords"]) for b in B]
    seen = set()
    rows = []
    for mask in range(128):
        cls = tuple(
            reduce(
                math.prod(
                    (b[j] for i, b in enumerate(basis) if mask >> i & 1), start=Q(1)
                )
            )
            for j in range(5)
        )
        assert cls not in seen
        seen.add(cls)
        if mask < 32:
            continue
        name = f"m{mask:03d}"
        p.setrand(1)
        M = co.build_cover_model(C, cls)
        K = kummer.build_kummer(C, M)
        d = {
            "mask": mask,
            "left_class": list(map(str, cls)),
            "epsilon_model": {
                "lambda": str(M.lam),
                "coefficients": list(map(str, M.coefficients)),
            },
            "kummer_fk_scale": str(K.fk_scale),
            "kummer_terms": certify.p4_to_terms(K.F_K),
            "odd_product_terms": [
                certify.p4_to_terms(K.N[i][j]) for i in range(6) for j in range(6)
            ],
        }
        encode(d, name, out)
        (out / (name + ".json")).write_text(json.dumps(d, sort_keys=True) + "\n")
        rows.append(
            {
                k: d[k]
                for k in ("mask", "left_class", "epsilon_model", "kummer_fk_scale")
            }
            | {
                "input_sha256": hashlib.sha256(
                    (out / (name + ".in")).read_bytes()
                ).hexdigest()
            }
        )
        (out / "manifest.json").write_text(
            json.dumps(rows, sort_keys=True, indent=1) + "\n"
        )
    assert len(rows) == 96 and len(seen) == 128


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main(*map(Path, sys.argv[1:]))
