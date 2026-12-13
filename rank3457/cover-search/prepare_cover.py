"""Write the two supplied models and construct the missing second class."""

import itertools
import json
import math
import sys
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


def encode(d, name, out):
    pol = [d["kummer_terms"]] + [d["odd_product_terms"][7 * i] for i in range(6)]
    for p in pol:
        assert all(sum(a) == 4 for a, _ in p)
    f = {}
    for k, p in enumerate(pol):
        den = math.lcm(*(Q(c).denominator for _, c in p))
        for a, c in p:
            v = Q(c) * den**2
            assert v.denominator == 1
            f.setdefault(tuple(a), [0] * 7)[k] = v.numerator
    assert len(f) <= 35
    with (out / (name + ".in")).open("w") as stream:
        print(len(f), file=stream)
        for t in sorted(f):
            print(*t, *f[t], file=stream)
    print(
        name,
        len(f),
        max(abs(v[0]).bit_length() for v in f.values()),
        "bits",
        sha256((out / (name + ".in")).read_bytes()).hexdigest(),
    )


def square(t):
    return (
        t > 0
        and math.isqrt(t.numerator) ** 2 == t.numerator
        and math.isqrt(t.denominator) ** 2 == t.denominator
    )


def main(base, out):
    pairs = []
    for name in ("fast", "reverse"):
        main = json.loads((base / "certificates" / (name + "_cert.json")).read_text())
        data = (base / "certificates" / (name + "_cert_data.json")).read_bytes()
        assert sha256(data).hexdigest() == main["certificate"]["companion_sha256"]
        d = json.loads(data)["left_blocks"][0]
        assert d["left_label"] == "eps_1"
        b = main["selmer"]["basis"]
        assert d["left_class"] == b[5]["coords"]
        pairs.append((main, b))
        encode(d, name, out)
    (master, a), (mirror, b) = pairs
    assert master["curve"]["sextuple"] == mirror["curve"]["sextuple"][::-1]
    aa = [tuple(map(Q, r["coords"])) for r in a]
    for index in (5, 6):
        v = (Q(1), *map(Q, b[index]["coords"][::-1]))
        lifts = [y / v[-1] for y in v[:-1]]
        choices = [
            t
            for t in itertools.product((0, 1), repeat=7)
            if all(
                square(lifts[j] * math.prod(r[j] for r, k in zip(aa, t) if k))
                for j in range(5)
            )
        ]
        assert choices == [tuple(int(i == index) for i in range(7))]
        print("reverse", b[index]["label"], "maps to", choices)
    sys.path.insert(0, str(base / "generator"))
    sys.path.insert(0, str(base / "generator" / "vendor"))
    from ctpairing import certify, kummer
    from rebuild import co, curve

    C = curve.CurveModel.from_sextuple(master["curve"]["sextuple"])
    eps2 = aa[6]
    M = co.build_cover_model(C, eps2)
    print("eps2 model", M.lam, flush=True)
    K = kummer.build_kummer(C, M)
    d = {
        "left_label": "eps_2",
        "left_class": list(map(str, eps2)),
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
    (out / "eps2.json").write_text(json.dumps(d, sort_keys=True) + "\n")
    encode(d, "eps2", out)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main(*map(Path, sys.argv[1:]))
