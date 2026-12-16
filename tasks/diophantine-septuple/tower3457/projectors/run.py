"""Recompute the primitivity conditions, exact scale identities and local products."""

from math import isqrt
from hashlib import sha256
from pathlib import Path
import json
from argparse import ArgumentParser

import check
from normalized import S, change, check_ideals
from vertical import charts, here, model, root, Residues, old, W, run, report, factors

if not __debug__:
    raise RuntimeError("Enable assertions")


def eligible(p):
    return (
        p not in old
        and all(p % q for q in range(2, isqrt(p) + 1))
        and len({w % p for w in W}) == 5
        and all(pow(model(m)[0], (p - 1) // 2, p) == 1 for m in (47, 34))
    )


def scan(n):
    use = []
    other = {}
    for p in range(3, 3600, 2):
        if not eligible(p):
            continue
        R = Residues(p, n)
        comps = {m: R.base(m) for m in charts}
        # Invertibility of the off-diagonal matrix over F_2 implies that
        # all four beta valuations are even iff all four H valuations are.
        bad = [
            (m, r % p, s, i, t[0])
            for m, L in comps.items()
            for r, s, _, hs, _ in L
            for i, t in enumerate(hs)
            if t[0] % 2
        ]
        if bad:
            other[str(p)] = list(bad[0])
        else:
            use.append(p)
    return use, other


def local(p, n):
    R = Residues(p, n)
    raw = {}
    adjusted = {}
    for m in charts:
        v = R.base(m)
        for i in range(4):
            key = f"{m}-{i}"
            raw[key] = R.project(m, i, v)
            adjusted[key] = change(R, m, i, v, raw[key])
    return raw, adjusted


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--local-only",
        action="store_true",
        help="Assume the checked projector identities and ideal tests.",
    )
    parser.add_argument(
        "--rows", type=Path, help="New JSON file for the place-by-place details"
    )
    args = parser.parse_args()
    expected = json.loads((here.parent / "data/local-products.json").read_text())
    labels = [f"{m}-{i}" for m in charts for i in range(4)]
    assert expected["labels"] == labels
    records = json.loads((here.parent / "data/projectors.json").read_text())
    assert [f"{r['m']}-{r['i']}" for r in records] == labels
    total = 0
    for m in charts:
        for i in range(4):
            path = here / f"{m}-{i}.zip"
            if not args.local_only:
                check.run(root, path)
            assert (
                sha256(path.read_bytes()).hexdigest() == expected["archives"][path.name]
            )
            rec = records[labels.index(f"{m}-{i}")]
            assert rec["projector_sha256"] == expected["archives"][path.name]
            assert (
                rec["correction_sha256"]
                == sha256(
                    (here / "corrections" / f"{m}-{i}.json").read_bytes()
                ).hexdigest()
            )
            ff = factors(m, i)
            assert rec["factors"] == len(ff)
            assert rec["by_coordinate"] == [
                sum((b >> j) & 1 for _, b, *_ in ff) for j in range(4)
            ]
            total += len(ff)
    if not args.local_only:
        print("Checked", total, "norm factors and 112 scale identities.", flush=True)
        check_ideals()
    use, other = scan(12)
    assert scan(20) == (use, other)
    assert use == expected["primes"] and other == expected["odd"]
    print(
        "Split good primes outside the previous list:",
        len(use) + len(other),
        "eligible,",
        len(other),
        "have odd valuations,",
        len(use),
        "evaluated.",
        flush=True,
    )
    details = {}
    count = negative = 0
    minus = []
    normalized = []
    summary = [
        "p,terms,negative_raw,product_raw,negative_corrected,product_corrected,inside_180"
    ]
    for p in use:
        data, corrected = local(p, 12)
        assert (data, corrected) == local(p, 20)
        info = {
            key: [len(rows), sum(int(t[-1] < 0) for t in rows)]
            for key, rows in data.items()
        }
        assert info == expected["values"][str(p)]
        shifts = {
            key: sum(t[-1] < 0 for t in items) for key, items in corrected.items()
        }
        assert shifts == expected["normalized"][str(p)]
        if sum(shifts.values()) % 2:
            normalized.append(p)
        if p not in S:
            assert all(val == 0 for val in shifts.values())
        count += sum(x for x, y in info.values())
        neg = sum(y for x, y in info.values())
        negative += neg
        if neg % 2:
            minus.append(p)
        terms = sum(len(t) for t in data.values())
        num = sum(shifts.values())
        summary.append(
            ",".join(
                map(str, [p, terms, neg, (-1) ** neg, num, (-1) ** num, int(p in S)])
            )
        )
        report(p, data)
        details[p] = {"raw": data, "corrections": corrected}
    print(
        count, "terms,", negative, "negative. Negative rational-place products:", minus
    )
    print(
        "Product over this subset only:", (-1) ** negative, ". No global pairing value."
    )
    assert summary == (here.parent / "data/local-products.csv").read_text().splitlines()
    print("After rescaling, negative products on the selected set:", normalized)
    print("Rescaled subset product:", (-1) ** len(normalized))
    a = run(563, 12, [(47, 0)])
    assert run(563, 20, [(47, 0)]) == a
    rows = a["47-0"]
    assert len(rows) == 24 and sum(q[-1] < 0 for q in rows) == 7
    report(563, a)
    if args.rows:
        with args.rows.open("x") as f:
            json.dump(details, f)


if __name__ == "__main__":
    main()
