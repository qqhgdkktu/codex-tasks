"""Small independent replay of the reduced Hilbert-symbol data. Python 3.10+."""

from pathlib import Path
from collections import Counter, defaultdict
import argparse, csv, io, json

here = Path(__file__).resolve().parent


def read(name):
    return json.loads((here / "data" / name).read_text())


def hs(q, u, v):
    # bit 0 is the nonsquare unit bit, bit 1 the valuation parity.
    return (
        (u & 1) * (v >> 1) + (v & 1) * (u >> 1) + (q % 4 == 3) * (u >> 1) * (v >> 1)
    ) % 2


def verify(rows):
    needs = {(p, m, b): (I, h) for p, m, b, I, h in read("needs.json")}
    assert len(needs) == len(rows) == 2258
    raw = {}
    for name in ["g-values", "g-added", "g-both"]:
        records = read(name + ".json")
        for p, a in records.items():
            for m, parts in a.items():
                for x in parts:
                    key = (int(p), int(m), x["branch"])
                    assert key not in raw
                    raw[key] = x
    assert len(raw) == 1065
    k = [1098436142069635981366428916787371, 89952294226155368346789222741307353694]
    masks = defaultdict(lambda: [0] * 4)
    count = Counter()
    tags = Counter()
    for p, m, b, kind, h, g, mu, w, s, dy, N in rows:
        key = p, m, b
        I, weight = needs.pop(key)
        count[p] += 1
        tags[kind] += 1
        if kind != "vertical":
            r = raw.pop(key)
            assert r["basis"] == I and r["classes"] == (["dyadic"] * 4 if p == 2 else g)
        if p == 2:
            assert kind == "dyadic" and len(dy) == 4 and g == mu == w == N == []
            assert h == [i for i, t, n in dy]
            assert all(
                i in range(16) and n > 18 and t == weight[i][j]
                for j, (i, t, n) in enumerate(dy)
            )
            bits = [t for _, t, _ in dy]
        else:
            assert (
                weight == h
                and all(len(z) == 4 for z in [s, g, mu, h, w])
                and dy is None
            )
            if kind == "vertical":
                assert all(x < 2 for x in h)
                assert w == [x ^ (y >> 1) for x, y in zip(g, mu)]
                bits = [u * v for u, v in zip(w, h)]
            else:
                assert w == [x ^ y for x, y in zip(g, mu)]
                if p == 0:
                    assert kind == "real"
                    bits = [u * v for u, v in zip(w, h)]
                else:
                    d = k[int(m not in [47, 50, 38])]
                    q = p * p if pow(d, (p - 1) // 2, p) == p - 1 else p
                    assert len(I) == len(N) <= 1
                    if N:
                        assert all(hs(q, N[0], x) == 0 for x in h)
                    if not I:
                        bits = [hs(q, u, v) for u, v in zip(w, h)]
                    elif N == [1]:
                        assert all(u in [0, 2] for u in w) and all(t < 2 for t in h)
                        bits = [hs(q, u, v) for u, v in zip(w, h)]
                    else:
                        assert N[0] in [2, 3] and all(u < 2 for u in w)
                        bits = [hs(q, u, v) for u, v in zip(w, h)]
        assert bits == s and len(s) == 4 and set(s) <= {0, 1}
        for j, t in enumerate(s):
            masks[p][j] += t
    assert not needs and not raw
    assert tags == dict(vertical=1193, auxiliary=537, support=517, dyadic=7, real=4)
    return [(p, count[p], *a, (-1) ** sum(a)) for p, a in sorted(masks.items())]


def csv_text(table):
    buf = io.StringIO()
    out = csv.writer(buf, lineterminator="\n")
    out.writerow(
        [
            "rational_place",
            "base_rows",
            "minus_0",
            "minus_1",
            "minus_2",
            "minus_3",
            "sign",
        ]
    )
    for p, *rest in table:
        out.writerow([p or "infinity", *rest])
    return buf.getvalue()


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--rows", type=Path, default=here / "data/contributions.json")
    opt = a.parse_args()
    rows = json.loads(opt.rows.read_text())
    t = verify(rows)
    assert len(t) == 437 and sum(v[-1] < 0 for v in t) == 222
    assert read("signs.json") == {str(v[0]): int(v[-1] < 0) for v in t}
    counts = [sum(row[2 + i] for row in t) for i in range(4)]
    assert counts == [615, 564, 592, 575]
    assert (here / "data/places.csv").read_text() == csv_text(t)
    lean = (here / "Ledger.lean").read_text()
    part = lean.split("-- BEGIN LEDGER\n")[1].split("-- END LEDGER")[0]
    assert json.loads(part) == [int(v[-1] < 0) for v in t]
    print("Reduced data:", len(rows), "base rows,", len(t), "rational places.")
    print("Negative factors by coordinate", counts, "total", sum(counts))
    print("Negative place products", sum(v[-1] < 0 for v in t), "global sign +1.")
    for j in [0, 1, 123, 1288, 2257]:
        rows[j][8][0] ^= 1
        try:
            verify(rows)
        except AssertionError:
            pass
        else:
            raise AssertionError("Modified factor accepted")
        rows[j][8][0] ^= 1
    print("Five single-bit corruptions rejected.")


if __name__ == "__main__":
    main()
