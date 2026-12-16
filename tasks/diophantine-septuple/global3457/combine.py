"""Global descent via projection down to seven quadratic base charts."""

from dyad import *
from vertical import old
from collections import defaultdict


def read(p):
    return json.loads(Path(p).read_text())


def data(a):
    v = {}
    for f in a:
        ds = read(GP / f)
        for p, X in ds.items():
            for m, rows in X.items():
                for item in rows:
                    key = int(p), int(m), item["branch"]
                    assert key not in v
                    v[key] = item
    return v


def combine(files, alt=False, partial=False):
    total = {}
    details = {}
    rows = data(files)
    adj0 = {}
    vertical = {}
    for m in groups:
        for t, name in [(adj0, "adj"), (vertical, "good")]:
            dest = f"{name}-{m}" + ("b" if alt else "") + ".json"
            t.update(read(NOTES / dest))
    misses = []
    counts = Counter()
    evaluator = {}
    for p, m, b, I, h in NEEDS:
        k = f"{p}-{m}-{b}"
        dy = None
        norms = []
        vrow = k in vertical
        if p == 2:
            B = rows[p, m, b]
            assert I == B["basis"]
            dy = two(m, B["mask"])
            signs = [v[1] for v in dy]
            g = mu = w = []
            h = [q[0] for q in dy]
            src = "dyadic"
        else:
            if vrow:
                assert p not in old and p in S and max(h) < 2
                g = vertical[k]
                mu = adj0[k]
                mask = 0
                signs = [((q >> 1) ^ v) & z for q, v, z in zip(mu, g, h)]
                w = [(q >> 1) ^ v for q, v in zip(mu, g)]
                src = "vertical"
            else:
                B = rows.get((p, m, b))
                if B is None:
                    misses.append([p, m, b])
                    continue
                mask = B["mask"]
                g = B["classes"]
                assert B["basis"] == I
                K, r, A, z = get(
                    m, p, b, (180 if p >= 11 else 640 if p else 48000) if alt else 0
                )
                R, J, ids, sc = layout(p, A, mask)
                assert I == J
                mu = adj0[k] if not mask else adjs(m, p, r, R, ids, sc)
                w = [u ^ v for u, v in zip(mu, g)]
                signs = local(p, K, R, w, h)
                src = "support" if p in S else "auxiliary"
                if p not in S:
                    assert all(y < 2 for y in w)
                if I:
                    norms = [baseval(p, R[1])]
            if not p:
                src = "real"
        assert len(signs) == 4 and all(s in [0, 1] for s in signs)
        neg = sum(signs) % 2
        total[p] = total.get(p, 0) ^ neg
        counts[src] += 1
        details[k] = [p, m, b, src, h, g, mu, w, signs, dy, norms]
    print("counts", counts, "misses", len(misses), misses[:4], flush=True)
    a = [p for p in P if total.get(p)]
    print("sign", (-1) ** len(a), "negative", len(a), a[:28], flush=True)
    if not partial:
        assert not misses and len(details) == len(NEEDS)
        assert len(total) == 437 and len(rows) == 1065
        assert counts == dict(
            vertical=1193, auxiliary=537, support=517, dyadic=7, real=4
        )
    suffix = "partial" if partial else ("alt" if alt else "")
    (NOTES / ("contributions" + suffix + ".json")).write_text(
        json.dumps(list(details.values())) + "\n"
    )
    (NOTES / ("signs" + suffix + ".json")).write_text(
        json.dumps(total, sort_keys=True) + "\n"
    )


if __name__ == "__main__":
    combine(
        sys.argv[1:] or ["g-values.json", "g-added.json", "g-both.json"],
        os.environ.get("ALT") == "1",
        bool(os.environ.get("PART")),
    )
