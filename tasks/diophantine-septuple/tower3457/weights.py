"""Local square classes of the actual 32-degree weights at the 77 previous places."""

from sage.all import ZZ, QQ, Qp, RealIntervalField, prod
from pathlib import Path
import json, sys, os
from zipfile import ZipFile
from hashlib import sha256
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")
here = Path(__file__).resolve().parent
root = here.parent
sys.path[:0] = [str(root / z) for z in ("mixed3457", "sixteen3457", "higher3457")]
from localpoints import dual, alpha_at, d, e
from rational import row
from pairing import small

data = here / "data"
midnorm = json.loads((root / "sixteen3457/data/midnorm.json").read_text())
hashes = json.loads((data / "expanded-sha256.json").read_text())


def mult(x, y, R):
    z = [x[0].parent().zero() for _ in x]
    for i, xi in enumerate(x):
        for j, yj in enumerate(y):
            z[i ^ j] += xi * yj * R[i & j]
    return z


def norm(x, R):
    n = len(x) // 2
    return [a - R[n] * b for a, b in zip(mult(x[:n], x[:n], R), mult(x[n:], x[n:], R))]


def inverse(x, R):
    if len(x) == 1:
        return [1 / x[0]]
    n = len(x) // 2
    q = inverse(norm(x, R), R)
    return mult(x[:n], q, R) + [-v for v in mult(x[n:], q, R)]


def dyroot(x, R):
    # All fields are of characteristic zero. Only decide with certified nonzero digits.
    if len(x) == 1:
        assert x[0] and x[0].precision_relative() > 20
        return [x[0].sqrt()] if x[0].is_square() else None
    n = len(x) // 2
    u = dyroot(norm(x, R), R)
    if u is None:
        return
    for s in [1, -1]:
        k = [(a + s * b) / 2 for a, b in zip(x[:n], u)]
        assert any(k), "undecided half in dyadic recursion"
        v = dyroot(k, R)
        if v is not None:
            w = [z / 2 for z in mult(x[n:], inverse(v, R), R)]
            out = v + w
            assert mult(out, out, R) == x
            return out
    assert any(x[n:]), "degenerate branch"


def basis(aa):
    K = aa[0].parent()
    R = [K.one()]
    idx = []
    for j, x in enumerate(aa):
        for r in R:
            if (x / r).is_square():
                break
        else:
            R += [v * x for v in R]
            idx.append(j)
    ids = [0]
    scales = [K.one()]
    for x in aa:
        code = next(i for i, v in enumerate(R) if (x / v).is_square())
        t = (x / R[code]).sqrt()
        assert t * t * R[code] == x
        scales += [w * t * R[i & code] for i, w in zip(ids, scales)]
        ids += [i ^ code for i in ids]
    return R, idx, ids, scales


def oddclass(x, R):
    # Transform the extension basis to (1,sqrt(unit)) and a uniformizer.
    k = x[0].parent()
    P = k.uniformizer()
    if len(x) == 1:
        assert x[0] and x[0].precision_relative() > 10
        return int(not x[0].unit_part().is_square()) + 2 * int(x[0].valuation() % 2)
    vu = [r.valuation() for r in R]
    ev = next((i for i in range(1, len(x)) if not vu[i] % 2), 0)
    od = next((i for i in range(1, len(x)) if vu[i] % 2), 0)
    assert (2 if ev else 1) * (2 if od else 1) == len(x)
    unit = R[ev] / P ** vu[ev]
    assert not ev or not unit.is_square()
    data = []
    bounds = []
    for j in [0, od] if od else [0]:
        g = x[j] * P ** (vu[j] // 2)
        h = x[j ^ ev] / R[j & ev] * P ** (vu[j] // 2 + vu[ev] // 2) if ev else k.zero()
        bounds.append(
            (2 if od else 1) * min(g.precision_absolute(), h.precision_absolute())
            + int(bool(j))
        )
        if not (g or h):
            continue
        v = min(g.valuation(), h.valuation())
        if ev:
            # In residue degree two the norm detects nonsquare units.
            N = g * g - unit * h * h
            assert N.valuation() == 2 * v and N.precision_relative() > 10
            nonsquare = int(not N.unit_part().is_square())
        else:
            # Residue degree one.  The uniformizer upstairs is sqrt(R[od])
            # divided by pi**floor(v(R[od])/2).  Removing its 2*v power
            # also divides the leading coefficient by unit(R[od])**v.
            assert od and g and g.precision_relative() > 10
            nonsquare = int(not g.unit_part().is_square()) ^ (
                int(v % 2) * int(not R[od].unit_part().is_square())
            )
        data.append(((2 if od else 1) * v + int(bool(j)), nonsquare))
    v, u = min(data)
    assert min(bounds) > v + 5
    return u + 2 * int(v % 2)


def signclasses(l, m, p, weights, mid, prec):
    k = (d, e)[l]
    if p:
        F = Qp(p, prec if p == 2 else (90 if p >= 11 else 200) + (prec - 600) // 3)
        K, g = dual(p, F, k)
    else:
        K = F = RealIntervalField(prec)
        g = K(k).sqrt()
    rows = []
    for root in [g, -g] if K == F else [g]:

        def ev(z):
            return z[0] + root * z[1]

        A = [y * x for y, x in zip(alpha_at(l, root), row(m))][:4]
        if not p:
            assert not any(t.contains_zero() for t in A)
            if any(t < 0 for t in A):
                rows.append(dict(complex=True, places=8))
                continue
            R = [K.one()]
            idx = []
            ids = [0] * 16
            scales = [
                prod([a.sqrt() for j, a in enumerate(A) if s >> j & 1], K.one())
                for s in range(16)
            ]
        else:
            R, idx, ids, scales = basis(A)
        cols = [[ev(co) * s for co, s in zip(L, scales)] for L in weights]
        # Verify the norm square class of each lift in K.
        tests = [1] * 4
        signs = []
        for mask in range(16):
            if any(mask >> i & 1 for i in idx):
                continue
            val = []
            for j, col in enumerate(cols):
                L = [K.zero()] * len(R)
                for i, cc in enumerate(col):
                    L[ids[i]] += (-1) ** ((i & mask).bit_count()) * cc
                val.append(L)
                U = L
                while len(U) > 1:
                    U = norm(U, R)
                tests[j] *= U[0]
            if p == 2:
                chars = []
                for i in range(4):
                    f, h, s = [val[j] for j in range(4) if j != i]
                    v = mult(mult(f, h, R), s, R)
                    chars.append(int(dyroot(v, R) is None))
            else:
                if not p:
                    assert not any(x[0].contains_zero() for x in val)
                    classes = [int(x[0] < 0) for x in val]
                else:
                    classes = [oddclass(x, R) for x in val]
                allfour = classes[0] ^ classes[1] ^ classes[2] ^ classes[3]
                chars = [allfour ^ v for v in classes]
            signs.append([mask, chars])
        assert len(signs) * len(R) == 16
        for z, g0 in zip(tests, mid):
            s = z / ev(g0)
            if p:
                assert s.precision_relative() > 15 and s.is_square()
            else:
                assert s > 0
        rows.append(dict(basis=idx, characters=signs))
    return rows


def run(m, prec=600):
    group = next(z for z in midnorm["charts"] if z["m"] == m)
    mid = [[QQ(g["x"]), QQ(g["y"])] for g in group["items"]]
    allz = []
    with ZipFile(data / "expanded.zip") as ar:
        for j in range(4):
            name = f"{m}-{j}.json"
            buf = ar.read(name)
            assert sha256(buf).hexdigest() == hashes[name]
            allz.append(json.loads(buf))
    weights = [[tuple(map(QQ, h)) for h in z["lift"]] for z in allz]
    out = {}
    for p in [0] + sorted(small):
        rows = signclasses(
            group["l"], m, p, weights, mid, prec if p else 160000 + (prec - 600) * 40
        )
        out[str(p)] = rows

    return out


def counts(out):
    stats = Counter()
    for p, rows in out.items():
        for rec in rows:
            if rec.get("complex"):
                stats["complex"] += rec["places"]
                stats["square"] += 4 * rec["places"]
                continue
            for _, lst in rec["characters"]:
                stats["square"] += lst.count(0)
                stats["other"] += 4 - lst.count(0)
                stats["all4"] += int(not any(lst))
                stats["places"] += 1
                if p == "2":
                    stats["dyadic"] += 1
    assert (stats["places"] + stats["complex"]) * 4 == stats["square"] + stats["other"]
    return stats


if __name__ == "__main__":
    total = Counter()
    for group in midnorm["charts"]:
        m = group["m"]
        aa = run(m)
        bb = run(m, 780)
        assert len(aa) == 77
        assert aa == bb, m
        assert aa == json.loads((data / "weights" / f"{m}.json").read_text()), m
        stats = counts(aa)
        total.update(stats)
        print(m, dict(stats), flush=True)
        if os.environ.get("WEIGHTS_OUT"):
            dest = Path(os.environ["WEIGHTS_OUT"])
            (dest / f"{m}.json").write_text(json.dumps(aa, sort_keys=True) + "\n")
    print("Both precision runs agree.", dict(total))
