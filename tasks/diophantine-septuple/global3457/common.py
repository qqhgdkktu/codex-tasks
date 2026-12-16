from plan import *
from math import prod as intprod
from functools import reduce
from operator import xor as bxor
import time, traceback

NOTES = Path(os.environ.get("OUT", "."))
REC = Path(os.environ.get("REC", Path(__file__).resolve().parent / "factors"))
NEEDS = json.loads((NOTES / "needs.json").read_text())


@lru_cache(None)
def adj(m, i):
    return [
        (j, h, *[list(map(QQ, v)) for v in rest])
        for j, h, *rest in json.loads((REC / f"{m}-{i}.json").read_text())
    ]


def layout(p, A, mask=0):
    if p:
        R, I, ids, sc = basis(A)
    else:
        K = A[0].parent()
        R, I, ids, sc = [K.one()], [], [0] * 16, [K.one()]
        for a in A:
            b = a.sqrt()
            sc.extend([t * b for t in sc])
    assert not any(mask >> i & 1 for i in I)
    return (
        R,
        I,
        ids,
        [-v if (s & mask).bit_count() % 2 else v for s, v in enumerate(sc)],
    )


def term(r, R, ids, sc, j, h, A, B, C, D):
    X = [
        (A[0] + A[1] * r),
        (B[0] + B[1] * r) * sc[j],
        (C[0] + C[1] * r) * sc[h],
        (D[0] + D[1] * r) * sc[j] * sc[h] * R[ids[j] & ids[h]],
    ]
    Z = [r.parent().zero() for _ in R]
    for b, x in zip([0, ids[j], ids[h], ids[h] ^ ids[j]], X):
        Z[b] += x
    return Z


def reps(m, i, p, r, R, ids, sc):
    # Return local class of a comparison constant, except at 2 where return the product.
    sig = 0
    if p == 2:
        X = [r.parent().one()] + [r.parent().zero()] * (len(R) - 1)
    for z in adj(m, i):
        a = term(r, R, ids, sc, *z)
        if p == 2:
            X = mult(X, a, R)
        elif p:
            sig ^= oddclass(a, R)
        else:
            sig ^= baseval(p, a[0])
    return X if p == 2 else sig


def hbit(z, x, q):
    return ((z >> 1) * ((x & 1) ^ q * (x >> 1)) ^ (z & 1) * (x >> 1)) & 1


def local(p, K, R, g, h):
    if p == 0:
        return [a & b for a, b in zip(g, h)]
    assert p > 2 and len(R) <= 2
    q = int(K.residue_field().order() % 4 == 3)
    if len(R) == 1:
        return [hbit(a, b, q) for a, b in zip(g, h)]
    # Odd unramified quadratic extension: only valuation is detectable.
    if not R[1].valuation() % 2:
        assert all(x < 2 for x in h)
        assert all(not x & 1 for x in g), (p, g, h)
        return [b * (a >> 1) for a, b in zip(g, h)]
    # Ramified: restriction kills the radical, leaving nonsquare unit bit.
    assert all(x < 2 for x in g), (p, g, h)
    assert not any(hbit(x, baseval(p, R[1]), q) for x in h)
    return [a * (b >> 1) for a, b in zip(g, h)]


def adjs(m, p, r, R, ids, sc):
    return [reps(m, i, p, r, R, ids, sc) for i in range(4)]


def realodd(p, m, b, I, h, mask=0, prec=0):
    K, r, A, z = get(m, p, b, prec)
    R, ii, ids, sc = layout(p, A, mask)
    assert I == ii
    y = adjs(m, p, r, R, ids, sc)
    return y


def precalc(ms, alt=0):
    out = {}
    start = time.monotonic()
    for m in ms:
        dest = NOTES / f"adj-{m}{'b' if alt else ''}.json"
        for p, mm, b, I, h in NEEDS:
            if mm != m or p == 2:
                continue
            try:
                y = realodd(
                    p,
                    m,
                    b,
                    I,
                    h,
                    0,
                    (180 if p >= 11 else 640 if p else 48000) if alt else 0,
                )
            except Exception as ex:
                print("FAIL", p, m, b, I, flush=True)
                raise
            out[f"{p}-{m}-{b}"] = y
        dest.write_text(
            json.dumps({k: v for k, v in out.items() if k.split("-")[1] == str(m)})
        )
        print("adj", m, len(out), round(time.monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    precalc(list(map(int, sys.argv[1:])), int(os.environ.get("ALT", "0")))
