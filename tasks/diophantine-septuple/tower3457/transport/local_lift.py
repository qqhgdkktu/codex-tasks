"""Find a common point of the relative lift at each of the 77 support places.
Use through run.py, which supplies the inputs in a temporary directory.
"""

import itertools
import json
import os
from pathlib import Path

import functions as fn
import localpoints as lp
from direct import direct
from localpoints import U, W, check, div2, nrm, zero
from pairing import small
from sage.all import ZZ, prod
from shift import install
from special import dyadic, realpoints

six = Path(os.environ["T"]) / "sixteen3457/data"
sol = json.loads((six / "solution.json").read_text())["coeff"]
norms = json.loads(Path("norm.json").read_text())
s1 = sum(W)
s2 = lp.f3
s3 = sum(prod(a) for a in itertools.combinations(W, 3))


def tangent(R):
    """Tangent cubic doubling and all five signed roots of the double."""
    b, c, u, v = R
    p = b - s1
    q = s2 + b * p - c
    z = -s3 - u * u + b * q - c * p
    l, m = div2(b * b - c + b * p + q, z - c * (b + p), 2 * u, 2 * v, b, c)
    a = m - b * l
    t = u + c * l - b * m
    r = v + c * m
    bb = -(2 * l * a - 1) / (l * l) - 2 * b
    cc = (a * a + 2 * l * t + s1) / (l * l) - 2 * c - b * b - 2 * b * bb
    uu = -(l * (bb * bb - cc) + a * bb + t)
    vv = -(r - (l * bb + a) * cc)
    Y = (bb, cc, uu, vv)
    check(Y)
    beta = [(((l * w + a) * w + t) * w + r) / (l * U(R, w)) for w in W]
    assert zero(prod(beta) - nrm(Y)) and all(
        zero(z * z - U(Y, w)) for w, z in zip(W, beta)
    )
    return Y, beta


def lam(l, i, r):
    k = 4 * l + i
    return (ZZ(norms[k][1]) + ZZ(norms[k][2]) * r) * ZZ(norms[k][4]) * ZZ(sol[k])


def ev(pt, i, p, full=False):
    l, r, _, _ = pt
    a = (direct if full else fn.evaluate)(pt, i, real=not p) / lam(l, i, r)
    assert a.precision_relative() > 10 if p else not a.contains_zero()
    return a


def issq(a, p):
    return a.is_square() if p else a > 0


def reps(p, F):
    return lp.reps(p, F) if p else W[:4]


def getrep(p, F, pts):
    # One split chart suffices except at 2 where two quadratic kernels intersect trivially.
    v = pts if p == 2 else pts[:1]
    assert p in [0, 2] or pts[0][1].parent().degree() == 1
    row = [[ev(t, i, p) for i in range(4)] for t in v]
    if p != 2:
        return lp.basispts(F, p, row[0], reps(p, F))
    ar = []
    for c in zip(*row):
        u = [
            zz
            for zz in [1, -1, 5, -5, 2, -2, 10, -10]
            if all(y and (y / zz).is_square() for y in c)
        ]
        assert len(u) == 1
        ar.append(ZZ(u[0]))
    return lp.basispts(F, p, ar, reps(p, F))


def pts0(p):
    if not p:
        return realpoints(7200)
    if p == 2:
        return dyadic(760)
    return lp.oddpoint(p, 260 if p < 17 else 154)


def shifted(p, pick=None, extra=50):
    """Add the double of the same local divisor in every chart."""
    pts = pts0(p)
    F = pts[0][1].parent()
    if p == 2:
        F = F.base_ring()
    rep = getrep(p, F, pts) if pick is None else list(map(ZZ, pick))
    if not rep:
        return rep, pts
    pp = lp.shiftpts(p, F, rep)
    s = lp.points(p, F, extra)
    a = next(s)
    b = next(s)
    assert all(not zero(x - z) for x, _ in pp for z, _ in [a, b])
    R = lp.addpts([a, b] + pp + [a, b])
    H, eta = tangent(R)
    out = []
    for l, r, Y, z in pts:
        G, Z = lp.trans(Y, z, H, eta)
        lp.test(G, Z, lp.alpha_at(l, r))
        out.append((l, r, G, Z))
    return rep, out


def run(p, pick=None, allcharts=True):
    rep, pts = shifted(p, pick)
    count = 0
    least = 10**8
    for t in pts if allcharts else pts[:1]:
        l = t[0]
        for i in range(4):
            a = ev(t, i, p, True)
            assert issq(a, p), (p, l, i)
            if p:
                least = min(least, int(a.precision_relative()))
            count += 1
    print(
        "ok", int(p), len(rep), count, "precision", least if p else "real", flush=True
    )
    return list(map(int, rep)), count


if __name__ == "__main__":
    install()
    out = {}
    for p in [0] + small:
        out[str(p)] = run(p)
    total = sum(v[1] for v in out.values())
    assert len(out) == 77 and total == 1084
    print("Direct square checks:", total, "at", len(out), "places.")
    Path("lift.json").write_text(json.dumps(out))
