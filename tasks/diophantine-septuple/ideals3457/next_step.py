"""Form exact targets for the next pair of quadratic norm products over R."""

import hashlib
import json
import sys

from octic import HERE, model
from sage.all import QQ, ZZ, QuadraticField

from obstruction import octics

if not __debug__:
    raise SystemExit("Enable assertions.")


def multipliers(i, j, data):
    d, a, _, _ = model(i)
    K = QuadraticField(ZZ(d), "r")

    def key(c):
        return QQ(c[0]) + K.gen() * QQ(c[1])

    rad = key(a[1])

    def times(v, w):
        return v[0] * w[0] + rad * v[1] * w[1], v[0] * w[1] + v[1] * w[0]

    def plus(v, w):
        return v[0] + w[0], v[1] + w[1]

    def minus(v, w):
        return v[0] - w[0], v[1] - w[1]

    def scale(u, v):
        return u * v[0], u * v[1]

    def sq(w):
        return times(w, w)

    def coords(v):
        return [[str(t) for t in s] for s in v]

    t = tuple(map(key, data[f"{i}-{j}-0"][0]))
    vs = {h: tuple(map(key, octics[4 * i + j][str(h)])) for h in (0, 2, 3)}
    A, B = vs[0][:2], vs[0][2:]
    target = times(t, A), times(t, B)
    ans = {}
    for h in (2, 3):
        C, D = vs[h][:2], vs[h][2:]
        Q = plus(A, C)
        z = scale(2, times(t, Q))
        assert any(z)
        # N_(M0 Mh / M0) of t*(V0+Vh) is z times W0.
        x = times(t, Q)
        y = times(t, B)
        lhs = minus(
            plus(sq(x), scale(key(a[0]), sq(y))), scale(key(a[h]), sq(times(t, D)))
        )
        assert lhs == times(z, target[0]) and scale(2, times(x, y)) == times(
            z, target[1]
        )
        ans[h] = coords(z)
    return ans


def main():
    data = json.loads((HERE / "corrected.json").read_text())
    out = {
        f"{i}-{j}-{h}": c
        for i in range(13)
        for j in range(4)
        for h, c in multipliers(i, j, data).items()
    }
    assert len(out) == 104
    print("Nonzero right sides for degree-16 lifts", len(out))
    print(
        "SHA256 of compact JSON",
        hashlib.sha256(
            json.dumps(out, separators=(",", ":"), sort_keys=True).encode()
        ).hexdigest(),
    )
    if sys.argv[1:]:
        assert sys.argv[1:] == ["--export"]
        with open("next-targets.json", "x") as f:
            json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
