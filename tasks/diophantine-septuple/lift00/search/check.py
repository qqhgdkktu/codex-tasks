"""Verify 0--0 certificates without Sage or any local-symbol computation."""

import json
import os
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

if not __debug__:
    raise SystemExit("Assertions required")
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)
try:
    from gmpy2 import mpq as Q
except ImportError:
    from fractions import Fraction as Q
task = Path(os.environ["T"])
out = Path.cwd()


def read(name):
    return json.loads(Path(name).read_text())


def decode(g):
    return tuple(Q(y) for x in g for y in x)


def encode(g):
    return [[str(x), str(y)] for x, y in zip(g[::2], g[1::2])]


with ZipFile(task / "upper3457/models-0.zip") as arc:
    model = json.loads(arc.read("0-2.json"))
assert read(task / "upper3457/selection.json")["fields"][0] == [0, 2, 0]
d = Q(model["d"])
b, a, r2, r3 = [tuple(map(Q, t)) for t in model["a"]]
root = task / "ideals3457"
orig = read(root / "octic.json")[0]
t = decode(read(root / "corrected.json")["0-0-0"][0])
V = {h: decode(orig[str(h)]) for h in (0, 2, 3)}
z = Q(0)


def pad(x, n):
    assert len(x) <= n
    return x + (z,) * (n - len(x))


def plus(x, y):
    assert len(x) == len(y)
    return tuple(a + b for a, b in zip(x, y))


def scale(x, u):
    return tuple(a * u for a in x)


def minus(x, y):
    return plus(x, scale(y, -1))


def times(x, y):
    assert len(x) == len(y)
    n = len(x)
    if n == 1:
        return (x[0] * y[0],)
    if not any(x) or not any(y):
        return (z,) * n
    m = n // 2
    p = times(x[:m], y[:m])
    q = times(x[m:], y[m:])
    j = times(plus(x[:m], x[m:]), plus(y[:m], y[m:]))
    return plus(p, times(pad(rads[n], m), q)) + minus(j, plus(p, q))


def conjugate(x):
    m = len(x) // 2
    return x[:m] + scale(x[m:], -1)


def norm(x):
    n = len(x)
    m = n // 2
    return minus(times(x[:m], x[:m]), times(pad(rads[n], m), times(x[m:], x[m:])))


def inverse(x):
    if len(x) == 1:
        return (Q(1) / x[0],)
    return times(conjugate(x), pad(inverse(norm(x)), len(x)))


def save(name, x):
    data = (json.dumps(encode(x), separators=(",", ":")) + "\n").encode()
    file = out / name
    if file.exists():
        assert file.read_bytes() == data
    else:
        file.write_bytes(data)
    print(name, len(data), "bytes", sha256(data).hexdigest(), flush=True)


def verify(h):
    r = r2 if h == 2 else r3
    rads[16] = r
    P, Qh = [decode(g) for g in read(out / f"pq{h}.json")]
    X, Y = [decode(g) for g in read(out / f"P{h}.json")]
    Z, D = [decode(g) for g in read(out / f"Q{h}.json")]
    A, B = V[0][:4], V[0][4:]
    H, F = V[h][:4], V[h][4:]
    c = scale(times(t, plus(A, H)), 2)
    assert any(c) and times(P, Qh) == c
    assert minus(times(X, X), times(pad(r, 4), times(Y, Y))) == P
    assert minus(times(Z, Z), times(pad(times(b, r), 4), times(D, D))) == Qh
    print(h, "product and both exact quadratic norms verified", flush=True)
    U = times(pad(t, 16), plus(A, H) + B + F + (z,) * 4)
    div = times(pad(X, 8) + pad(Y, 8), pad(Z, 12) + D)
    assert norm(div) == pad(c, 8)
    U = times(times(U, conjugate(div)), pad(inverse(c), 16))
    assert norm(U) == W
    save(f"U{h}.json", U)
    print(h, "N(Lh/M0)(Uh) = W verified", flush=True)
    return U


rads = {2: (d,), 4: a, 8: b, 16: r2, 32: r3}
W = times(pad(t, 8), V[0])
if __name__ == "__main__":
    if len(sys.argv) > 1:
        verify(int(sys.argv[1]))
    else:
        G, H = verify(2), verify(3)
        rads[16] = r2
        e = 1 if any(plus(G[:8], H[:8])) else -1
        H = scale(H, e)
        tau = scale(plus(G[:8], H[:8]), 2)
        assert any(tau)
        E = plus(pad(G, 32), pad(H[:8], 16) + pad(H[8:], 16))
        assert norm(norm(E)) == times(W, times(tau, tau))
        print("N(E/M0)(U2 + sign * U3) = W * tau^2; sign", e, flush=True)
        save("sum.json", E)
        save("tau.json", tau)
