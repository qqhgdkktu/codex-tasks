"""Verify D + D^bar = [(w_0,0)-infinity] over the biquadratic field."""

from pathlib import Path
from fractions import Fraction as Q
import sys, json


def read(f):
    return json.loads(Path(f).read_text())


root = Path(sys.argv[1])
W = list(
    map(
        int,
        read(root / "unbounded/genus2/certificates/fast_cert.json")["curve"][
            "quintic_roots"
        ],
    )
)
d, e = [int(z["d"]) for z in read(root / "rank3457/quadratic/twistpt.json")]
B = read(root / "mixed3457/certificates/bridge.json")
Z = (0, 0, 0, 0)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def sub(a, b):
    return add(a, neg(b))


def bar(a):
    return a[0], -a[1], -a[2], a[3]


def mul(a, b):
    v = [Q(0)] * 4
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            v[i ^ j] += x * y * [1, d, e, d * e][i & j]
    return tuple(v)


U = [tuple(map(Q, a)) for a in B["u"]]
V = [tuple(map(Q, a)) for a in B["v"]]
assert len(U) == 3 and U[2] == (1, 0, 0, 0) and len(V) == 2


def at(A, t):
    v = Z
    for a in A[::-1]:
        v = add(a, tuple(x * t for x in v))
    return v


h = at(U, W[0])
f = at(V, W[0])
assert h != Z
for i in range(2):
    assert mul(h, sub(V[i], bar(V[i]))) == mul(f, sub(U[i], bar(U[i])))
# U-Ubar = aX+b.  Coprimality is checked by a^2 U(-b/a).
a, b = sub(U[1], bar(U[1])), sub(U[0], bar(U[0]))
assert a != Z and add(mul(b, b), sub(mul(mul(a, a), U[0]), mul(mul(a, b), U[1]))) != Z
print(
    "exact: U and its conjugate are coprime; their common interpolating quadratic passes through branch 0"
)
print("D + D^bar = T_0 (zero-based)")
