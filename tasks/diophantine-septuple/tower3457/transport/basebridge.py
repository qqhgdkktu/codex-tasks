"""Global transport constants for the inter-base-field chart 0 -> 1 with mask 32."""

import functions as fn
import localpoints as lp
from sage.all import NumberField, PolynomialRing, matrix, vector

import quotient as q
from quotient import (
    QQ,
    ZZ,
    Path,
    W,
    add,
    d,
    e,
    json,
    prod,
    product,
    project,
    scale,
    select,
    six,
)

X = PolynomialRing(QQ, "x").gen()
K = NumberField(X**4 - 2 * (d + e) * X**2 + (d - e) ** 2, "R")
r, s = (K.gen() + (d - e) / K.gen()) / 2, (K.gen() - (d - e) / K.gen()) / 2
assert r * r == d and s * s == e
D0 = [QQ(1), QQ(d), QQ(e), QQ(d * e)]
bases = [K(1), r, s, r * s]
mat = matrix(QQ, [v.list() + [0] * (4 - len(v.list())) for v in bases]).inverse()


def split(x):
    y = K(x).list()
    return list(vector(QQ, y + [0] * (4 - len(y))) * mat)


def merge(t):
    return sum(c * b for c, b in zip(t, bases))


assert all(merge(split(b)) == b for b in bases)
norms = json.loads((six.parents[1] / "higher3457/norm.json").read_text())
sol = json.loads((six / "solution.json").read_text())["coeff"]


def lam(l, i):
    k = 4 * l + i
    return (
        (ZZ(norms[k][1]) + ZZ(norms[k][2]) * [r, s][l]) * ZZ(norms[k][4]) * ZZ(sol[k])
    )


def normfactors(i):
    fac = []
    sc = [K(1)] * 4
    den = QQ(1)
    for l, v in [(0, r), (1, s)]:
        h, D, f, sc0 = fn.fac[l, i]
        den *= QQ(h) ** (2 * l - 1)
        for j, (aa, bb) in enumerate(sc0):
            sc[j] *= (aa + v * bb) ** (2 * l - 1)
        for mask, a, b, c, g in f:
            A = a + b * v
            B = c + g * v
            if l == 0:
                n = A * A - B * B * select(D, mask)
                A, B = A / n, -B / n
            fac.append([mask, A, B])
    return D, fac, sc, den


def base_root(x):
    """Square root in the biquadratic base, using the same binary tower."""
    z = q.root(split(x), D0)
    return None if z is None else [merge(z)]


H, eta = lp.loadbridge(r, s)
alpha = [x / y for x, y in zip(lp.alpha_at(1, s), lp.alpha_at(0, r))]
assert all(lp.U(H, w) == z * z * a for w, z, a in zip(W, eta, alpha))
assert prod(eta) * alpha[-1] == lp.nrm(H)
E = [K(select(alpha[:4], z)) for z in range(16)]
beta = []
for j, c in enumerate(eta):
    v = q.mono(0)
    v[1 << j if j < 4 else 15] = c
    beta.append(v)


def compute(i):
    print("begin", i, flush=True)
    C, den = project(i, E, normfactors(i))
    C = scale(C, den * lam(0, i) / lam(1, i))
    hi = add(q.mono(H[0] - 2 * W[i]), scale(beta[i], 2))
    for j, w in enumerate(W):
        if i != j:
            hi = product(hi, add(add(beta[i], beta[j]), q.mono(w - W[i])), E)
    target = product(C, hi, E)
    assert any(target)
    print(
        "target",
        i,
        max(t.numerator().nbits() for v in target for t in split(v)),
        flush=True,
    )
    square = q.root(target, E, base_root)
    if square is None:
        print("FAIL", i, flush=True)
        return
    assert product(square, square, E) == target
    print(
        "ok",
        i,
        max(t.numerator().nbits() for v in square for t in split(v)),
        flush=True,
    )
    return [list(map(str, split(v))) for v in square]


if __name__ == "__main__":
    ans = []
    for i in range(4):
        ans.append(compute(i))
    Path("rho-base.json").write_text(json.dumps(ans))
    assert all(ans)
