"""Second check of the shifted comb. No imports from the primary implementation.

Two polynomial translations, a verified thin factor and interval eigenvalues.
Serial by default. POSIX fork workers share the offset table if requested.
"""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from math import factorial
from multiprocessing import get_context
from time import monotonic

from flint import acb_mat, ctx
from flint import arb as A
from flint import arb_mat as Matrix
from flint import arb_poly as Poly

N, D = 1350, 1155
VALUES = {}


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def shifted(g, t, size, verbose=False):
    """Use a Taylor shift for loss, a reversed Taylor shift for amplification."""
    n = len(g)
    gain = (1 + t) / (2 * t)
    loss = t / gain
    r = 1 - 1 / gain
    L = Poly([1 - loss, 1])
    R = Poly([r, 1])
    fact = [A(factorial(i)) for i in range(max(n, size))]
    powers = [loss.sqrt() ** j for j in range(2 * n + 2)]
    inv = [gain.sqrt() ** (-j) for j in range(2 * size + 2)]
    out = {}
    for d in range(min(n, size)):
        h = size - 1 - d
        scale = [(fact[k + d] / fact[k]).sqrt() for k in range(max(n, size) - d)]
        choose = [fact[h] / (fact[k] * fact[h - k]) for k in range(h + 1)]
        for i in (0, 1):
            if (i + d) % 3 == 2:
                continue
            X = Poly(
                [
                    scale[k] * g[k] * g[k + d] if k % 3 == i else A(0)
                    for k in range(n - d)
                ]
            )(L)
            Y = Poly(
                [
                    choose[k]
                    * X[k]
                    * powers[2 * k + d]
                    * inv[2 * k + d + 2]
                    / scale[k] ** 2
                    if k < n - d
                    else A(0)
                    for k in range(h, -1, -1)
                ]
            )(R)
            out[d, i] = [scale[j] * Y[h - j] / choose[j] for j in range(h + 1)]
        if verbose and d % 300 == 0:
            print("translated", d, flush=True)
    return out


def input_vector():
    # Build probabilities first. sigma^2 = (24/25)^2 * 550.
    g = [A(0) for _ in range(N)]
    for i in (0, 1):
        ps = [
            (-A((n - 550) ** 2) * 25 / 25344 + (A(2) / 5) ** (n + 1)).exp()
            for n in range(i, N, 3)
        ]
        mass = sum(ps, A(0))
        for n, w in zip(range(i, N, 3), ps, strict=True):
            g[n] = (w / (2 * mass)).sqrt()
    return g


def ball_norm(M):
    return (
        sum(
            (
                M[i, j].abs_upper() ** 2
                for i in range(M.nrows())
                for j in range(M.ncols())
            ),
            A(0),
        )
        .sqrt()
        .upper()
    )


def entropy(M):
    # Approximate pivots from the residual diagonal. Certify the result
    # directly against the original ball matrix even for a poor proposal.
    dim = M.nrows()
    cols = []
    rem = [M[i, i].mid() for i in range(dim)]
    while len(cols) < dim:
        p = max(range(dim), key=rem.__getitem__)
        if rem[p] < A("1e-163"):
            break
        root = rem[p].sqrt()
        col = [
            ((M[i, p].mid() - sum((b[p] * b[i] for b in cols), A(0))) / root).mid()
            for i in range(dim)
        ]
        cols.append(col)
        rem = [(x - y * y).mid() for x, y in zip(rem, col, strict=True)]
    require(cols, "empty Gram factor")
    W = Matrix(cols)
    residual = ball_norm(M - W.transpose() * W)
    G = W * W.transpose()
    # Use a complete trial decomposition. Certify via its residual and
    # distance to an orthogonal matrix, independent of solver guarantees.
    k = len(cols)
    vals, V = acb_mat(G.mid()).eig(right=True, algorithm="approx")
    require(len(vals) == k, "missing trial values")
    U = Matrix([[V[i, j].real.mid() for j in range(k)] for i in range(k)])
    for j in range(k):
        size = sum((U[i, j] ** 2 for i in range(k)), A(0)).sqrt()
        for i in range(k):
            U[i, j] = (U[i, j] / size).mid()
    I = Matrix(k, k)
    for i in range(k):
        I[i, i] = 1
    for _ in range(10):
        E = U.transpose() * U - I
        alpha = ball_norm(E)
        if alpha < A("1e-153"):
            break
        require(alpha < 1, "trial is singular")
        U = (U - U * E / 2).mid()
    require(alpha < A("1e-153"), "polar iteration")
    weighted = Matrix(k, k)
    s = A(0)
    for j, v in enumerate(vals):
        y = max(A(0), min(A(1), v.real.mid()))
        require(y.is_exact(), "inexact trial")
        if y > 0:
            s -= y * y.log() / A(2).log()
        for i in range(k):
            weighted[i, j] = U[i, j] * y
    # For the polar factor O of U, ||O-U||_2 <= alpha and ||U||_2 <= 2.
    # Weyl gives an absolute bound for every ordered eigenvalue, with zeros.
    err = residual + ball_norm(G - weighted * U.transpose()) + 3 * alpha
    print("order", dim, "rank", k, "eigenvalue error <=", err.str(8), flush=True)
    require(err < A("1e-150"), "spectral residual")
    return s, len(cols)


def task(c):
    js = list(range(c, D, 3))
    pairs = [(m, i) for m in range(D) for i in (0, 1) if (m - i) % 3 == c]

    def kernel(x, y):
        j, i = x
        k, l = y
        return VALUES[k - j, i][j] if j <= k else VALUES[j - k, l][k]

    B = Matrix(
        [[kernel((j, 0), (k, 0)) + kernel((j, 1), (k, 1)) for k in js] for j in js]
    )
    RB = Matrix([[kernel(x, y) for y in pairs] for x in pairs])
    sb, rb = entropy(B)
    sj, rj = entropy(RB)
    return c, rb, rj, *[x.str(195) for x in (sb - sj, B.trace(), RB.trace())]


def main():
    parser = ArgumentParser()
    parser.add_argument("--jobs", type=int, choices=[1, 2, 3], default=1)
    args = parser.parse_args()
    start = monotonic()
    ctx.prec = 704
    ctx.threads = 1
    VALUES.clear()
    VALUES.update(shifted(input_vector(), A(361) / 500, D, True))
    if args.jobs == 1:
        result = list(map(task, range(3)))
    else:
        with ProcessPoolExecutor(args.jobs, mp_context=get_context("fork")) as pool:
            result = list(pool.map(task, range(3)))
    require([z[0] for z in result] == [0, 1, 2], "sector coverage")
    for c, rb, rj, *_ in result:
        print("charge", c, "ranks", rb, rj)
    diff, trb, trj = [sum((A(z[i]) for z in result), A(0)) for i in (3, 4, 5)]
    u = A("1e-150")
    for tr in (trb, trj):
        require(0 < 1 - tr < u, "flag mass")
    # Per-eigenvalue entropy modulus, including the flag eigenvalues.
    rad = -3 * (D + 1) * u * u.log() / A(2).log()
    total = diff + A(0, rad.upper())
    print("traces overlap", trb.overlaps(trj), "flag", (1 - trb).str(10))
    print("Ic", total.str(22), "seconds", round(monotonic() - start, 1))
    require(
        trb.overlaps(trj) and A("4.80420e-135") < total < A("4.80421e-135"),
        "second check",
    )
    print("PASS")


if __name__ == "__main__":
    main()
