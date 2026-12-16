"""Direct projective derivative in the monic model using (n+1)*theta."""

from data import P0, P1, L, Q, U, V
from kummer import B, O, delta, evaluate, theta

p = 83
m = p**2


def mod(q, m=m):
    return int(q.numerator * pow(q.denominator, -1, m) % m)


def simp(P, m=m):
    return {k: c % m for k, c in P.items() if c % m}


b = {k: simp(P) for k, P in B.items()}
d = {k: simp(P) for k, P in delta.items()}


def dub(A):
    return tuple(evaluate(d[i], A) % m for i in range(4))


def dadd(A, B, C):
    j = next(j for j, t in enumerate(C) if t % p)
    r = pow(C[j], -1, m)
    v = A + B
    yj = evaluate(b[j, j], v) * r % m
    out = tuple((2 * evaluate(b[i, j], v) - C[i] * yj) * r % m for i in range(4))
    assert any(z % p for z in out)
    assert all(
        (2 * evaluate(b[i, q], v) - out[i] * C[q] - C[i] * out[q]) % m == 0
        for i in range(4)
        for q in range(i, 4)
    )
    return out


def scale(n, A):
    a = O
    c = A
    for bit in bin(n)[2:]:
        z = dadd(a, c, A)
        a, c = (dub(a), z) if bit == "0" else (z, dub(c))
    return a


def project(A):
    j = next(j for j, t in enumerate(A) if t % p)
    return tuple(t * pow(A[j], -1, m) % m for t in A)


def direction(D, n):
    w, z = map(mod, D)
    A = tuple(t % m for t in theta(w))
    assert scale(n, A)[3] % p != 0 and all(t % m == 0 for t in scale(n, A)[:3])
    for u in (n // 2, n // 373):
        assert any(t % p for t in scale(u, A)[:3])
    K = project(scale(n + 1, A))
    assert K[0] == 0 and K[1] == 1 and all((s - t) % p == 0 for s, t in zip(A, K))
    a = (K[2] - w) // p * pow(z, -1, p) % p
    b = ((K[3] - w * w) // p * pow(z, -1, p) - w * a) % p
    r = mod(Q(L, V), p) * a % p
    s = mod(Q(L, V**2), p) * (b - mod(U, p) * a) % p
    yt = z * pow(mod(L, p), -1, p) % p
    print(
        "n",
        n,
        "w,z",
        w % p,
        z % p,
        "y(t)",
        yt,
        "k",
        K,
        "monic",
        (a, b),
        "original",
        (r, s),
        "table",
        (yt * r % p, yt * s % p),
    )
    return (a, b), (r, s), (yt * r % p, yt * s % p)


def det(R):
    return (R[0][0] * R[1][1] - R[0][1] * R[1][0]) % p


if __name__ == "__main__":
    A = direction(P0, 746)
    C = direction(P1, 746)
    assert (A[2], C[2]) == ((21, 33), (17, 57))
    assert list(map(det, zip(A, C))) == [27, 56, 55]
    print("dets", list(map(det, zip(A, C))))
    print("tangent at x=0 on the monic model", mod(Q(V, L), p), mod(Q(U * V, L), p))
