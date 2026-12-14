"""One split specialization and all sheets; independent of any generator/verifier."""

import json

from sage.all import GF, QQ, diagonal_matrix, identity_matrix, matrix, prod, vector


def read(name):
    return json.load(open(name))


p = 1000187
L = GF(p * p, "omega", modulus=[1, 0, 1])
g = L.gen()


def root(x):
    x = int(L(x).polynomial()[0])
    assert x
    h = pow(x, (p + 1) // 4, p)
    return L(h) if h * h % p == x else L(h) * g


def signs(mask, j):
    return (-1) ** bool(mask >> j & 1)


def labeled(rows, mask):
    flips = [1] * 5
    for j, jj in enumerate(rows):
        if mask >> j & 1:
            for k in range(5):
                flips[k] *= 1 if k == jj else -1
    return flips


readW = read("rank3457/certificates/second.json")["curve"]["quintic_roots"]
W = list(map(L, readW))
I = identity_matrix(L, 16)
for f, point in enumerate(read("rank3457/quadratic/twistpt.json")):
    u = root(point["d"])
    assert u**2 == L(point["d"]) and u in GF(p)

    def embed(v, u=u):
        return L(QQ(v[0])) + u * L(QQ(v[1]))

    al = list(map(embed, point["alpha"]))
    alpha = list(map(root, al))
    alpha.append(prod(alpha))
    assert all(rt**2 == aa for rt, aa in zip(alpha, al))

    def cls(values):
        return tuple(
            int(pow(int(t.polynomial()[0]), (p - 1) // 2, p) == p - 1) for t in values
        )

    target = cls(al + [prod(al)])
    representatives = {}
    for y in range(6, 10000):
        if y in W:
            continue
        sign = cls([y - w for w in W])
        if sum(sign) % 2:
            continue
        needed = tuple(u ^ v for u, v in zip(sign, target))
        if needed in representatives:
            x = representatives[needed]
            break
        representatives[sign] = y
    else:
        raise ArithmeticError
    r = [root(x - w) for w in W]
    s = [root(y - w) for w in W]
    assert all(
        a * a == x - w and b * b == y - w and a * b / h in GF(p)
        for a, b, w, h in zip(r, s, W, alpha)
    )
    assert prod(r) in GF(p) and prod(s) in GF(p)
    print("field", f, "x1,x2", x, y)
    Delta = L(x - y) ** 2
    for i in range(4):
        data = read(f"mixed3457/certificates/new{f}{i}.json")
        ids = [k for k in range(5) if k != i]
        d = [W[i] - W[k] for k in ids]
        z = [root(x) for x in d]
        croot = [alpha[i] * alpha[k] for k in ids]
        assert all(t * t == v for t, v in zip(z, d))
        Z = [
            diagonal_matrix(L, [t * signs(m, j) for m in range(16)])
            for j, t in enumerate(z)
        ]
        X = [matrix(L, 16, 16) for _ in range(4)]
        Q = matrix(L, 16, 16)
        for m in range(16):
            kappa = L.one()
            B = list(map(embed, data["scale"]))
            for mask, c, q, delta in data["factors"]:
                js = [j for j in range(4) if mask >> j & 1]
                rat = QQ(delta) / prod(QQ(readW[i]) - QQ(readW[ids[j]]) for j in js)
                t = embed(c) + embed(q) * L(rat.sqrt()) * prod(Z[j][m, m] for j in js)
                if len(js) % 2 == 0:
                    kappa /= t
                for j in js:
                    B[j] *= t
            for j in range(4):
                X[j][m, m ^ (1 << j)] = B[j]
            Q[m, 15 ^ m] = kappa
        assert Q == Q.transpose() and Q.rank() == 16
        for j in range(4):
            assert X[j] * X[j] == I * croot[j] ** 2 and Z[j] * Z[j] == I * d[j]
            assert (
                X[j].transpose() * Q == Q * X[j] and Z[j].transpose() * Q == -Q * Z[j]
            )
            for k in range(4):
                assert (
                    X[j] * X[k] == X[k] * X[j]
                    and X[j] * Z[k] == (-1 if k == j else 1) * Z[k] * X[j]
                )
        H = []
        C = []
        P = []
        for m in range(16):
            fli = labeled(ids, m)
            B = [a * b * f for a, b, f in zip(r, s, fli)]
            A = prod(a + f * b for a, b, f in zip(r, s, fli))
            ts = [x + y - 2 * w + 2 * b for b, w in zip(B, W)]
            ls = [B[i] + B[k] - d[j] for j, k in enumerate(ids)]
            assert A * A == prod(ts)
            H.append(ts[i] * prod(ls))
            C.append(
                [Delta * A / (ts[i] ** 3 * ts[k] * ls[j]) for j, k in enumerate(ids)]
            )
            proj = prod(I + (signs(m, j) / croot[j]) * X[j] for j in range(4)) * (
                ~L(16)
            )
            assert (
                proj**2 == proj
                and proj.rank() == 1
                and proj.transpose() * Q == Q * proj
            )
            P.append(proj)
        results = []
        for m in range(16):
            v = vector(L, [0] * 16)
            for t in range(16):
                cur = m
                term = vector(L, [1] * 16)
                for j in range(4):
                    if t >> j & 1:
                        term = C[cur][j] * (Z[j] * term)
                        cur ^= 1 << j
                v += term
            for j in range(4):
                j1 = m ^ (1 << j)
                assert (
                    H[j1] == -d[j] * C[m][j] ** 2 * H[m]
                    and C[m][j] * C[j1][j] * d[j] == 1
                )
                assert P[j1] * Z[j] == Z[j] * P[m]
                for k in range(4):
                    assert C[m][j] * C[j1][k] == C[m][k] * C[m ^ (1 << k)][j]
            a = P[m] * v
            results.append(H[m] * (a * Q * a))
        assert len(set(results)) == 1 and results[0] and results[0] in GF(p)
        print(f, i, "16 sheets, rank 1, common nonzero g =", results[0], flush=True)
