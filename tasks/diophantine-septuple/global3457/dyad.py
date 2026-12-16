from common import *
import pickle

GP = Path(os.environ.get("GP", "."))


def lookup(m, r):
    K = r.parent()
    A = [a * x for a, x in zip(alpha_at(chart(m)[0], r), chart(m)[2])]
    Z = [x + y * r for x, y in chart(m)[1]]
    return A, [prod(v for j, v in enumerate(Z) if i != j) for i in range(4)]


def classes(K, r):
    vals = [K(1)]
    for u in [
        K(-1),
        K(2),
        K(5),
        r,
        K(1) + r,
        K(1) + K.uniformizer(),
        K(1) + K.uniformizer() ** 3,
        K(1) + K.uniformizer() ** 5,
    ]:
        if not any((u / v).is_square() for v in vals):
            vals += [t * u for t in vals]
    assert len(vals) == 16
    return vals


def minord(Y, R):
    return min(2 * y.valuation() + r.valuation() for y, r in zip(Y, R))


def two(m, mask, verbose=False):
    with (GP / f"dyadic-{m}.pkl").open("rb") as f:
        r, D, G = pickle.load(f)
    K = r.parent()
    l = groups[m]["l"]
    A, H = lookup(m, r)
    assert r * r == K([d, e][l])
    R, I, ids, sc = layout(2, A, mask)
    assert D == R
    reps = classes(K, r)
    Q = adjs(m, 2, r, R, ids, sc)
    for h in H:
        assert all(ph(h, a, l) == 1 for a in A)
    rec = []
    for i, (g, y, h) in enumerate(zip(G, Q, H)):
        # G times correction. Try the 16 quadratic base classes by constructive lifting.
        val = mult(g, y, R)
        for j, u in enumerate(reps):
            v = [a * u for a in val]
            z = dyroot(v, R)
            if z is None:
                continue
            zz = mult(z, z, R)
            delta = [x - t for x, t in zip(zz, v)]
            v0 = minord(v, R)
            v1 = minord(delta, R)
            # v(v) <= min_i v(v_i e_i)+v([E:K]) by summing conjugates.
            slack = v1 - v0 - 2 * K(len(R)).valuation()
            assert slack > 4 * K(2).valuation() + 10
            b = ph(u, h, l)
            assert b in (-1, 1)
            rec.append([j, int(b < 0), int(slack)])
            break
        else:
            raise ValueError((m, i, "no preimage"))
    return rec


if __name__ == "__main__":
    tags = json.loads((GP / "g-values.json").read_text())["2"]
    for ms, item in tags.items():
        m = int(ms)
        print(m, item[0]["mask"], two(m, item[0]["mask"]), flush=True)
