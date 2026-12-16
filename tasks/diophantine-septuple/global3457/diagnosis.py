from linear import *


def check():
    rows = read(sys.argv[1] if len(sys.argv) > 1 else "contributions.json")
    sumK = defaultdict(int)
    sumQ = defaultdict(int)
    act = defaultdict(int)
    for row in rows:
        p, m, b, src, h, g, mu, w, signs, dy, norms = row
        l, H, _ = chart(m)
        V, Q, Z = forms(l, p, b)
        for i in range(4):
            if p == 2:
                K, r, A, z = get(m, 2)
                rr = classes(K, r)
                h2 = prod(t for j, t in enumerate(z) if j != i)
                f = lambda x: int(ph(rr[x], h2, l) < 0)
            elif src == "real":
                f = lambda x: int(x & h[i])
            elif src == "vertical":
                f = lambda x: int(x >> 1) & h[i]
            else:
                K, L = fld(l, p)
                q = int(K.residue_field().order() % 4 == 3)
                f = lambda x: hbit(x, h[i], q)
            A = pack(f(u) for u in V)
            B = pack(f(u) for u in Q)
            if p and p not in old:
                B = B & 1
            sumK[m, i] ^= A
            sumQ[p, i] ^= B
            act[i] ^= signs[i]
            opts = [(0, 0, 0, 0)]
            for a, c, t, v in place_forms(row):
                if p and p not in old:
                    c &= 1
                opts.extend([(x ^ a, y ^ c, u ^ t, z ^ v) for x, y, u, z in opts])
            if not any(
                (a, c) == (A, B) and (v >> i) & 1 == signs[i] for a, c, t, v in opts
            ):
                print(
                    "BAD row",
                    p,
                    m,
                    b,
                    i,
                    src,
                    h,
                    "expected",
                    hex(A),
                    B,
                    signs[i],
                    flush=True,
                )
                raise AssertionError
    print(
        "K errors",
        [
            (k, v.bit_count(), [j for j in range(330) if v >> j & 1][:6])
            for k, v in sumK.items()
            if v
        ][:20],
    )
    for p in [0] + sorted(old):
        if not p:
            B = [-1]
        elif p == 2:
            B = [-1, 2, 5]
        else:
            B = [next(q for q in range(2, 200) if legendre(q, p) < 0), p]
        for j, x in enumerate(B):
            weights = xor(
                [int(hilbert_symbol(delta(112, i), x, p or -1) < 0) for i in range(4)]
            )
            for i, v in enumerate(weights):
                sumQ[p, i] ^= int(v) << j
    print("Q errors", [(k, v) for k, v in sumQ.items() if v][:40])
    assert not any(sumK.values()) and not any(sumQ.values())
    assert dict(act) == {0: 1, 1: 0, 2: 0, 3: 1}
    print("bits", dict(act))


if __name__ == "__main__":
    check()
