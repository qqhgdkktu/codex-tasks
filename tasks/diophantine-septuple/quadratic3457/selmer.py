"""Independent 2-descent dimension check using the raw local abscissae only."""

from data import Q, W, math, packet, support, valuation


def square_code(q, p):
    """Class in R*/R*2 or Qp*/Qp*2. Group law is bitwise XOR."""
    assert q
    if not p:
        return int(q < 0)
    a = q.numerator * q.denominator
    e = valuation(a, p)
    a //= p**e
    if p == 2:
        return (e % 2) + 2 * {1: 0, 3: 1, 5: 2, 7: 3}[a % 8]
    return (e % 2) + 2 * int(pow(a, (p - 1) // 2, p) == p - 1)


def witness(w, p):
    if w in W:
        # At a branch point substitute the derivative in the vanishing slot.
        values = [w - r if w != r else math.prod(w - t for t in W if w != t) for r in W]
    else:
        values = [w - r for r in W]
    assert square_code(math.prod(values), p) == 0
    return [square_code(t, p) for t in values[:4]]


def rank(vectors):
    v = [n for n in vectors if n]
    r = 0
    while v:
        t = min(n & -n for n in v)
        u = next(n for n in v if n & t)
        v = [n ^ u if n & t else n for n in v if n != u]
        r += 1
    return r


def verification(ws):
    places = [0] + support
    assert {str(p) for p in places} == set(ws)
    indices = {p: 1 if not p else 3 if p == 2 else 2 for p in places}
    rows = []
    offset = 0
    for p in places:
        b = indices[p]
        local = [
            sum(v << (i * b) for i, v in enumerate(witness(Q(w), p)))
            for w in ws[str(p)]
        ]
        assert len(local) == rank(local) == 2 * b, (p, local)
        rows.extend(n << offset for n in local)
        offset += 4 * b
    generators = [-1] + support
    global_rows = []
    for i in range(4):
        for g in generators:
            u = 0
            t = 0
            for p, b in indices.items():
                u |= square_code(g, p) << (t + i * b)
                t += 4 * b
            global_rows.append(u)
    a = rank(rows)
    b = rank(global_rows)
    c = rank(rows + global_rows)
    total = 4 * (1 + len(support))
    assert (offset, a, b, c) == (2 * total, total, total, 2 * total - 6)
    return offset, a, b, c, a + b - c


if __name__ == "__main__":
    fields = verification(packet["selmer"])
    print("Selmer matrix: ambient, local, global, joint, intersection", fields)
    bad = packet["selmer"].copy()
    bad["2"] = bad["2"][:-1] + bad["2"][:1]
    try:
        verification(bad)
    except AssertionError:
        print("Negative control: duplicate dyadic witness rejected.")
    else:
        raise AssertionError("Failed to reject repeated witness")
