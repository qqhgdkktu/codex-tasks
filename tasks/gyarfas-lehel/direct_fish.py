"""Enumerate spine placements for the Fishburn comparison without the chain lemma."""

from collections import Counter


def half(n):
    return [
        {j for j in range(n) if i != j and (i + 1) + (j + 1) >= n + 1} for i in range(n)
    ]


def check(t):
    n = 2 * t + 14
    original = half(n)
    target = [set(), set()] + [{v + 2 for v in ns} for ns in half(n - 2)]
    tree = [3, 4, 2 * t + 3, 4, 3]
    d = list(map(len, original))
    wanted = list(map(len, target))
    count = Counter(x - 1 for x in d)
    goal = Counter(wanted)
    degree = [x - 1 for x in d]
    verts = [None] * 5
    totals = [0] * 3

    def visit(order):
        if not order:
            totals[0] += 1
            if count != goal:
                return
            totals[1] += 1
            # Map by degrees and construct the actual two edge sets.
            mapping = sorted(range(n), key=degree.__getitem__)
            residual = [set() for _ in range(n)]
            for i, ns in enumerate(target):
                residual[mapping[i]] = {mapping[v] for v in ns}
            if any(not a.issuperset(b) for a, b in zip(original, residual)):
                return
            removed = [a - b for a, b in zip(original, residual)]
            if any(
                (removed[v] & set(verts))
                != set(verts[max(i - 1, 0) : i] + verts[i + 1 : i + 2])
                for i, v in enumerate(verts)
            ):
                return
            if any(
                len(removed[v]) != 1 or not removed[v] <= set(verts)
                for v in range(n)
                if v not in verts
            ):
                return
            totals[2] += 1
            return
        i = order[0]
        for x in range(n):
            new = d[x] - tree[i]
            if new < 0 or x in verts:
                continue
            # Check all already assigned spine pairs using half-graph degree threshold.
            if any(
                ((x in original[y]) - (new + degree[y] >= n - 2))
                != int(abs(i - j) == 1)
                for j, y in enumerate(verts)
                if y is not None
            ):
                continue
            verts[i] = x
            old = degree[x]
            degree[x] = new
            count[old] -= 1
            count[new] += 1
            visit(order[1:])
            count[new] -= 1
            count[old] += 1
            degree[x] = old
            verts[i] = None

    visit([2, 1, 3, 0, 4])
    print(t, n, *totals, flush=True)
    if t == 1 and totals[-1] != 2:
        raise ValueError("positive control")
    if t >= 5 and totals[-1]:
        raise ValueError("counterexample")


if __name__ == "__main__":
    print("t order core-compatible histogram-compatible full-embeddings")
    for i in [*range(1, 13), 16, 20, 25, 30, 40, 60]:
        check(i)
