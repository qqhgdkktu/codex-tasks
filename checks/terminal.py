"""Decode and verify the eight residual obstructions by traversal, independently of C++.

For sensitivity, also check a family that covers all pairs and triples
but misses four quadruples and one five-set. No third-party dependencies.
"""
from collections import Counter
from pathlib import Path
from itertools import combinations

V = set(range(9))
EDGES = [(i, j) for j in range(9) for i in range(j)]


def decode(mask):
    assert 0 < mask < 1 << 36
    return [edge for i, edge in enumerate(EDGES) if (mask >> i) & 1]


def connected(vertices, edges):
    seen = {min(vertices)}
    while True:
        old = len(seen)
        for i, j in edges:
            if i in vertices and j in vertices and (i in seen or j in seen):
                seen.update((i, j))
        if old == len(seen):
            return seen == vertices


def check(line):
    flag, *numbers = line.split()
    assert flag == "certificate"
    *trees, A, v, x, y = map(int, numbers)
    assert len(trees) == 5 and 0 < A < 512
    graphs = [decode(m) for m in trees]
    assert all(len(t) == 8 and connected(V, t) for t in graphs)
    quad = {i for i in V if (A >> i) & 1}
    assert len(quad) == 4 and v in V - quad and x in quad and y in quad and x != y
    for s in [quad, {v, x}, {v, y}]:
        assert not any(connected(s, t) for t in graphs)
    return graphs


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    lines = Path(__file__).with_name("terminal.txt").read_text().splitlines()
    assert len(set(lines)) == len(lines) == 8
    groups = [check(line) for line in lines]
    for graphs in groups:
        missing = Counter(k for k in range(1, 10) for s in combinations(range(9), k)
                          if not any(connected(set(s), t) for t in graphs))
        assert missing == {2: 4, 3: 11, 4: 16, 5: 6}
    print("Eight terminal obstructions checked by reachability.")
    print("Each prefix misses 37 sets: 4 pairs, 11 triples, 16 four-sets, 6 five-sets.")
    family = groups[0] + [[(5,7), (3,7), (5,8), (2,3), (5,6), (1,5), (3,4), (0,3)]]
    assert all(len(t) == 8 and connected(V, t) for t in family)
    gaps = [s for k in range(1,10) for s in combinations(range(9), k)
            if not any(connected(set(s), t) for t in family)]
    assert set(gaps) == {(1,3,4,5), (0,3,5,6), (1,2,4,8), (0,2,6,8), (0,2,6,7,8)}
    print("Six-tree control: 506/511 covered. Missing sets:", gaps)


if __name__ == "__main__":
    main()
