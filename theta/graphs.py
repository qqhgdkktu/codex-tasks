"""Independent finite check of the short graph reduction, using the labels
z, f0, a, x, x', y, y' = 0,1,2,3,4,5,6 in the paper.
"""
from itertools import permutations, combinations

vertices = range(7)
pairs = list(combinations(vertices,2))


def encode(edges):
    return sum(1 << pairs.index(tuple(sorted(e))) for e in edges)


def images(edges):
    return {encode([(pi[a],pi[b]) for a,b in edges]) for pi in permutations(vertices)}


def cycle(k):
    return [(i,(i+1)%k) for i in range(k)]


def check(ok):
    if not ok:
        raise ArithmeticError("graph check failed")


def main():
    common = [(0,1),(0,5),(0,6)]
    other = {"2924":[(2,1),(2,3),(2,4),(3,5)],
             "42100":[(2,1),(3,4),(3,5),(4,6)],
             "2428":[(2,1),(0,4),(2,3),(3,5)],
             "6840":[(2,1),(3,4),(2,3),(4,5)],
             "6825":[(1,3),(1,4),(2,3),(2,5)]}
    orbits = {k:images(common+v) for k,v in other.items()}
    orbits["C7"] = images(cycle(7))
    expected = set().union(*orbits.values())
    check(len(expected)==sum(len(o) for o in orbits.values())==11700)
    bad = sorted(images(cycle(3))|images(cycle(4)))
    allowed = set()
    for subset in combinations(range(21),7):
        m = sum(1<<j for j in subset)
        if not any((m&c)==c for c in bad):
            allowed.add(m)
    check(allowed==expected)
    for k,o in orbits.items():
        print(k,len(o))
    print("All 11,700 labelled cases accounted for.")


if __name__=="__main__":
    main()
