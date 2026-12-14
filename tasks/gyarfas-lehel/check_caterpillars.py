"""Check the caterpillar construction in CATERPILLARS.md using only Python.

Run without arguments for the finite checks or supply leaf counts in spine
order, for example: python3 -I -B check_caterpillars.py 2 2 11 2 2
"""

from itertools import combinations
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def cost(profile):
    """Count gaps needed after singleton blocks, including the initial one."""
    previous = 1
    gaps = 0
    for i in range(1, len(profile)):
        k = profile[i] + int(i < len(profile) - 1)
        if previous == 1 and k % 2 == 0:
            gaps += 1
        previous = k
    return gaps


def construct(profile):
    require(len(profile) >= 2 and all(type(x) is int and x >= 0 for x in profile)
            and profile[0] and profile[-1], "expected nonnegative counts and positive ends")
    require(cost(profile) <= profile[0], "insufficient root leaves in this orientation")
    m = sum(profile) + len(profile) - 1
    paths = {}
    for p in range(2, m + 1):
        path = [p]
        for j in range(1, m):
            if p - j < 1:
                break
            path.append(p - j)
            if p + j > m:
                break
            path.append(p + j)
        paths[p] = path

    spine = [0]
    tree = {(0, i) for i in range(1, m + 1)}
    used = set()
    previous = [m]
    top = m - 1
    for i in range(1, len(profile)):
        k = profile[i] + int(i < len(profile) - 1)
        parent = previous[0]
        if k % 2 == 0:
            if len(previous) == 1:
                top -= 1  # This label stays attached to the root.
            else:
                parent = previous[1]
        spine.append(parent)
        block = list(range(top - k + 1, top + 1))
        require(block[0] >= 1, "ran out of labels")
        require(top == parent - (1 if k % 2 else 2), "misaligned block")
        for child in block:
            tree.remove((0, child))
            tree.add((child, parent))
        for pivot in {(parent + v + 1) // 2 for v in block}:
            require(pivot not in used, "pivot collision")
            used.add(pivot)
            path = paths[pivot]
            path[path.index(parent)] = 0
        top -= k
        previous = block
    require(top == profile[0] - cost(profile), "incorrect residual leaf count")
    return spine, tree, list(paths.values())


def check(profile, packing):
    """Read the actual tree and paths without using labels predicted by the proof."""
    spine, tree, paths = packing
    n = len(profile) + sum(profile)
    vertices = set(range(n))
    core = set(spine)
    require(len(core) == len(spine) == len(profile) and core <= vertices, "incorrect spine")
    require(sorted(map(len, paths)) == list(range(2, n)), "incorrect path orders")
    actual = []
    neighbors = [set() for _ in range(n)]
    for x, y in tree:
        require(x in vertices and y in vertices and x != y, "invalid tree edge")
        neighbors[x].add(y)
        neighbors[y].add(x)
        actual.append(tuple(sorted((x, y))))
    for i, x in enumerate(spine):
        expected = set(spine[max(0, i - 1):i] + spine[i + 1:i + 2])
        require(neighbors[x] & core == expected, "wrong spine edges")
        require(len(neighbors[x] - core) == profile[i], "wrong leaf count")
    for x in vertices - core:
        require(len(neighbors[x]) == 1 and neighbors[x] <= core, "wrong leaf")
    for path in paths:
        require(len(path) == len(set(path)) and set(path) <= vertices, "invalid path")
        actual.extend(tuple(sorted(pair)) for pair in zip(path, path[1:]))
    require(sorted(actual) == list(combinations(range(n), 2)), "edge mismatch")


def profiles(n, minimum):
    """Distribute spare leaves by stars and bars. Both ends need a leaf."""
    for s in range(2, n - 1):
        free = n - s - 2 - (s - 2) * minimum
        if free < 0:
            break
        for separators in combinations(range(free + s - 1), s - 1):
            cuts = (-1,) + separators + (free + s - 1,)
            yield tuple(b - a - 1 + (1 if i in (0, s - 1) else minimum)
                        for i, (a, b) in enumerate(zip(cuts, cuts[1:])))


def run_checks():
    for minimum, bound, expected in [(1, 21, (17690, 0)), (0, 16, (13059, 3310))]:
        tested = skipped = 0
        for n in range(4, bound + 1):
            for profile in profiles(n, minimum):
                require(sum(profile) + len(profile) == n, "wrong profile order")
                if cost(profile) > profile[0]:
                    require(minimum == 0, "positive profile skipped")
                    skipped += 1
                    continue
                check(profile, construct(profile))
                tested += 1
        require((tested, skipped) == expected, "unexpected profile totals")
        print(f"minimum internal leaves {minimum}, n <= {bound}, "
              f"checked {tested}, outside criterion {skipped}")

    for t in (5, 6, 10, 25, 100):
        profile = (2, 2, 2 * t + 1, 2, 2)
        check(profile, construct(profile))
    for profile in [(1, 0, 1, 0, 1, 0, 1), (0, 1), (1, -1, 1), (1,)]:
        try:
            construct(profile)
        except ValueError:
            continue
        raise ValueError(f"unexpectedly accepted {profile}")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        run_checks()
    else:
        counts = tuple(map(int, sys.argv[1:]))
        result = construct(counts)
        check(counts, result)
        print("Spine", result[0], "tree", sorted(result[1]))
        for path in sorted(result[2], key=len):
            print(len(path), path)
