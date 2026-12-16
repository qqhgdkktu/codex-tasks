"""Conventions for the five transitions and their independent calibrations."""

# (mark, conjugation) -> (coordinates, reference places, target places).
# A reference (p, b, n, c) has E_m at b quadratic and E_n at c split.
CASES = {
    (38, 8): (
        (0, 1, 2),
        [(293, 0, 47, 0), (1117, 1, 34, 0), (1549, 1, 50, 0)],
        [(2, 0, (0, 1, 2)), (1777, 0, (2,)), (383, 0, (1,)), (106207, 1, (0, 2))],
    ),
    (37, 6): (
        (0, 3),
        [(229, 0, 43, 1), (1103, 0, 47, 0), (1409, 0, 43, 1)],
        [(13, 0, (0, 3)), (26339, 0, (0, 3))],
    ),
    (43, 2): (
        (0, 3),
        [(181, 1, 38, 0), (1423, 1, 47, 0), (1669, 0, 37, 1)],
        [(113, 0, (0, 3))],
    ),
    (43, 8): (
        (2,),
        [(193, 0, 37, 1), (1103, 1, 47, 0), (1663, 1, 34, 1)],
        [(23, 0, (2,))],
    ),
    (34, 15): (
        (0, 3),
        [(199, 1, 38, 1), (1439, 1, 38, 0), (2683, 0, 42, 1)],
        [(283, 1, (0, 3))],
    ),
}
KEYS = [(m, i, t) for (m, t), (I, _, _) in CASES.items() for i in I]
ORIENT = {key: key != (34, 3, 15) for key in KEYS}


def requests():
    from collections import defaultdict

    req = defaultdict(set)
    req[2].add((47, 0))
    for (m, t), (I, refs, targets) in CASES.items():
        for p, b, n, c in refs:
            req[p].update([(m, b), (n, c)])
        for p, b, _ in targets:
            req[p].add((m, b))
    return {p: sorted(v) for p, v in req.items()}
