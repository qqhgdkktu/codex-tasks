"""Verify directly that an independent change of dyadic deck signs is harmless."""

from plan import groups, get, ph
from vertical import delta
from sage.all import prod
from functools import reduce
from operator import xor


def audit():
    masks = []
    for m, c in groups.items():
        K, r, A, z = get(m, 2)
        H = [prod(z[j] for j in range(4) if j != i) for i in range(4)]
        changes = [
            prod(ph(h, K(delta(1 << j, i)), c["l"]) for i, h in enumerate(H))
            for j in range(4)
        ]
        assert all(t in (1, -1) for t in changes)
        masks.append(sum(int(t < 0) << j for j, t in enumerate(changes)))
    assert masks == [0, 0, 0, 0, 12, 12, 0]
    assert reduce(xor, masks[:3]) == reduce(xor, masks[3:]) == 0
    print("Dyadic translation masks", masks, "both quadratic subtotals invariant.")


if __name__ == "__main__":
    audit()
