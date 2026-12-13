"""Optional additional rules for the independent five-clique replay.

Run recheck.py with --extra. P6 is evaluated in all ten partitions
before interpolation. No coefficient formulas from the main search
or from the primary proof implementation are imported.

In this module tags 2, 3, 45, 6 denote the inverse rule, the regular triple
rule, the union of the two rules from recheck.py, and Gibbs regularity.
A dash indicates a known neighbour missed by every rule. A Gibbs equation
marked simple has two distinct rational roots, double has one repeated root.
The canonical table digest uses the same text format as the main search.
This module reconstructs the table without reading it.
"""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations as choose

from gmpy2 import is_square, isqrt
from gmpy2 import mpq as Q


def edge(a, b):
    # The numerator and denominator are coprime after reduction.
    z = 1 + a * b
    return is_square(z.numerator) and is_square(z.denominator)


def p6(u, v):
    # Gibbs regularity polynomial, rStation 109, section 2.
    a, b, c = u
    d, e, f = v
    s = a * b * c * (d * e + d * f + e * f + 2) + sum(u)
    t = d * e * f * (a * b + a * c + b * c + 2) + sum(v)
    return (s - t) ** 2 - 4 * (a * b + 1) * (a * c + 1) * (b * c + 1) * (d * e + 1) * (
        d * f + 1
    ) * (e * f + 1)


def roots(values):
    # The interpolated equation is A*x^2+B*x+C=0.
    minus, C, plus = values
    A = (plus + minus) / 2 - C
    B = (plus - minus) / 2
    if not A:
        assert B or C
        return ({-C / B} if B else set()), "linear" if B else "constant"
    d = B**2 - 4 * A * C
    n = d.numerator * d.denominator
    if n < 0 or not is_square(n):
        return set(), "nonsquare"
    delta = Q(isqrt(n), d.denominator)
    return {(-B + delta) / (2 * A), (-B - delta) / (2 * A)}, "simple" if d else "double"


def candidates(V):
    for a in V:
        yield "2", -1 / a
    for a, b in choose(V, 2):
        r, _ = roots([(x - a - b) ** 2 - 4 * (1 + a * b) for x in (-1, 0, 1)])
        assert r
        for z in r:
            yield "3", z


def gibbs(V):
    polynomials = set()
    for u in choose(V, 3):
        v = tuple(i for i in V if i not in u)
        polynomials.add(tuple(p6(u, v + (x,)) for x in (-1, 0, 1)))
    assert len(polynomials) == 1
    r, kind = roots(polynomials.pop())
    for z in r:
        assert p6(V[:3], V[3:] + (z,)) == 0
    return r, kind


def audit(xs, adj, fives, primary):
    digest = sha256()
    totals = Counter()
    classes = set()
    distribution = Counter()
    complement = set()
    idx = {x: i for i, x in enumerate(xs)}

    def key(F, i):
        U = F + (i,)
        return min(tuple(sorted(U)), tuple(sorted(j ^ 1 for j in U)))

    for F in sorted(fives):
        V = tuple(xs[i] for i in F)
        known = set.intersection(*(adj[i] for i in F))
        positive = F < tuple(sorted(i ^ 1 for i in F))
        tags = defaultdict(set)
        generated = primary[F]
        for x in generated:
            tags[x].add("45")
        for t, x in candidates(V):
            if x == 0 or x in V:
                continue
            if positive:
                totals["routes " + t] += 1
            if all(edge(x, a) for a in V):
                tags[x].add(t)
                if positive:
                    totals["valid " + t] += 1
        g, kind = gibbs(V)
        if positive:
            totals["Gibbs " + kind] += 1
            totals["Gibbs candidates " + str(len(g))] += 1
        for x in g:
            if not x or x in V:
                continue
            if positive:
                totals["Gibbs routes"] += 1
            if all(edge(x, a) for a in V):
                tags[x].add("6")
                if positive:
                    totals["Gibbs accepted"] += 1
                    totals["Gibbs beyond 45"] += x not in generated
        # Both signs are checked before any counts are quotiented.
        for x in tags:
            assert x in idx and idx[x] in known, (V, x)
        if not positive:
            continue
        row = [*F, "|", *sorted(known), "|"]
        row.extend(str(idx[x]) + ":" + ",".join(sorted(tags[x])) for x in sorted(tags))
        digest.update((" ".join(map(str, row)) + "\n").encode("ascii"))
        for i in known:
            distribution[",".join(sorted(tags.get(xs[i], set()))) or "-"] += 1
            if xs[i] in tags:
                classes.add(key(F, i))
            else:
                complement.add(key(F, i))
        totals["with extension"] += bool(tags)
        totals["with two"] += len(tags) == 2
        totals["two known, neither generated"] += len(known) == 2 and not tags
    print("extra rules", dict(sorted(totals.items())))
    print("all rule profiles", sorted(distribution.items()))
    print(
        "sextuple classes reached", len(classes), "unreached", len(complement - classes)
    )
    print("bases.txt SHA-256", digest.hexdigest())
    assert len(classes) == 4485 and not (complement - classes)
    assert totals["with extension"] == 26710 and totals["with two"] == 90
    assert totals["two known, neither generated"] == 0
    assert (
        digest.hexdigest()
        == "a3cc0ad3aa3467fa3e510a3a69e47273f80399765b04e7b7d23e1624ddc34a7f"
    )
    print("outside extensions by additional rules: 0")
