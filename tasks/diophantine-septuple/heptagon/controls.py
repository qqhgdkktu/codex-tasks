"""Recheck the forum's four-point criterion independently on a pinned CSV.

No network with two arguments (bank and census CSV or supplement ZIP).
Without arguments, read public supplements in memory. No code from the
supplement is evaluated, and no data are written to the project.
"""
from collections import Counter
import csv
from fractions import Fraction as Q
import hashlib
from io import BytesIO, StringIO
from itertools import combinations as choose, combinations_with_replacement, product
from math import isqrt, prod
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile

URL = "https://rstation.ai/api/v1/papers/diophantine_septuple_155/versions/1/supplement"
SHA = "042b247765b5ac8fcd700e229efe419acd5bd25630eec10cb53f4dc3c9451adc"


def check(ok, *msg):
    if not ok:
        raise ArithmeticError(msg)


def bank(which):
    url, name, sha = (URL, "as_canonical.csv", SHA) if which == 1 else (
        URL.replace("_155/versions/1", "_191/versions/2"), "sextuples.csv",
        "d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496")
    if len(sys.argv) > which:
        buf = Path(sys.argv[which]).read_bytes()
    else:
        buf = subprocess.check_output(["curl", "-q", "-fsSL", "--max-time", "75", url])
    if buf[:2] == b"PK":
        with ZipFile(BytesIO(buf)) as z:
            check(z.getinfo(name).file_size < 2000000)
            buf = z.read(name)
    check(hashlib.sha256(buf).hexdigest() == sha)
    return csv.DictReader(StringIO(buf.decode()))


def root(z):
    if z < 0:
        return None
    h = z.numerator * z.denominator
    x = isqrt(h)
    return Q(x, z.denominator) if x*x == h else None


def regular(t):
    return ((sum(t)-(prod(t) if len(t) == 5 else 0))**2 ==
            4*(1+sum(prod(r) for k in (2, 4) for r in choose(t, k))))


def parabola_signs(base, four):
    """Yield sign choices modulo simultaneous negation, with distinct x."""
    ys = [root(prod(1+a*x for a in base)) for x in four]
    check(all(y is not None and y > 0 for y in ys), base, four)
    c = [y/prod(x-v for v in four if x != v) for x, y in zip(four, ys)]
    for sign in product((-1, 1), repeat=3):
        if c[0]+sum(z*b for z, b in zip(c[1:], sign)) == 0:
            yield (1,)+sign


def gibbs_test():
    # Example and relation from Philip Gibbs's MathOverflow answer.
    t = tuple(map(Q, "249/2048 3720/6241 715/384 369/128 38/3 920/3".split()))
    check(len(set(t)) == 6 and 0 not in t)
    check(all(root(1+x*y) is not None for x, y in choose(t, 2)))
    for abc in choose(t, 3):
        rest = tuple(x for x in t if x not in abc)
        def term(a, b):
            return sum(a)+prod(a)*(2+sum(x*y for x, y in choose(b, 2)))
        def rad(a):
            return prod(1+x*y for x, y in choose(a, 2))
        check((term(abc, rest)-term(rest, abc))**2 == 4*rad(abc)*rad(rest))
    print("Gibbs sextuple: all 15 squares and all 10 unordered splits verified.")


def jets(base, t):
    terms = [1+a*t for a in base]
    f0 = prod(terms)
    f1 = sum(a*prod(terms[j] for j in range(3) if j != i) for i, a in enumerate(base))
    f2 = sum(a*b for a, b in choose(base, 2))+3*prod(base)*t
    f3 = prod(base)
    r = root(f0)
    check(r is not None and r > 0)
    s = f1/(2*r)
    u = (f2-s*s)/(2*r)
    return r, s, u, (f3-2*s*u)/(2*r)


def tangent_cases(base, args, x, y):
    """Hermite interpolation. One sign per distinct abscissa.
    The cubic coefficient is the sum of the residues of the interpolant
    divided by prod(X-x_i), including multiple factors.
    """
    series = {t: jets(base, t) for t in args}
    for four in combinations_with_replacement(args, 4):
        if (x not in four and y not in four) or len(set(four)) == 4:
            continue
        cells = list(dict.fromkeys(four))
        coeff = []
        for t in cells:
            count = four.count(t)
            q = list(series[t][:count])
            for w in four:
                if w == t:
                    continue
                for j in range(count):
                    q[j] = (q[j]-(q[j-1] if j else 0))/(t-w)
            coeff.append(q[-1])
        for signs in product((-1, 1), repeat=len(cells)-1):
            if coeff[0]+sum(c*s for c, s in zip(coeff[1:], signs)) == 0:
                chosen = dict(zip(cells, (1,)+signs))
                yield four, tuple(chosen[z] for z in four)


def interpolate(base, args):
    """Signed indices on 0, the other two good entries, and the failed pair."""
    for four in choose(args, 4):
        for signs in parabola_signs(base, four):
            yield tuple(s*(args.index(z)+1) for z, s in zip(four, signs))
    for four, signs in tangent_cases(base, args, args[3], args[4]):
        yield tuple(s*(args.index(z)+1) for z, s in zip(four, signs))


def census():
    best, lone, triangle, seen = [], Counter(), [], set()
    edges = 0
    for row in bank(2):
        t = tuple(map(Q, row["entries"].split()))
        tag = row["id"]
        key = min(tuple(sorted(t)), tuple(sorted(-x for x in t)))
        check(len(set(t)) == 6 and 0 not in t and key not in seen, tag)
        seen.add(key)
        check(all(root(1+x*y) is not None for x, y in choose(t, 2)), tag)
        dual = {(x, y) for x, y in choose(t, 2) if root(x*y-1) is not None}
        edges += len(dual)
        if any(set(choose(v, 2)) <= dual for v in choose(t, 3)):
            triangle.append(tag)
        for p in (2, 3):
            if sum(x.denominator % p == 0 for x in t) == 1:
                lone[p] += 1
        if min(map(abs, t)) >= 1:
            best.append((min(map(abs, t)), tag))
    check(len(seen) == 4388)
    check(sorted(tag for _, tag in best) == ["S0729", "S0730", "S0731", "S0765"])
    check(all(a > 1 for a, _ in best) and max(best)[0] > Q(11, 10))
    check(edges == 128 and not triangle and not lone)
    print("Sextuples", len(seen), "all large", sorted(tag for _, tag in best))
    print("Largest minimum", max(best)[1], str(max(best)[0]))
    print("Minus-one edges counted per row", edges, "triangles in rows", triangle)
    print("Exactly one pole at 2 or 3", lone[2], lone[3])


def main():
    gibbs_test()
    census()
    seen, missed, single, hist = set(), [], [], Counter()
    count = both = total = 0
    hist_B = Counter()
    clean = Counter()
    tangents = 0
    without = []
    for row in bank(1):
        t = tuple(map(Q, row["entries_sorted"].split()))
        tag = row["id"]
        key = min(tuple(sorted(t)), tuple(sorted(-x for x in t)))
        check(len(set(t)) == 7 and 0 not in t and key not in seen, tag)
        seen.add(key)
        failures = [(x, y) for x, y in choose(t, 2) if root(1+x*y) is None]
        check(len(failures) == 1, tag)
        x, y = failures[0]
        core = tuple(v for v in t if v not in (x, y))
        quartets, fifths = ([frozenset(s) for s in choose(t, k) if regular(s)]
                            for k in (4, 5))
        regular4, regular5 = len(quartets), len(fifths)
        # Only the regularity polynomials are tested here. The failed
        # edge is retained. These seven-sets are not Diophantine.
        B = [frozenset(s) for s in choose(t, 4)
             if frozenset(s) not in quartets and not any(set(s) < r for r in fifths)]
        hist_B[len(B)] += 1
        check(any(len(a & b) == 3 and a & b <= set(core) for a, b in choose(B, 2)))
        clean[min(sum(set(s) < r for r in fifths) for s in choose(core, 3))] += 1
        check((regular4, regular5) == (int(row["R4"]), int(row["R5"])), tag)
        hist[regular5] += 1
        n = b = d = 0
        for triple in choose(core, 3):
            args = (Q(0),) + tuple(v for v in core if v not in triple) + (x, y)
            total += 5 * 8
            for hit in interpolate(triple, args):
                points = set(map(abs, hit))
                n += 1
                b += int({4, 5} <= points)
                d += int(len(points) == 4)
                tangents += int(len(points) < 4)
        if not d:
            without.append(tag)
        if not n:
            missed.append(tag)
        if not b:
            single.append(tag)
        if tag == "AS086":
            check(set(t) == set(map(Q, ("961248/1107371 373559400/514492331 "
                  "-9381/39200 -1568/1475 -2175/1888 215291/264992 "
                  "935725899/2212455200").split())))
            print("Forum 87 =", tag, "failed radicand", 1+x*y, "relations", n,
                  "R4", regular4, "R5", regular5)
        count += n
        both += b
    check(len(seen) == 92 and total == 36800)
    check((count, tangents, both) == (450, 87, 204))
    check(missed == ["AS086"] and without == ["AS031", "AS062", "AS086"])
    check(len(single) == 6 and (min(hist_B), max(hist_B)) == (19, 30))
    print("Near misses", len(seen), "R5 histogram", dict(sorted(hist.items())))
    print("Formal B range", min(hist_B), max(hist_B), "minimum regular pairs on core triples", dict(sorted(clean.items())))
    print("Distinct-abscissa signed tests", total, "without a hit", without)
    print("Relations", count, "of which with repeats", tangents, "through both", both)
    print("No relation", missed)
    print("None through both", single)


if __name__ == "__main__":
    main()
