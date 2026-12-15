"""Exact sanity checks for HEIGHT.md. This is not a formal proof.

Run without arguments for the short forms, constants and small-order residue
tests. Add --direct receipt.json to compare the census with triangular numbers.
"""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, isqrt
from pathlib import Path
import argparse
import json


def check(ok, *detail):
    if not ok:
        raise ArithmeticError(detail)


def binomial(a, n):
    b = F(1)
    for i in range(n):
        b *= (a-i)/(i+1)
    return b


def short_forms():
    # A, B, C in order of increasing powers, leading degree and coefficient,
    # denominator exponent, bound on four times the radical coefficients.
    rows = [
        ((-2,), (1,), (1,), 2, F(-1, 4), 0, 4),
        ((0,-1), (-1,), (1,), 3, F(1, 8), 1, 4),
        ((0,-4), (-2,1), (2,1), 5, F(1, 32), 2, 12),
        ((-64,0,-40), (32,-34,7), (32,34,7), 8, F(-15, 512), 4, 160),
    ]
    t = F(1, 10000)
    for a, b, c, m, lead, e, limit in rows:
        for j in range(m+1):
            value = F(a[j]) if j < len(a) else F(0)
            for poly, sign in ((b,-1), (c,1)):
                for i, z in enumerate(poly[:j+1]):
                    value += z*sign**(j-i)*binomial(F(1,2), j-i)
            check(value == (lead if j == m else 0), "Taylor", j, value, lead)
        norm = sum(map(abs,b+c))
        check(norm <= 146 and len(a) <= m, "tail coefficients")
        remainder = norm*t/(1-t)
        check(remainder < abs(lead) and abs(lead)+remainder < 1, "tail")
        for poly in (b,c):
            variation = sum(abs(z)*t**i for i,z in enumerate(poly) if i)
            check(4*(abs(poly[0])+variation) <= limit, "error")
            check(variation < abs(poly[0]), "radical sign")
            check(2*(len(poly)-1) <= e, "radical denominator")
        check(2*(len(a)-1) <= e+1, "rational denominator")
        if lead > 0:
            check(F(3,2)*(abs(b[0])-sum(abs(z)*t**i for i,z in enumerate(b) if i))
                  > sum(abs(z)*t**i for i,z in enumerate(c)), "error sign")
        else:
            check(b[0] > 0 and c[0] > 0, "negative form")
    print("short forms", *(row[4] for row in rows))


def constants():
    x = F(1, 49)
    check((1+F(143,100)*x)/(1-x) < 4, "Cauchy prefactor")
    check(12**2*3*(1+F(143,100)*x)**2 < 22**2, "Cauchy base")
    check(27 < 128*(1-x) and 32 < F(6,5)*27*(1-x*x), "integral bound")
    # Use p = 3 and T = p^20 after cancelling powers. All exponents
    # left on the larger side are nonnegative.
    check(3**38 >= 10000, "short forms domain")
    check(3**54*5**4 >= 1408*132**4, "overlap k=4")
    check(3**14 >= 64 and 3**12 >= 192 and 3**28 >= 2560, "overlaps")
    check(3**22 >= 64*22**4, "last overlap")
    check(3**28 > 36000000 and 3**32 > 10000, "nearby norm and I")
    # The real Matveev coefficient with log(4)<2 and sqrt(3)<2.
    check(F(7,5)*30**6*3**4*2*4**2*3 < 10**13, "Matveev")
    check(2*10**90-100 > 10**59*(1+92*3), "logarithmic cutoff")
    print("rational bounds and overlaps passed")


def residue_row(k, i, j, x):
    # Residue at j, after division by sqrt(1+j*x). Use the degree-k
    # polynomial formula in the appendix. The powers j are nodes 0,-1,1.
    degree = k+int(i == j)-1
    values = [binomial(F(2*k+1, 2), r)*x**r*(1+j*x)**(k-r)
              for r in range(degree+1)]
    for node in (0,-1,1):
        if node == j:
            continue
        exp = k+int(i == node)
        series = [F((-1)**r*comb(exp+r-1,r), (j-node)**(exp+r))
                  for r in range(degree+1)]
        values = [sum(values[d-r]*series[r] for r in range(d+1))
                  for d in range(degree+1)]
    return values[degree]


def determinant(m):
    return sum((-1)**sum(order[i] > order[j] for i,j in combinations(range(3),2))
               *m[0][order[0]]*m[1][order[1]]*m[2][order[2]]
               for order in permutations(range(3)))


def residue_checks():
    # 3k+1 samples determine a polynomial of degree at most 3k.
    # The chosen x have nonintegral reciprocals.
    for k in range(1, 9):
        constant = None
        for t in range(103, 103+3*(3*k+1), 3):
            x = F(9, t*t)
            matrix = [[residue_row(k, i, j, x) for j in (0,-1,1)] for i in (0,-1,1)]
            for row in matrix:
                check(all((p*2**(3*k-1)*t**(2*k)).denominator == 1 for p in row),
                      "denominator", k, t)
            c = determinant(matrix)/x**(3*k)
            check(c and (constant is None or c == constant), "determinant", k, t)
            constant = c
    print("residue matrix samples at k = 1 through 8 passed")


def triangular(v):
    r = (isqrt(8*v+1)-1)//2
    return r*(r+1)//2 == v


def direct(path):
    data = json.loads(path.read_text())
    bound = 50000
    expected = {(p,c) for p,c,*_ in data["small"]+data["middle"] if c <= bound}
    found = set()
    tested = 0
    for p in range(3,2001,2):
        n = (p*p-1)//8
        check(triangular(n*(2*n+1)), "initial pair", p)
        entries = [c for c in range(1,bound+1) if c not in (n,2*n)
                   and triangular(n*(c+1)) and triangular(n*(2*c+1))]
        found.update((p,c) for c in entries)
        for c,d in combinations(entries,2):
            tested += 1
            check(not triangular(c*d+n), "counterexample", p, c, d)
    check(found == expected, "direct disagreement", found ^ expected)
    below = sum(8*c < p*p-1 for p,c in found)
    check((len(found),tested,below) == (28,20,4), "direct counts")
    print("direct triples", len(found), "pairs", tested, "below n", below)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", type=Path, metavar="RECEIPT")
    args = parser.parse_args()
    short_forms()
    constants()
    residue_checks()
    if args.direct:
        direct(args.direct)
