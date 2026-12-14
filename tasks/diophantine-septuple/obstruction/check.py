"""Recompute both published data files and test the local filters and examples."""
import csv
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
import unittest

from descent import class2, dyadic_classes, rank_bound
from shapes import certified
from symmetric import first, symmetric_entries


def rows(name):
    with (Path(__file__).parent / name).open(encoding='ascii') as f:
        reader = csv.reader(f)
        next(reader)
        return [tuple(map(int,row)) for row in reader]


def square(x):
    return x >= 0 and all(isqrt(k)**2 == k for k in (x.numerator,x.denominator))


class Checks(unittest.TestCase):
    def test_tables(self):
        shapes = list(certified(100))
        self.assertEqual(shapes, rows('shapes.csv'))
        self.assertEqual(len(shapes), 1146)
        self.assertEqual(sum(r[2] for r in shapes), 19)
        self.assertEqual([r[:2] for r in shapes if r[3]], [(16,9)])
        self.assertEqual(sum(gcd(m,n) == 1 for m in range(2,101)
                             for n in range(1,m)), 3043)
        symmetric = list(first(1000))
        self.assertEqual(symmetric, rows('symmetric.csv'))
        self.assertEqual(sum(r[-1] for r in symmetric), 136)
        self.assertEqual(symmetric[-1][:2], (11764680,39400729))

    def test_dyadic_classes(self):
        # Direct samples in Q_2, including both near-root and large-denominator cases.
        for m,n in [(2,1),(4,3),(16,9),(49,1),(289,49),(17,15)]:
            roots = (0,-n*n,-m*m)
            local = dyadic_classes(roots)
            self.assertEqual(len(local), 8)
            for x in range(-500,501):
                for den in (1,4,16,64,256):
                    ds = [x-e*den for e in roots]
                    if not all(ds):
                        continue
                    a,b,c = map(class2,ds)
                    if a ^ b ^ c == 0:
                        self.assertIn(a | b << 3,local)

    def test_small_positive_controls(self):
        # Four distinct nonzero squares with equal outer and inner sums
        # force positive rank by the shape lemma. Enumerate them directly.
        sums = {}
        for a,b in combinations(range(1,51),2):
            sums.setdefault(a*a+b*b, []).append((a*a,b*b))
        ratios = set()
        for pairs in sums.values():
            for ab,cd in combinations(pairs,2):
                a,b,c,d = sorted(ab+cd)
                ratios.add(F(c-a,b-a))
        self.assertIn(F(16,5),ratios)
        for q in ratios:
            self.assertGreater(rank_bound(q.numerator,q.denominator),0)

    def test_each_square_shape_is_inhabited(self):
        for m,n,is_square,_ in rows('shapes.csv'):
            if not is_square:
                continue
            q = F(m,n)
            w = F(isqrt(m),isqrt(n))
            # The other intersection of v=1+s(u-w) with the conic.
            for slope in range(2,10):
                u = w+2*((1+q)*slope-w)/(1-(1+q)*slope*slope)
                if u <= 0 or u*u in (q,1/q):
                    continue
                a,d = -1/u,u
                h = (d-a)/(1+q)
                core = (a,a+h,a+q*h,d)
                self.assertEqual(len(set(core)),4)
                self.assertNotIn(0,core)
                self.assertTrue(all(square(1+x*y) for x,y in combinations(core,2)))
                break
            else:
                self.fail(f'failed to exhibit shape {q}')

    def test_symmetric_height_order(self):
        # Independent check of the first small denominator slice.
        expected = []
        for k in range(1,101):
            h = k*k
            for z in range(1,k):
                p = h-z*z
                if gcd(p,h) == 1 and isqrt(h+p)**2 == h+p:
                    expected.append((h,p,h+p,h-p))
        self.assertEqual(symmetric_entries(100),sorted(expected))

    def test_endpoint_and_maximal_examples(self):
        self.assertEqual(rank_bound(16,9),0)
        self.assertEqual(rank_bound(4,3),0)
        self.assertEqual([0,9,16,25],[x*x for x in (0,3,4,5)])
        for core,shape in [
            (['-1','-24/25','24/25','1'], F(49)),
            (['-9/2','-5/2','-16/9','2/9'],F(49,36)),
        ]:
            a,b,c,d = map(F,core)
            self.assertTrue(all(square(1+x*y) for x,y in combinations((a,b,c,d),2)))
            self.assertEqual(a+d,b+c)
            self.assertEqual((c-a)/(b-a),shape)
            self.assertEqual(rank_bound(shape.numerator,shape.denominator),0)


if __name__ == '__main__':
    unittest.main()
