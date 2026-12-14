"""Small positive and negative controls for the research note."""
import unittest
from fractions import Fraction as Q
from itertools import combinations
from descent import certified, dimension, torsion_ok, count_mod
from products import blockers, torsion, root
from spacing import incompatible, search
from triples import events, avoids, primitive
from verify import inputs, residues, verify


class Controls(unittest.TestCase):
    def test_positive_rank(self):
        # x=25/4, y=75/8 on x(x-5)(x+5).
        x,y = Q(25,4),Q(75,8)
        self.assertEqual(y*y,x*(x-5)*(x+5))
        self.assertEqual(dimension(-5,5),3)
        self.assertFalse(certified(-5,5))
        # x=1 is an admissible shift, with both pair products nonzero.
        self.assertFalse(certified(3,8))
        self.assertFalse(certified(-1,3))

    def test_special(self):
        self.assertEqual(count_mod(4,9,7),8)
        self.assertTrue(certified(4,9))
        self.assertFalse(torsion_ok(1,4))
        self.assertTrue(certified(2,3))
        self.assertFalse(certified(9,4))

    def test_small_grid(self):
        d = 8
        graph = incompatible([(4,9),(2,3),(-1,1)],d)
        rejected,live = search(graph,d,4)
        brute = set()
        for row in combinations([i for i in range(-d,d+1) if i],4):
            if max((*row,0))-min((*row,0))>d:
                continue
            p = {x*y for x,y in combinations(row,2)}
            if all(not p.intersection(graph.get(x,())) for x in p):
                brute.add(row)
        self.assertTrue(brute and sum(rejected))
        self.assertEqual({tuple(sorted(u)) for u in live},brute)
        self.assertIn(36,graph[16])
        self.assertNotIn(18,graph.get(8,()))

    def test_reciprocal_roots(self):
        self.assertEqual(torsion(Q(2),Q(3)),3)
        self.assertEqual(torsion(Q(3,4),Q(5,4)),4)
        self.assertEqual(torsion(Q(3,5),Q(4,5)),4)
        self.assertEqual(torsion(Q(5,3),Q(17,9)),0)
        self.assertIn(Q(4,5),set(blockers(Q(3,5))))
        self.assertEqual(root(Q(0)),0)
        self.assertIsNone(root(Q(-1)))
        self.assertIsNone(root(Q(2)))

    def test_specialization(self):
        self.assertEqual(primitive((0,Q(2,3),Q(-4,3),0)),(1,-2))
        self.assertFalse(avoids((1,7),7,[0]))  # a pole could be a root
        self.assertFalse(avoids((1,-1),7,[1]))
        self.assertTrue(avoids((1,-1),7,[0,2]))
        a,b,c = (Q(49,16),),(Q(49,324),),(Q(1,4),)
        self.assertEqual([k for k,f in events(a,b,c) if not f],[3])

    def test_residues(self):
        rows,ts = inputs()
        self.assertEqual(residues(ts['S0658'],41)[0],[0,14])
        self.assertIn(pow(36,-1,43),residues(tuple(Q(i*i) for i in range(1,7)),43)[0])
        # Five leading coefficients in the same nonsquare class, -1 square.
        self.assertIn(-1,residues(tuple(map(Q,(2,5,6,7,8,0))),13)[0])
        a = dict(rows[0],second='0')
        with self.assertRaises(AssertionError):
            verify(a,ts[a['id']])


if __name__=='__main__':
    unittest.main()
