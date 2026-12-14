"""Black-box and arithmetic regression checks; run from the project root."""
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess
import sys
import unittest

from check import audit, parse, root

ROOT=Path(__file__).resolve().parents[1]


def example(name,size):
    return parse(json.loads((ROOT/'examples'/name).read_text()),size)


class TestExact(unittest.TestCase):
    def test_domain(self):
        for invalid in (['1']*7, ['1','2','3','4','5','6','2/2'],
                        ['1','2','3','4','5','6','0/2'], ['1']*6, {},
                        ['1','2','3','4','5','6','4/0'],
                        ['1','2','3','4','5','6','2.3'],
                        ['1','2','3','4','5','6',7]):
            with self.assertRaises(ValueError):
                parse(invalid)
        self.assertEqual(parse(['+2','-6/-2','-7/3','4','5','6','7'])[1],3)

    def test_roots(self):
        self.assertEqual(root(F(0)),0)
        self.assertIsNone(root(F(-1,4)))
        self.assertIsNone(root(F(1,2)))
        self.assertIsNone(root(F(2,9)))
        big=F(10**100+7,10**70+9)
        self.assertEqual(root(big*big),big)
        self.assertIsNone(root(F((10**100+7)**2-1)))

    def test_gibbs(self):
        rows=list(audit(example('gibbs.json',7)))
        self.assertEqual(len(rows),21)
        self.assertEqual([r for r in rows if r[3] is None],
                         [(6,7,F(1948081,72900),None)])
        self.assertEqual(1948081%13,5)
        self.assertNotIn(5,{r*r%13 for r in range(13)})

    def test_sextuples(self):
        anti=list(audit(example('antipodal-six.json',6)))
        self.assertEqual(anti[0][3],0)
        self.assertTrue(all(r is not None for *_,r in anti))
        six=parse('19/12 33/4 52/3 60/2209 -495/24964 595/12'.split(),6)
        self.assertTrue(all(r is not None for *_,r in audit(six)))

    def test_cli(self):
        for args,status,marker in [
            (['examples/gibbs.json'],1,'20/21'),
            (['examples/antipodal-six.json'],2,'expected a JSON list of 7'),
            (['examples/antipodal-six.json','--size','6'],0,'15/15')]:
            result=subprocess.run([sys.executable,'check.py',*args],cwd=ROOT,
                                  capture_output=True,text=True)
            self.assertEqual(result.returncode,status)
            self.assertIn(marker,result.stdout+result.stderr)


if __name__=='__main__':
    unittest.main()
