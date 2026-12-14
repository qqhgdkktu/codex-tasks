"""Small independent boundary tests for the second-edition programs."""
from itertools import product
from math import isqrt
from pathlib import Path
import subprocess
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'obstruction'))
from prime_patterns import parameters


class RevisionTests(unittest.TestCase):
    def test_complete_small_grid(self):
        def prime(x):
            return x>=2 and all(x%k for k in range(2,isqrt(x)+1))
        for X in (57,58,59,100,1000):
            expected=[]
            for p,q in product(range(5,X//2+1,24),range(5,X+1,24)):
                if (2*p+q)%3:
                    continue
                r,s=2*p-q,(2*p+q)//3
                if r%24==5 and s%24==13 and all(map(prime,(p,q,r,s))):
                    expected.append((p,q,r,s))
            self.assertEqual(list(parameters(X)),expected)
        self.assertEqual(list(parameters(58)),[(29,53,5,37)])

    def test_wrong_packet_fails_before_decompression(self):
        result=subprocess.run([sys.executable,'families/mask849.py','README.md'],
                              cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
        self.assertNotEqual(result.returncode,0)
        self.assertIn('Expected revision 14',result.stderr)

    def test_disabled_assertions(self):
        for script in ('families/dyadic.py','families/mask849.py','obstruction/prime_patterns.py'):
            result=subprocess.run([sys.executable,'-O',script],cwd=ROOT,
                                  stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
            self.assertNotEqual(result.returncode,0)
            self.assertIn('assertions',result.stderr)


if __name__=='__main__':
    unittest.main()
