"""Compact rank-4 certificate for every nonzero Selmer class of S3457.
Reads the seven square-class rows. Selmer membership and completeness of the
list are separate inputs, verified by the genus2 rank checker.
"""
import json
import sys
from fractions import Fraction
from itertools import product
from functools import reduce
from operator import xor
from math import isqrt
primes=(29,31,37,59,73,83,139,151)
expected=((73,51,62,100),(217,132,254,231),(212,20,124,135),(142,13,109,108),
          (39,152,128,159),(220,226,181,97),(84,4,15,18))
def byte(q):
    x=Fraction(q)
    y=x.numerator*x.denominator
    b=0
    for i,p in enumerate(primes):
        assert y%p and all(p%d for d in range(2,isqrt(p)+1))
        b |= int(pow(y,(p-1)//2,p)==p-1)<<i
    return b
def check(filename):
    sel=json.load(open(filename))['selmer']['basis']
    assert [r['label']for r in sel]==['T1','T2','T3','T4','D0','eps_1','eps_2']
    B=tuple(tuple(map(byte,r['coords'][:4]))for r in sel)
    assert B==expected
    for j in range(1,128):
        v=[reduce(xor,[row[k]for i,row in enumerate(B)if j>>i&1])for k in range(4)]
        assert all(reduce(xor,[a for i,a in enumerate(v)if h>>i&1]) for h in range(1,16))
    print("S3457: 127 x 15 nonzero tests, using eight good primes")
if __name__=='__main__':
    if not __debug__:raise SystemExit("Assertions required")
    check(sys.argv[1])
