"""Optional corollary conditional on the published González-Jiménez–Xarles tables.

Read the two files as text only. No external program is executed. Pass the
directory containing T5.sage and 5tuples_output.m as the sole argument.
"""
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import gcd,isqrt
from pathlib import Path
import re
import sys

if not __debug__:
    raise RuntimeError('Enable assertions')


def read(folder,name,digest):
    raw = (folder/name).read_bytes()
    assert sha256(raw).hexdigest()==digest, name
    return raw.decode('ascii')


@cache
def canonical(diffs):
    d = gcd(*diffs)
    I = (0,*(u//d for u in diffs))
    return min(sum(1<<u for u in I),sum(1<<(I[-1]-u) for u in I))


def classes(folder):
    text = read(folder,'T5.sage','b1cb0a7f07973c168545b89f24e00067e39a5c0e040c85f9b032424b2751a721')
    unsolved = set(map(int,re.findall('[0-9]+',text.split('=')[1])))
    complete = {canonical(I) for I in combinations(range(1,52),4)}
    assert len(unsolved)==84749 and len(complete)==117449 and unsolved<=complete
    output = read(folder,'5tuples_output.m','4525404786ebb22938cfb80d3e39239b59a352b2ccc45bc01bcaefffc41071ce')
    counts = {}
    for line in output.splitlines():
        if ', true,' not in line:
            continue
        key,*I = map(int,re.findall('[0-9]+',line.split('}')[0]))
        assert len(I)==5 and I[0]==0 and canonical(tuple(I[1:]))==key
        assert key in complete and key not in unsolved and key not in counts
        slopes = set()
        for sol in re.findall(r'\[([^]]+)\]',line):
            sq = tuple(map(int,sol.replace(',',' ').split()))
            assert len(sq)==5 and all(v>=0 and isqrt(v)**2==v for v in sq)
            A = sq[0]
            B = sq[-1]-A
            assert all((u-A)*I[-1]==B*j for j,u in zip(I,sq))
            if B:
                g = gcd(A,B)
                slopes.add((A//g,B//g))
        counts[key]=len(slopes)
    assert Counter(counts.values())=={0:26165,1:423,2:1}
    special = {key for key,v in counts.items() if v>=2}
    assert special=={canonical((13,24,33,49))}
    assert len(complete-unsolved-counts.keys())==6111
    print('All classes, unclassified, classified by nonconstant laws:',len(complete),len(unsolved),dict(Counter(counts.values())))
    return unsolved|special


def search(allowed,limit,size):
    # Generate increasing primitive sets containing 0, up to reflection.
    def grow(T,left):
        for d in range(T[-1]+1,limit-left+2):
            if all(canonical((b-a,c-a,e-a,d-a)) in allowed for a,b,c,e in combinations(T,4)):
                R = (*T,d)
                if left>1:
                    yield from grow(R,left-1)
                elif gcd(*R)==1 and R<=tuple(d-a for a in R[::-1]):
                    yield R
    return Counter(t[-1] for t in grow((0,),size-1))


if __name__=='__main__':
    allowed=classes(Path(sys.argv[1]))
    rows=search(allowed,23,7)
    assert rows=={23:6}
    print('Seven positions through width 23:',dict(rows))
    eight=search(allowed,51,8)
    assert min(eight)==30 and sum(eight.values())==69241
    print('Eight positions through width 51:',sum(eight.values()),'first width:',min(eight))
