"""Check an exact rational Diophantine 7-tuple. No packages or network needed."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
import json
from math import isqrt
from pathlib import Path
import re
import sys


def parse(data, size=7):
    if not isinstance(data, list) or len(data)!=size:
        raise ValueError(f'expected a JSON list of {size} strings')
    out = []
    for i, item in enumerate(data, 1):
        if not isinstance(item,str) or not re.fullmatch(r'[+-]?[0-9]+(?:/[+-]?[0-9]+)?', item):
            raise ValueError(f'entry {i} must be an integer or fraction string')
        n, _, d = item.partition('/')
        if d and int(d)==0:
            raise ValueError(f'entry {i} has denominator zero')
        x = Fraction(int(n),int(d or '1'))
        if not x:
            raise ValueError(f'entry {i} is zero')
        if x in out:
            raise ValueError(f'entry {i} repeats a rational value')
        out.append(x)
    return out


def root(q):
    if q < 0:
        return None
    r = Fraction(isqrt(q.numerator), isqrt(q.denominator))
    return r if r*r==q else None


def audit(xs):
    for (i, x), (j, y) in combinations(enumerate(xs,1),2):
        q = 1+x*y
        yield i, j, q, root(q)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('path',type=Path)
    parser.add_argument('--size',type=int,choices=(6,7),default=7,
                        help='use 6 only for sextuple controls')
    opt=parser.parse_args()
    # User-supplied local research files can contain arbitrarily long integers.
    if hasattr(sys, 'set_int_max_str_digits'):
        sys.set_int_max_str_digits(0)
    try:
        xs=parse(json.loads(opt.path.read_text(encoding='utf-8')),opt.size)
    except (ValueError,OSError) as exc:
        parser.error(str(exc))
    passed=0
    for i,j,q,r in audit(xs):
        print(f'{i} {j}   1+xy = {q}   ' + ('NOT SQUARE' if r is None else f'root = {r}'))
        passed+=r is not None
    total=opt.size*(opt.size-1)//2
    print(f'{passed}/{total} pairs; {opt.size} distinct nonzero rationals')
    return int(passed!=total)


if __name__=='__main__':
    sys.exit(main())
