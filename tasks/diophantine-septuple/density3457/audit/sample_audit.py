#!/usr/bin/env python3
"""Independent Sage verification of the square-class dimensions in a CSV."""
import csv
from collections import Counter
import hashlib
from itertools import combinations
from pathlib import Path
import sys
from sage.all import QQ
if not __debug__:
    raise SystemExit('Enable assertions')
path=Path(sys.argv[1])
assert hashlib.sha256(path.read_bytes()).hexdigest()=='c744cfa36006fcf6364039c704e44a83ff2f8f9d7917a66e64fb0b53966330d7'
distribution=Counter()
seen=set()
values=set()
with path.open() as f:
    for row in csv.DictReader(f):
        tt=tuple(sorted(map(QQ,row['canonical_values'].split())))
        assert len(set(tt))==6 and all(tt)
        assert tt not in values and tuple(-t for t in reversed(tt)) not in values
        values.add(tt)
        assert row['id'] not in seen
        seen.add(row['id'])
        assert all((u*v+1).is_square() for u,v in combinations(tt,2))
        # Incrementally build a basis for the ratio squareclasses, taking
        # numerically largest entry as base and testing group membership.
        basis=[]
        span=[QQ(1)]
        for t in tt[:-1]:
            ratio=t/tt[-1]
            if not any((ratio/s).is_square() for s in span):
                basis.append(ratio)
                span=span+[s*ratio for s in span]
        assert len(span)==2**len(basis)
        distribution[len(basis)]+=1
        if row['id']=='S3457':
            assert len(basis)==5
        if len(basis)==2:
            print(row['id'],tt)
assert len(values)==4485 and 'S3457' in seen
assert distribution=={2:1,3:77,4:1644,5:2763}
print('Unique up to signs',len(seen),'distribution',distribution)
