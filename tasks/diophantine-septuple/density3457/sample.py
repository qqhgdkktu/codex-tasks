"""Factorization-free square-class tests on the original CSV and all its pairs."""
import csv
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions required")

def square(q):
    if q<0:
        return False
    m=q.numerator*q.denominator
    return isqrt(m)**2==m

def dimension(row):
    # Count the kernel of (Z/2)^5 -> Q*/Q*^2 by testing all subset products.
    products=[Q(1)]
    for x in row[1:]:
        products.extend([p*(x/row[0]) for p in products])
    n=sum(map(square,products))
    assert n and n&(n-1)==0
    return len(row)-n.bit_length()

def main():
    path=Path(__file__).resolve().parents[1]/"last-pair/tables/screen.csv"
    assert sha256(path.read_bytes()).hexdigest()==(
        "c744cfa36006fcf6364039c704e44a83ff2f8f9d7917a66e64fb0b53966330d7")
    assert square(Q(0)) and not square(Q(-1)) and dimension([Q(1),Q(4)])==0
    counts=Counter()
    seen=set()
    with path.open() as f:
        for record in csv.DictReader(f):
            v=list(map(Q,record['canonical_values'].split()))
            assert len(v)==len(set(v))==6 and all(v)
            assert all(square(1+x*y) for x,y in combinations(v,2))
            tag=record['id']
            assert tag not in seen
            seen.add(tag)
            r=dimension(v)
            counts[r]+=1
            if tag=='S3457' or r==2:
                print(tag,r)
            if tag=='S3457':
                assert r==5
    assert len(seen)==4485 and 'S3457' in seen
    assert counts=={2:1,3:77,4:1644,5:2763}
    print(len(seen),'rows',sorted(counts.items()))

if __name__=="__main__":
    main()
