"""Integer co-occurrences and strict noise margin."""
from fractions import Fraction as F
from itertools import permutations, product, combinations
from math import comb
from collections import Counter
if not __debug__:raise SystemExit('Enable assertions')
q0=F('.22139222')
qa=F('.22139222157712458061741315580171')
h=2*q0/3
s=(1-4*qa/3)/(1-4*q0/3)
assert 0<s<1
margin=2*h**5*(1-s*s)
assert margin>F('8.35e-13')>2*F('4e-13')
print('strict lower bound',float(margin))
mix=[(1,(0,1,2,28,31)),(3,(0,1,6,27,29)),(4,(0,3,12,21,31)),(2,tuple(range(16)))]
profiles=[F(0)]*6
for weight,items in mix:
    counts=Counter()
    for perm in permutations(range(5)):
        image=[sum((x>>k&1)<<j for k,j in enumerate(perm)) for x in items]
        for mask in range(32):
            T=[v^mask for v in image]
            counts.update(product(T,repeat=2))
    row=[F(counts[0,2**k-1]*32,3840*len(items)) for k in range(6)]
    assert all(F(counts[i,j]*32,3840*len(items))==row[(i^j).bit_count()] for i,j in product(range(32),repeat=2))
    edges=Counter((i^j).bit_count() for i,j in combinations(items,2))
    assert all(row[k]==F(2*edges[k],len(items)*comb(5,k)) for k in range(1,6))
    print(weight,items,*(str(v) for v in row))
    profiles=[a+F(weight,10)*b for a,b in zip(profiles,row)]
assert profiles==[1]+[F(1,5)]*5
print('PASS dephasing coefficients',*(str(v) for v in profiles))
