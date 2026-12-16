from itertools import product, permutations, combinations
from functools import lru_cache
from collections import Counter
import sys
n=5
def perm(i,p):
    return sum(1<<j for k,j in enumerate(p) if i>>k&1)
perms=[[perm(i,p) for i in range(32)] for p in permutations(range(n))]
def orbit(S):
    for p in perms:
        for i in S:
            yield tuple(sorted(p[s^i] for s in S))
def canon(S):return min(orbit(S))
def full(S):return all(len({s>>i&1 for s in S})>1 for i in range(n))
def classes(k):
    seen=set()
    for c in combinations(range(1,32),k-1):
        S=(0,)+c
        if S not in seen and full(S):
            seen.update(orbit(S));yield S
