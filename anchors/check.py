"""Verify every emitted edge, reconstruct sign orbits and find all triangles."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
import subprocess


def square(z):
    return z >= 0 and all(isqrt(k)**2 == k for k in (z.numerator,z.denominator))


def magnitudes(Q):
    # Independently enumerate primitive Pythagorean triangles by their legs
    # m^2-n^2, 2mn. Euclid parameters of unlike parity, with m > n.
    for n in range(1, isqrt(Q//2)+1):
        for m in range(n+1, isqrt(Q-n*n)+1, 2):
            if gcd(m,n)==1:
                yield 4*m*n*(m*m-n*n), (m*m+n*n)**2


def read_edges(text, Q):
    edges=set()
    for row in text.splitlines():
        a,b,c,d = map(int,row.split())
        x,y = F(a,b),F(c,d)
        assert 0 < x < 1 and 0 < abs(y) < 1 and (b,a)<(d,abs(c))
        assert x.denominator==b and y.denominator==d and d<=Q**2
        assert all(square(1+t) and square(1-t) for t in (x,y))
        assert square(1+x*y)
        assert (x,y) not in edges
        edges.add((x,y))
    return edges


def triangles(edges):
    adj=defaultdict(set)
    for x,y in edges:
        for a,b in ((x,y),(-x,-y)):
            adj[a].add(b)
            adj[b].add(a)
    for x in adj:
        adj[x].add(-x)
    # Omitted vertices have exactly their opposite as neighbor; no triangles.
    for x in adj:
        for y in adj[x]:
            if x<y:
                for z in adj[x] & adj[y]:
                    if y<z:
                        yield x,y,z


def summary(edges, count):
    tri=sorted(triangles(edges))
    irregular=[(x,y,z) for x,y,z in tri if x+y+z+x*y*z]
    print(f'magnitudes={count} vertices={2*count} edges={count+2*len(edges)} '
          f'triangles={len(tri)} irregular={len(irregular)}')
    for row in irregular:
        print('irregular',*row)
    if tri:
        print('smallest triangle by height:',*min(tri,key=lambda t:max(x.denominator for x in t)))
    assert not irregular, 'Review irregular triangles separately'
    # Any four-clique would give two regular triangles sharing an edge.
    assert len({uv for t in tri for uv in combinations(t,2)})==3*len(tri)


def test(exe):
    # Direct numerator scan for all reduced fractions with denominator <= 625.
    naive={F(a,b) for b in range(2,626) for a in range(1,b)
           if gcd(a,b)==1 and square(1+F(a,b)) and square(1-F(a,b))}
    assert naive=={F(*x) for x in magnitudes(25)}
    # All pairs with both signs; no congruence filters, no C++ arithmetic.
    for Q in (1,4,5,13,205,965,10000,13000):
        data=subprocess.check_output([exe,str(Q)],text=True)
        actual=read_edges(data,Q)
        vs=sorted(magnitudes(Q),key=lambda p:p[::-1])
        brute=set()
        for (a,b),(c,d) in combinations(vs,2):
            for s in (1,-1):
                k=b*d+s*a*c
                if isqrt(k)**2==k:
                    brute.add((F(a,b),F(s*c,d)))
        assert actual==brute,(Q,actual^brute)
        if Q==965:
            assert len(list(triangles(actual)))>=2
    print('Direct fraction and pair scans passed, including a block boundary.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Do not disable assertions.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--test', type=Path, help='path to compiled pairs executable')
    p.add_argument('--edges', type=Path)
    p.add_argument('--Q',type=int,default=10_000_000)
    opt=p.parse_args()
    if opt.test:
        test(opt.test.resolve())
    if opt.edges:
        summary(read_edges(opt.edges.read_text(),opt.Q), sum(1 for _ in magnitudes(opt.Q)))
    if not (opt.edges or opt.test):
        p.error('supply --test or --edges')
