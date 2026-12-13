"""Lower rank bounds for Jacobians formed by deleting one of six factors.

With no argument check the 66 sextuples in jets.json.
With a census CSV, check the 4388 rows. Use ../catalogue.py to pin the input.
Append --build to send a regenerated table to standard output.
"""
from directions import Model, ExceptionalChart, times
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod
from pathlib import Path
import argparse
import csv
import json

HERE = Path(__file__).resolve().parent
HEAD = 'id,omission,p,n0,a0,b0,nt,at,bt,det'
PRIMES = tuple(p for p in range(13, 150) if all(p%d for d in range(2, isqrt(p)+1)))

def red(v,p):
    return v.numerator * pow(v.denominator,-1,p) % p

def vector(A,v,p):
    # Recenter x = v + u, dividing y by a square root at v. This common
    # scalar does not matter, but the second coordinate MUST include v.
    b = [red(a/(1+a*v),p*p) for a in A]
    if len(set(j%p for j in [*b,0])) != 6:
        raise ValueError('bad reduction')
    f = [1]
    for a in b:
        f = times(f, [1,a])
    f = [j % (p*p) for j in f]
    n = Model(f,p,p).order()
    M = Model(f,p,p*p)
    for D in M.translations():
        try:
            E = M.shifted(D,n)
            x,y = M.direction(D,E)
            return n,x,(y+x*red(v,p))%p
        except ExceptionalChart:
            continue
    raise ValueError('no translation found')

def test(T,i,p):
    assert p in PRIMES
    t = T[i]
    A = T[:i]+T[i+1:]
    if not all(red(a,p) and red(1+a*t,p) for a in A):
        raise ValueError('not all units')
    n0,x,y = vector(A,Q(0),p)
    nt,z,w = vector(A,t,p)
    det = (x*w-y*z)%p
    if not det:
        raise ValueError('dependent leading terms')
    return p,n0,x,y,nt,z,w,det

def search(T,i):
    for p in PRIMES:
        try:
            return test(T,i,p)
        except ValueError:
            continue
    raise ArithmeticError('No witness in the chosen range')

def rows(source):
    if source:
        for r in csv.DictReader(Path(source).open()):
            yield r['id'],tuple(map(Q,r['entries'].split()))
    else:
        for r in json.loads((HERE/'jets.json').read_text()):
            yield r['id'],tuple(map(Q,r['T']))

def run(source, build):
    if build:
        print(HEAD)
    else:
        with (HERE/'omissions.csv').open() as fp:
            r = csv.reader(fp)
            assert ','.join(next(r)) == HEAD
            certificates = {(row[0],int(row[1])):tuple(map(int,row[2:])) for row in r}
        assert len(certificates) == 26326
    exceptions = set()
    labels = set()
    primes = set()
    for name,T in rows(source):
        assert name not in labels
        labels.add(name)
        assert len(T) == len(set(T)) == 6 and 0 not in T
        for a,b in combinations(T,2):
            h = 1+a*b
            assert h>=0 and isqrt(h.numerator*h.denominator)**2 == h.numerator*h.denominator
        for i in range(6):
            if -1/T[i] in T:
                exceptions.add((name,i+1))
                continue
            if build:
                data = search(T,i)
                print(name,i+1,*data,sep=',',flush=True)
            else:
                data = certificates[name,i+1]
                assert test(T,i,data[0]) == data
            primes.add(data[0])
    if not build:
        assert len(labels) == (4388 if source else 66)
        assert exceptions == ({('S4133',1),('S4133',6)} if source else set())
        if source:
            assert exceptions.isdisjoint(certificates)
        print('Rank at least two for',6*len(labels)-len(exceptions),'omissions from',len(labels),'rows. Largest prime',max(primes))
        print('Omissions with a branch point instead of the second class',sorted(exceptions))

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('source',nargs='?')
    ap.add_argument('--build',action='store_true')
    ns = ap.parse_args()
    run(ns.source,ns.build)
