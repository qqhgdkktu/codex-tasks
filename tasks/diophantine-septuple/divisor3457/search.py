"""Finite search for S3457 degree-two supports in the residual Selmer classes.

Run from a checkout with the companion rank3457 and unbounded directories.
The integer lattice constructor and the initial descent data are shared
with the preceding search. The refinement and the box sieve are new here.
"""
import argparse
from collections import Counter
import json
from itertools import product
from math import gcd, prod
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
BASE = Path(os.environ.get("SEPTUPLE_ROOT", HERE.parent))
sys.path.insert(0, str(BASE / "rank3457" / "divisors"))
import divisors as D

# Each of the six consecutive blocks contains all translates by J[2].
ANCHORS = {35: 64, 60: 66, 72: 61, 87: 62, 106: 61, 118: 62}
MODULI = [(2, 16), (3, 9), (5, 5), (11, 11)] + [
    (p, p) for p in (7, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
                     59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107)
]


def additions(h):
    """Additional valuation bounds from unequal local square classes."""
    for p in D.primes:
        def colour(a):
            e = D.vp(a, p)
            u = a // p**e
            return e % 2, (u % 8 if p == 2 else pow(u, (p-1)//2, p))
        cc = list(map(colour, h))
        for i, t in enumerate(D.vdata[p]):
            a = max([v - (2 if p == 2 else 0)
                     for j, v in enumerate(t) if cc[i] != cc[j]] + [0])
            old = D.vp(h[i], p)
            a += (a + old) % 2
            if a > old:
                yield p, i, a, old


def refine(B, h):
    h = h.copy()
    for p, i, a, old in list(additions(h)):
        B = D.impose(B, p, a, D.forms[i])
        h[i] *= p**(a-old)
    assert all(D.dot(f, b) % z == 0 for b in B for f, z in zip(D.forms, h))
    return B, h


def split_test(abc, h, p):
    """Necessary local test at every simple integral projective root of U."""
    A, B, C = abc
    m = 8 if p == 2 else p
    if not (B*B-4*A*C) % p:
        return True
    for r, s in [*((x, 1) for x in range(m)), *((1, y) for y in range(0, m, p))]:
        if (A*r*r+B*r*s+C*s*s) % m:
            continue
        # U=(s X-r Y)*(j X+k Y) modulo m.
        j, k = (A, B+r*A) if s == 1 else (-B-s*C, -C)
        assert not ((j*s-A) % m or (k*s-j*r-B) % m or (-k*r-C) % m)
        q = prod(D.d)
        for a, b, w in zip(D.n, D.d, h):
            ell = r*b-s*a
            if ell % p:
                q *= ell
            else:
                u = j*a+k*b
                assert u % p
                q *= -w*u
        e = D.vp(q, p)
        unit = q // p**e
        if e % 2 or (unit % 8 != 1 if p == 2 else pow(unit, (p-1)//2, p) != 1):
            return False
    return True


def residues(B, h, Z, p, m):
    """Admissible triples modulo m, retaining the actual square scaling."""
    rows, _ = D.masks(B, Z, p, m)
    transposed = list(zip(*B))
    cache = {}
    if p == 2:
        factors = {i: 1 for i in range(1, m, 2)}
        q = 8
    else:
        q = p
        nonsq = next(i for i in range(2, p) if pow(i, (p-1)//2, p) != 1)
        factors = {i: (1 if pow(i, (p-1)//2, p) == 1 else nonsq) * pow(i, -1, p) % p
                   for i in range(1, p)}
        assert all(pow(s, (p-1)//2, p) == 1 for s in factors.values())
    result = []
    for x, row in enumerate(rows):
        for y, bits in enumerate(row):
            for z in D.bits(bits):
                v = x, y, z
                scale = factors[next(t % p for t in v if t % p)]
                key = tuple(scale*t % q for t in v)
                if key not in cache:
                    abc = tuple(D.dot(key, t) % q for t in transposed)
                    cache[key] = split_test(abc, h, p)
                if cache[key]:
                    result.append(v)
    return result


def sieve_input(limits, rules, prefix):
    lines = [" ".join(map(str, (*limits, len(rules), prefix)))]
    for m, data in rules:
        lines.append(f"{m} {len(data)}")
        lines.extend(f"{x} {y} {z}" for x, y, z in data)
    return "\n".join(lines)+"\n"


def sieve(binary, limits, rules, prefix):
    text = sieve_input(limits, rules, prefix)
    result = subprocess.run([binary], input=text, capture_output=True, text=True, check=True)
    words = result.stderr.split()
    assert len(words) == 4 and words[::2] == ["pairs", "triples"], result.stderr
    triples = [tuple(map(int, row.split())) for row in result.stdout.splitlines()]
    assert len(triples) == int(words[3])
    return int(words[1]), triples


def filter_box(binary, B, h, Z, limits, record):
    a, b, c = limits
    if b == 0:
        record["stage"] = "line"
        return [(0, 0, t) for t in (-1, 1)]
    if prod(2*v+1 for v in limits) < 20000:
        record["stage"] = "direct"
        return product(*(range(-v, v+1) for v in limits))
    if a < 1000:
        record["stage"] = "small"
        return D.candidates(B, Z, limits, Counter())
    rules = []
    for p, m in MODULI:
        data = residues(B, h, Z, p, m)
        if not data:
            record.update(stage="local", obstruction=m)
            return []
        rules.append((m, data))
        if p >= (103 if a > 500000 else 59 if a > 20000 else 37):
            break
    prefix = 4 if b > 500000 else 2 if b > 10000 else 1
    # Ordering matters only to speed. Avoid floating-point decisions.
    def density(rule):
        m, data = rule
        return D.Q(len(set((x, y) for x, y, _ in data)), m*m)
    rules[prefix:] = sorted(rules[prefix:], key=density)
    pairs, triples = sieve(binary, limits, rules, prefix)
    record.update(stage="sieve", pairs=pairs, triples=len(triples))
    return triples


def check_support(k, U):
    """Exact norm, square-class and trace tests in Q[X]/U."""
    A, B, C = U
    assert A and not D.sq(B*B-4*A*C)
    s, t = D.Q(-B, A), D.Q(-C, A)
    m, n = 0, 1
    for a in D.T:
        m, n = m*s+n-a*m, m*t-a*n
    values = [A*a*a+B*a+C for a in D.T]
    delta = [prod(v[i] for j, v in enumerate(D.basis) if (k >> j) & 1)
             for i in range(5)]
    assert all(D.sq(v/q/values[5]) for v, q in zip(values, delta))
    N = n*n+s*m*n-t*m*m
    assert N == prod(values)/A**6 and N > 0
    root = D.root(N)
    traces = [2*n+s*m+2*w for w in (root, -root)]
    if any(D.sq(x) for x in traces):
        raise RuntimeError(f"Possible rational lift at mask {k}, support {U}")
    return {"mask": k, "support": list(U)}


def run_cell(k, t, B, h, H, binary, found):
    record = {"mask": k, "tag": t}
    if not D.limits(B, H)[-1][0]:
        record["stage"] = "initial"
        return record
    det0 = abs(D.det(B))
    B, h = refine(B, h)
    record["index"] = abs(D.det(B))//det0
    bounds = D.limits(B, H)
    if not bounds[-1][0]:
        record["stage"] = "refined"
        return record
    B = [B[i] for _, i in bounds]
    limits = [v for v, _ in bounds]
    record["limits"] = limits
    Z = [[D.dot(f, b)//w for b in B] for f, w in zip(D.forms, h)]
    count = 0
    for v in filter_box(binary, B, h, Z, limits, record):
        count += 1
        if gcd(*v) != 1:
            continue
        if not all((u := D.dot(f, v)) > 0 and D.sq(u) for f in Z):
            continue
        U = tuple(D.dot(v, col) for col in zip(*B))
        if gcd(*U) == 1 and max(map(abs, U)) <= H:
            found.append(check_support(k, U))
    record["tested"] = count
    return record


def search(binary, default, masks, anchors):
    rows, found = [], []
    for k in masks:
        H = max(default, 10**anchors.get(k, 0))
        for B, h, tag in D.enumerate_cells(k):
            row = run_cell(k, tag, B, h, H, binary, found)
            rows.append(row)
            if row["stage"] == "sieve":
                print(row, flush=True)
    counts = dict(Counter(r["stage"] for r in rows))
    print("cells", len(rows), "stages", counts, "supports", len(found), flush=True)
    return {"default": default, "anchor_exponents": {str(k): v for k,v in anchors.items()},
            "summary": counts, "supports": found, "cells": rows}


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("sieve", type=Path)
    ap.add_argument("--height", type=int, default=10**42)
    ap.add_argument("--masks", type=int, nargs="+", default=list(range(32, 128)))
    ap.add_argument("--output", type=Path)
    ap.add_argument("--plain", action="store_true", help="omit higher bounds on the six anchors")
    args = ap.parse_args()
    assert args.height > 0 and len(set(args.masks)) == len(args.masks)
    assert all(32 <= k <= 127 for k in args.masks)
    D.check_data()
    D.rational()
    result = search(args.sieve.resolve(), args.height, args.masks, {} if args.plain else ANCHORS)
    if args.output:
        args.output.write_text(json.dumps(result, indent=1)+"\n")


if __name__ == "__main__":
    main()
