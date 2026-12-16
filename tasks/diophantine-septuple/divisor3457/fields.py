"""Exclude small quadratic fields for the residual S3457 degree-two classes.

The proof uses the elementary local restrictions on norms x^2-d*y^2.
The binary performs only an odd-valuation pre-sieve. The Python pass
checks every output, including primes dividing d outside the input support.
"""
import argparse
from collections import Counter
import json
from math import isqrt, prod
from pathlib import Path
import subprocess
from search import D


def squareclass(x):
    return (-1 if x < 0 else 1)*prod(p for p in D.primes if D.vp(x,p)%2)


def coordinates(k):
    return [squareclass(prod(row[i] for j,row in enumerate(D.basis) if (k>>j)&1))
            for i in range(5)]


def factors(d):
    d = abs(d)
    f = []
    p = 2
    while p*p <= d:
        if d%p == 0:
            d //= p
            if d%p == 0:
                return None
            f.append(p)
        p = p+1 if p==2 else p+2
    if d>1:
        f.append(d)
    return f


def class2(a):
    e = D.vp(a,2)
    return (e%2, (a//2**e)%8)


def norms2(d):
    if d%8 == 1:
        return {(v,u) for v in range(2) for u in (1,3,5,7)}
    # For primitive x,y and nonsplit squarefree d the valuation is <= 2.
    return {class2(x*x-d*y*y) for x in range(32) for y in range(32) if (x|y)&1}


def odd_places(delta):
    return [p for p in D.primes[1:] if any(a%p==0 for a in delta)]


def obstruction(delta, d):
    f = factors(d)
    if f is None or d == 1:
        return "not a quadratic radicand"
    if d<0 and min(delta)<0:
        return "real"
    norms = norms2(d)
    if not all(class2(a) in norms for a in delta):
        return "dyadic"
    for p in odd_places(delta):
        if pow(d,(p-1)//2,p) not in (0,1):
            return "odd valuation"
    for p in f:
        if p==2:
            continue
        for a in delta:
            # At a ramified odd prime the unit part of a norm is square
            # in even valuation and -d/p times a square in odd valuation.
            unit = a if a%p else (a//p)*(-d//p)
            if pow(unit,(p-1)//2,p) != 1:
                return "ramified"
    return None


def presieve(binary, H, cases):
    lines = [str(H)]
    for k,sign,ps in cases:
        lines.append(" ".join(map(str, (k,sign,len(ps),*ps))))
    p = subprocess.run([binary], input="\n".join(lines)+"\n", text=True,
                       capture_output=True, check=True)
    records = iter(p.stdout.splitlines())
    for k,sign,ps in cases:
        hits = []
        while True:
            i,d = map(int,next(records).split())
            assert i==k
            if not d:
                break
            assert 0<d*sign<=H and d%4 and (d<0 or isqrt(d)**2 != d)
            assert all(pow(d,(p-1)//2,p) in (0,1) for p in ps)
            hits.append(d)
        yield k, sign, hits
    assert next(records,None) is None


def control(binary):
    cases = [(i, s, ps) for i,ps in enumerate([
        [], [3,5,7], [5,17,2411342179], [3,11,101,311,11743,2411342179]])
        for s in (-1,1)]
    H=131153
    for (i,s,ps),(k,sign,hits) in zip(cases,presieve(binary,H,cases),strict=True):
        assert (i,s)==(k,sign)
        expected = [s*t for t in range(1,H+1) if t%4 and (s<0 or isqrt(t)**2!=t)
                    and all(pow(s*t,(p-1)//2,p) in (0,1) for p in ps)]
        assert hits == expected
    print("Eight signed field-sieve comparisons passed")


def screen(binary,H):
    delta = {k:coordinates(k) for k in range(32,128)}
    cases = [(k,s,odd_places(v)) for k,v in delta.items()
             for s in (1,-1) if s==1 or min(v)>0]
    rows = []
    survivors = []
    for k,sign,hits in presieve(binary, H, cases):
        counts = Counter()
        for d in hits:
            reason = obstruction(delta[k],d)
            if reason:
                assert reason not in ("odd valuation","real")
                counts[reason] += 1
            else:
                survivors.append((k,d))
        rows.append({"mask": k,"sign": sign,"hits": hits,"excluded": dict(counts)})
    print(len(cases), "signed cases,", sum(len(row["hits"]) for row in rows),
          "pre-sieve hits,", len(survivors), "surviving local norms")
    print("smallest survivors", sorted(survivors,key=lambda x: abs(x[1]))[:12])
    return {"limit": H, "survivors": sorted(survivors), "rows": rows}


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("sieve", type=Path)
    ap.add_argument("--limit", type=int, default=10**10)
    ap.add_argument("--output", type=Path)
    args=ap.parse_args()
    D.check_data()
    control(args.sieve.resolve())
    result=screen(args.sieve.resolve(),args.limit)
    if args.output:
        args.output.write_text(json.dumps(result,indent=1)+"\n")


if __name__ == "__main__":
    main()
