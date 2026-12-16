"""Elementary local constraints for conjugate points on the split quintic.

The seven masks and radicands come from the neighbouring field search.
All subsequent computations use integers or fractions and the given conics.
The bit at position zero of an equation is its constant term.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
import argparse
import csv
import json
import re

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
SOURCE = BASE / "unbounded" / "genus2" / "certificates" / "fast_cert.json"


def xor(items):
    result = 0
    for v in items:
        result ^= v
    return result


def parity(x, y):
    return (x & y).bit_count() & 1


def valuation(x, p):
    assert x
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def unit_bit(x, p):
    """Quadratic character of the unit part, coded by 0 or 1."""
    u = x // p**valuation(x, p)
    return int(pow(u, (p-1)//2, p) != 1)


def symbol(x, p):
    return valuation(x, p) % 2 + 2*unit_bit(x, p)


def radical(n, support):
    """Signed squarefree representative, verifying the supplied support."""
    assert n
    result = 1 if n > 0 else -1
    n = abs(n)
    for p in support:
        v = valuation(n, p)
        if v % 2:
            result *= p
        n //= p**v
    assert n == 1
    return result


def factor_squarefree(n):
    assert abs(n) > 1
    n = abs(n)
    primes = []
    p = 2
    while p*p <= n:
        if n % p == 0:
            primes.append(p)
            n //= p
            assert n % p
        p = 3 if p == 2 else p+2
    if n > 1:
        primes.append(n)
    return primes


def model():
    data = json.loads(SOURCE.read_text())
    with (BASE / "unbounded" / "S3457.csv").open() as f:
        row = next(csv.reader(f))
    a = list(map(Q, row[1].split()))
    assert row[0] == "S3457" and len(set(a)) == 6 and all(a)
    c = data["curve"]
    assert a == list(map(Q, c["sextuple"]))
    W = list(map(int,c["quintic_roots"]))
    R = Q(c["P0_W"])
    slope = (W[0]-R)*(a[0]-a[-1])
    assert slope and len(set(W)) == len(W) == 5
    assert W == [R+slope/(r-a[-1]) for r in a[:-1]]
    leading = prod(R-r for r in W)
    assert leading > 0
    t = leading.numerator*leading.denominator
    assert isqrt(t)**2 == t
    S = data["selmer"]["support"]
    assert sorted(set(S)) == S and S[0] == 2
    assert all(p>=2 and all(p%q for q in range(2,isqrt(p)+1)) for p in S)
    for x,y in combinations(W,2):
        radical(x-y,S)
    basis = data["selmer"]["basis"]
    assert [r["label"] for r in basis] == ["T1","T2","T3","T4","D0","eps_1","eps_2"]
    vectors = [list(map(int,r["coords"])) for r in basis]
    assert all(len(v)==5 and radical(prod(v),S)==1 for v in vectors)
    return W,S,vectors


def inputs():
    W,S,vectors = model()
    norms = json.loads((HERE / "norms.json").read_text())
    cases = sorted((k,int(d),triples) for d,(k,triples) in norms.items())
    ledger = json.loads((BASE / "divisor3457" / "fields.json").read_text())
    assert ledger["limit"]==10**10
    assert [[k,d] for k,d,_ in cases] == sorted(ledger["survivors"])
    return W,S,vectors,cases


def target(k,vectors,S):
    assert 32 <= k < 128
    return [radical(prod(v[j] for i,v in enumerate(vectors) if k>>i & 1),S)
            for j in range(5)]


def square_root(d,p):
    """Choose the smaller root modulo an odd split prime by Tonelli-Shanks."""
    assert unit_bit(d,p)==0 and d%p
    e = valuation(p-1,2)
    h = (p-1) >> e
    t,x = pow(d,h,p),pow(d,(h+1)//2,p)
    a = next(z for z in range(2,p) if unit_bit(z,p))
    c = pow(a,h,p)
    while t != 1:
        u,j = t,0
        while u != 1:
            u = u*u%p
            j += 1
        assert j < e
        v = pow(c, 1 << (e-j-1), p)
        x = x*v%p
        c = v*v%p
        t = t*c%p
        e = j
    assert (x*x-d)%p==0
    return min(x,p-x)


def pack(entries, width):
    return sum(a << (width*i) for i,a in enumerate(entries))


def gamma_split(delta, triples, d, p):
    root = square_root(d,p)
    result = []
    for (x,y,z),a in zip(triples,delta[:4],strict=True):
        if (x+y*root)%p:
            result.append(symbol(x+y*root,p))
        else:
            assert (x-y*root)%p
            result.append(symbol(a,p)^symbol(x-y*root,p))
    return pack(result,2)


def images(W,p,inert):
    """An upper set for the five square classes of w-W_i.

    Select a nearest root, keep all ties, and allow arbitrary unit signs
    for the distinct leading residues. The product of the five is square.
    """
    cap = max(valuation(x-y,p) for x,y in combinations(W,2))
    result = {(0,)*5}  # negative valuation
    for a in W:
        for t in range(cap+3):
            scale = p**t
            fixed,groups = {},defaultdict(list)
            for i,b in enumerate(W):
                if (b-a)%scale:
                    fixed[i] = symbol(a-b,p) & (1 if inert else 3)
                else:
                    groups[((b-a)//scale)%p].append(i)
            for mask in range(1<<len(groups)):
                vals = [fixed.get(i,0) for i in range(5)]
                for j,group in enumerate(groups.values()):
                    for i in group:
                        vals[i] = t%2 + 2*((mask>>j)&1)
                if xor(vals)==0:
                    result.add(tuple(vals))
    return result


def options(W,delta,triples,d,p):
    assert p>2 and d%p
    inert = unit_bit(d,p)
    table = images(W,p,inert)
    goal = [symbol(v,p) for v in delta]
    if inert:
        assert all((u&1)==0 for u in goal)
        assert all(z%p for x,y,z in triples)
        return 1, {pack([v&1 for v in row[:4]],1) for row in table
                   if all((v&2)==u for v,u in zip(row,goal))}
    shift = gamma_split(delta,triples,d,p)
    local = {pack(row[:4],2) for row in table}
    g = pack(goal[:4],2)
    return 2, {z^shift for z in local if z^g in local}


def echelon(rows):
    basis = {}
    for value in rows:
        while value:
            i = value.bit_length()-1
            if i not in basis:
                basis[i] = value
                break
            value ^= basis[i]
    return list(basis.values())


def columns(generators,p,width):
    """One packed coefficient row for each of the 4*width local bits."""
    values = [symbol(q,p) for q in generators]
    return [sum(((v>>j)&1)<<i for i,v in enumerate(values)) << (k*len(values))
            for k in range(4) for j in range(width)]


def equation(local_rows,selector,options):
    right = {parity(selector,v) for v in options}
    assert len(right)==1
    left = xor(r for i,r in enumerate(local_rows) if selector>>i & 1)
    return (left<<1) | right.pop()


def constraints(p,generators,width,choices):
    assert choices
    base = min(choices)
    ann = echelon(x for x in range(1,1<<(4*width))
                  if all(parity(x,y^base)==0 for y in choices))
    local_rows = columns(generators,p,width)
    return [(p,x,equation(local_rows,x,choices)) for x in ann]


def witness(rows):
    """Recover a set of equations with sum 0=1, grouped by prime."""
    pivots = {}
    for j,(_,_,v) in enumerate(rows):
        bits = 1<<j
        while v>1:
            k = v.bit_length()-1
            if k not in pivots:
                pivots[k] = (v,bits)
                break
            x,which = pivots[k]
            v ^= x
            bits ^= which
        if v==1:
            grouped = defaultdict(int)
            for i,(p,selector,_) in enumerate(rows):
                if (bits>>i)&1:
                    grouped[p] ^= selector
            return dict(grouped)
    raise ArithmeticError("the rows do not give a contradiction")


def ranks(rows):
    return [len(rows),len(echelon(r>>1 for _,_,r in rows)),
            len(echelon(r for _,_,r in rows))]


def case(W,S,k,d,delta,triples):
    support = sorted(set(S+factor_squarefree(d)))
    generators = [-1]+support
    assert len(triples)==4 and radical(prod(delta),support)==1
    for u,(x,y,z) in zip(delta[:4],triples,strict=True):
        assert z and gcd(x,y,z)==1 and x*x-d*y*y==u*z*z
    local,rows = {},[]
    for p in support:
        if p==2 or d%p==0:
            continue
        width,choices = options(W,delta,triples,d,p)
        local[p] = width,choices
        rows.extend(constraints(p,generators,width,choices))
    restricted = [e for e in rows if e[0]>=53]
    selected = witness(restricted)
    proof = []
    for p,selector in sorted(selected.items()):
        width,choices = local[p]
        eq = equation(columns(generators,p,width),selector,choices)
        proof.append([p,selector,eq])
    assert xor(eq for _,_,eq in proof)==1
    result = dict(mask=k,radicand=d,delta=delta,generators=generators,
                  variables=4*len(generators),places=len(local),system=ranks(rows),
                  places_from_53=sum(p>=53 for p in local),
                  system_from_53=ranks(restricted),proof=proof)
    for _,rank,augmented in (result["system"],result["system_from_53"]):
        assert augmented==rank+1
    return result


def run():
    W,S,vectors,cases = inputs()
    output = []
    for k,d,triples in cases:
        row = case(W,S,k,d,target(k,vectors,S),triples)
        print(k,d,row["variables"],row["places"],row["system"],
              row["places_from_53"],row["system_from_53"],len(row["proof"]))
        output.append(row)
    return output


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,help="write a fresh JSON certificate instead of comparing")
    args = ap.parse_args()
    data = run()
    if args.out:
        with args.out.open("x") as f:
            json.dump(data,f,indent=1)
            f.write("\n")
    else:
        assert json.loads((HERE/"certificates.json").read_text())==data
        source = (HERE/"Rows.lean").read_text()
        entries = re.search(r"def casesData : List \(Nat × List Nat\) :=\s*\[([^\]]+)\]",source)
        expected = ",".join(f"({d},rows{d})" for d in (c["radicand"] for c in data))
        assert entries and "".join(entries[1].split())==expected
        for case_data in data:
            d = case_data["radicand"]
            proof = [r for p,l,r in case_data["proof"]]
            assert all(0<eq<1<<297 for eq in proof)
            match = re.search(r"def rows"+str(d)+r" : List Nat :=\s*(\[[0-9,\s]+\])",source)
            assert match and json.loads(match[1])==proof
        print("All seven JSON witnesses and the Lean input lists agree.")


if __name__=="__main__":
    main()
