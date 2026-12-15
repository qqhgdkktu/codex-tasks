"""Second implementation of the arithmetic replay (no imports from check_range.py).
Uses Pythagorean parameters, a scalar recurrence, matrix powers, and
explicit sets of squares instead of the Euler tests used by the producer.
Usage: python3 -I -B replay.py receipt.json
"""
from itertools import product
from math import gcd, isqrt
from collections import defaultdict
from pathlib import Path
import json
import sys


def check(ok, *message):
    if not ok:
        raise ValueError(message)


def prime(p):
    return p > 1 and all(p % i for i in range(2, isqrt(p)+1))


def primitive_starts():
    data = defaultdict(list)
    for u in range(1, isqrt(2000)+1):
        for v in range(u):
            if (u+v) % 2 == 0 or gcd(u, v) != 1:
                continue
            m = u*u-v*v+2*u*v
            for h in range(1, 2000//m+1, 2):
                p = m*h
                if p < 3:
                    continue
                for sign in (-1, 1):
                    t = sign*h*(u*u-v*v-2*u*v)
                    s = h*(u*u+v*v)
                    if t == -p:
                        continue
                    check(t*t+p*p == 2*s*s and s <= p and gcd(s, t) == h, p, t, s)
                    data[p].append((t, s, h, u, v, sign))
    return data


def small_factor_check(p, seed, j):
    t, s, h, u, v, sign = seed
    factors = []
    for z, x, y in product((-1, 1), repeat=3):
        for _ in range(j):
            x, y = 3*x-4*y, 3*y-2*x
        factors.append(4*h*u*u-2*y-z-sign*x)
    mod = (p*p-1)//2
    acc = 1
    for f in factors:
        acc = acc*f % mod
    check(acc == 0, "divisor obstruction", p, t, s, j)
    return int(0 in factors)


def terms(p, seed, bound):
    t, s = seed[:2]
    a, b = s, 2*t+3*s
    D = p*p-1
    j = 1
    while b < bound:
        if b*b % D == 1:
            c = (b*b-1)//D - 1
            if c > 0 and c != D//8 and c != D//4:
                yield c, b, j
        a, b = b, 6*b-a
        j += 1


def breaks_divisibility(p, ss):
    D = p*p-1
    for t, s, h, *_ in ss:
        if h == p:
            continue
        a, b = start = (s % D, (2*t+3*s) % D)
        while True:
            if a*a % D == 1:
                return True
            a, b = b, (6*b-a) % D
            if (a, b) == start:
                break
    return False


def matrix(A, B, q):
    a,b,c,d=A
    e,f,g,h=B
    return ((a*e+b*g)%q,(a*f+b*h)%q,(c*e+d*g)%q,(c*f+d*h)%q)


def power(m, q):
    r = (1, 0, 0, 1)
    for digit in bin(m)[2:]:
        r = matrix(r, r, q)
        if digit == "1":
            r = matrix(r, (0, 1, -1, 6), q)
    return r


def signed_identity(A, q):
    return A in ((1,0,0,1), (q-1,0,0,q-1))


def check_ladder(data, starts, small):
    # On a prime field the permitted values are enumerated directly.
    # Check every survivor modulo 5040 without relying on the claimed list.
    active = {(p,c,t,s): set(range(5040))
              for p,c in small for t,s,*_ in starts[p]}
    for q in [48] + data['base_primes']:
        check(q == 48 or (q > 2 and prime(q)), "base prime", q)
        check(signed_identity(power(5040,q), q), "base period", q)
        squares = {i*i % q for i in range(q)}
        for (p,c,t,s), J in active.items():
            if not J or (q == 48 and p != 7) or (q != 48 and (p*p-1)%q == 0):
                continue
            a, b = s, (2*t+3*s)%q
            if q != 48:
                inv = pow(p*p-1, -1, q)
            for j in range(max(J)+1):
                if j in J:
                    if q == 48:
                        valid = (a*a-p*p) % q == 0
                    else:
                        valid = (8*c*(a*a-p*p)*inv+p*p) % q in squares
                    if not valid:
                        J.remove(j)
                a, b = b, (6*b-a)%q
    claimed = {(p,c,t,s):set(js) for p,c,t,s,js in data["base"]}
    check(active == claimed and len(active) == len(data["base"]), "base receipt")
    for (p,c,t,s), js in active.items():
        check({j % 2520 for j in js} == ({0, 2519} if t == p else set()), p, c, t, js)

    M = 2520
    for ell, qs in data["lifts"]:
        check(prime(ell) and ell > 2, "multiplier", ell)
        # Test both residue families, including j = -1 mod M.
        live = {(p,c,r):set(range(1,ell)) for p,c in small for r in (0,-1)}
        for q in qs:
            check(prime(q) and q > 2 and signed_identity(power(M*ell, q), q), "period", q)
            sq = {a*a % q for a in range(q)}
            A = power(M, q)
            for (p,c,r), J in live.items():
                if not J or (p*p-1)%q == 0:
                    continue
                inv = pow(p*p-1, -1, q)
                a, b = p % q, (5*p if r == 0 else p) % q
                for j in range(1, max(J)+1):
                    a, b = (A[0]*a + A[1]*b)%q, (A[2]*a + A[3]*b)%q
                    if j in J and (8*c*(a*a-p*p)*inv+p*p)%q not in sq:
                        J.remove(j)
        check(not any(live.values()), "lift", ell)
        M *= ell
    check(data['modulus'] == M and M > 10**99, "index coverage")
    print("base rows", len(active), "lifts", len(data["lifts"]), "digits", len(str(M)))


def load_receipt(path):
    def integers_only(value):
        if type(value) is list:
            return all(integers_only(item) for item in value)
        return type(value) is int

    def unique_keys(items):
        result = dict(items)
        check(len(result) == len(items), "duplicate receipt key")
        return result

    data = json.loads(path.read_text(), object_pairs_hook=unique_keys)
    fields = {"odd_parameters", "split", "starts", "small", "middle", "base_primes",
              "base", "lifts", "modulus", "tested_pairs"}
    check(type(data) is dict and data.keys() == fields, "receipt fields")
    check(all(integers_only(v) for v in data.values()), "receipt requires exact integers")
    check([ell for ell, _ in data["lifts"]] == [n for n in range(11,242) if prime(n)],
          "lift list")
    check(len(data["base_primes"]) == len(set(data["base_primes"])) == 58,
          "base prime count")
    return data


def main():
    data = load_receipt(Path(sys.argv[1]))
    starts = primitive_starts()
    ps = sorted(starts)
    check(ps == list(range(3,2001,2)) and len(ps) == data['odd_parameters'], "parameters")
    check(sum(map(len, starts.values())) == data["starts"], "start count")
    splits = [p for p in ps if prime(p) and p%8 in (1,7)]
    check(splits == data["split"], "split list")
    bad = [p for p in splits if breaks_divisibility(p, starts[p])]
    check(len(bad) == 88, "split count")
    print("split primes", len(splits), "with failed divisibility", len(bad))
    print("exception list", *bad)
    results = {}
    small = []
    zeros = 0
    claimed = {(p,c):(t,k,N) for p,c,t,k,N in data["middle"]}
    for p in ps:
        for seed in starts[p]:
            for c, s, j in terms(p, seed, p**20):
                t = isqrt(2*s*s-p*p)
                check(t*t == 2*s*s-p*p, p, c)
                if t >= p**20:
                    continue
                zeros += small_factor_check(p, seed, j)
                if t*t <= 27*p**6:
                    check(c < 10**13 and c*((p*p-1)//8) < 10**18, p, c)
                    small.append((p,c))
                    continue
                t0, k, goal = claimed[p,c]
                def low(z):
                    return 16*p*p*t*t*(22*t*t)**z

                check(t0 == t and 1 <= k <= 573, "medium", p, c)
                check(4*low(k+1)*(6*p**6)**k <= (5*t**4)**k, "overlap", p, c)
                check(k == 1 or 4*low(k)*(6*p**6)**(k-1) > (5*t**4)**(k-1),
                      "nonminimal order", p, c, k)
                count = 0
                for other in starts[p]:
                    for d, x, _ in terms(p, other, low(k)//t+1):
                        if x*t >= low(k) or d <= c:
                            continue
                        value = 8*c*d+p*p
                        if value % 16 in (0,1,4,9) and value % 7 in (0,1,2,4):
                            check(isqrt(value)**2 < value, "extension", p, c, d)
                        count += 1
                check(count == goal and (p,c) not in results, p, c, count, goal)
                results[p,c] = (t,k,count)
    check(results == claimed and len(results) == len(data["middle"]), "medium census")
    check(sorted(small) == sorted(map(tuple,data["small"])), "small census")
    check(sum(n for _,_,n in results.values()) == data["tested_pairs"], "pair count")
    check((len(small), len(results), data["tested_pairs"], zeros) == (48,915,44102,5),
          "census totals")
    split_counts = (sum(p in bad for p,_ in small),
                    sum(p in bad for p,_ in results),
                    sum(row[2] for (p,_),row in results.items() if p in bad))
    check(split_counts == (15,166,13432), "exceptional subset", split_counts)
    print("exceptional subset", *split_counts)
    print("small",len(small),"medium",len(results),"pairs",data["tested_pairs"],"zero factors",zeros)
    check_ladder(data, starts, small)
    print("all arithmetic checks passed")


if __name__ == "__main__":
    main()
