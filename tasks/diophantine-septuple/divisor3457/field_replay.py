"""Alternative exhaustive field sieve using cyclic bit sets in GMP.

Only the original seven basis vectors, the prime support and the field
ledger are inputs. The C++ sieve and the local norm checker are not used.
"""
from math import isqrt, prod
import json
from pathlib import Path
from gmpy2 import mpz, xmpz, jacobi
from search import D, HERE

WIDTH = 1 << 19


def period(p, sign):
    # The bit at t is set iff sign*t is a square modulo p, including 0.
    z = xmpz(0)
    z[0] = 1
    for t in range(1,p):
        if jacobi(sign*t,p)==1:
            z[t] = 1
    row = mpz(z)
    size = p
    while size < WIDTH+p:
        row |= row << size
        size *= 2
    return row


def active(mask):
    vector = [prod(int(item["coords"][i]) for j,item in enumerate(D.sel_basis)
                   if (mask>>j)&1) for i in range(5)]
    def odd(n,p):
        n = abs(n)
        while n % (p*p)==0:
            n //= p*p
        return n%p==0
    return min(vector)>0, [p for p in D.primes if p>2 and any(odd(a,p) for a in vector)]


def replay(ledger):
    H = ledger["limit"]
    assert H==10**10
    table = {(r["mask"],r["sign"]):r["hits"] for r in ledger["rows"]}
    assert len(table)==len(ledger["rows"])==120
    count = 0
    for sign in (1,-1):
        bitmap = {p:period(p,sign) for p in D.primes if 2<p<=15000}
        for mask in range(32,128):
            allow_negative,ps = active(mask)
            if sign<0 and not allow_negative:
                continue
            early = [p for p in ps if p in bitmap]
            late = [p for p in ps if p not in bitmap]
            row = []
            for start in range(1,H+1,WIDTH):
                n = min(H+1-start, WIDTH)
                z = (mpz(1)<<n)-1
                for p in early:
                    z &= bitmap[p] >> (start%p)
                    if not z:
                        break
                for j in xmpz(z).iter_set():
                    a = start+j
                    if a%4==0 or (sign>0 and isqrt(a)**2==a):
                        continue
                    d = a*sign
                    if all(jacobi(d,p)>=0 for p in late):
                        row.append(d)
            assert row==table.pop((mask,sign)), (mask,sign,row)
            count += len(row)
            if mask%16==15:
                print("sign",sign,"through mask",mask,"cumulative hits",count,flush=True)
    assert not table and count==521
    print("All 120 signed searches and 521 pre-sieve hits reproduced independently in GMP.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    D.check_data()
    replay(json.loads((HERE/"fields.json").read_text()))
