"""Enumerate the first N positive x with 1+x and 1-x rational squares."""
import argparse
import csv
from math import gcd,isqrt
import sys
from descent import rank_bound


def symmetric_entries(kmax):
    rows = []
    for u in range(2, isqrt(kmax)+1):
        for v in range(1, min(u-1, isqrt(kmax-u*u))+1):
            if (u+v)%2 == 0 or gcd(u,v) > 1:
                continue
            k = u*u+v*v
            r = u*u-v*v+2*u*v
            s = abs(u*u-v*v-2*u*v)
            p, h = 4*u*v*(u*u-v*v), k*k
            if (not (0 < p < h and gcd(p,h) == 1) or
                    h+p != r*r or h-p != s*s or gcd(r,s) != 1):
                raise ArithmeticError('parametrization check failed')
            rows.append((h,p,r*r,s*s))
    return sorted(rows)


def first(count):
    kmax = 8*count
    rows = symmetric_entries(kmax)
    while len(rows) < count:
        kmax *= 2
        rows = symmetric_entries(kmax)
    for h,p,m,n in rows[:count]:
        bound = rank_bound(m,n)
        yield p,h,m,n,bound,int(bound == 0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--count',type=int,default=1000)
    args = parser.parse_args()
    if args.count < 1:
        parser.error('count must be positive')
    out = csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['x_num','x_den','q_num','q_den','rank_upper_bound','rank_zero_proved'])
    out.writerows(first(args.count))


if __name__ == '__main__':
    main()
