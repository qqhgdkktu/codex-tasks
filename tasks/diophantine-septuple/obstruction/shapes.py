"""Emit affinely normalized four-point patterns excluded by split 2-descent."""
from math import gcd, isqrt
import argparse
import csv
import sys
from descent import rank_bound


def square(n):
    return isqrt(n)**2 == n


def certified(limit):
    for m in range(2,limit+1):
        for n in range(1,m):
            if gcd(m,n) != 1 or rank_bound(m,n) != 0:
                continue
            q_square = square(m) and square(n)
            endpoint = q_square and square(m+n)
            yield m,n,int(q_square),int(endpoint)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--limit',type=int,default=100)
    args = parser.parse_args()
    if args.limit < 2:
        parser.error('limit must be at least 2')
    write = csv.writer(sys.stdout,lineterminator='\n').writerow
    write(['m','n','q_is_square','endpoint_possible_by_shape'])
    for row in certified(args.limit):
        write(row)


if __name__ == '__main__':
    main()
