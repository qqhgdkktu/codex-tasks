"""Compare the C++ and Python sieve tables, and check the printed example."""
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations as choose
from pathlib import Path
import sys,json

def check(ok):
    if not ok:
        raise ArithmeticError("independent comparison failed")

def run(grid,counted):
    table=json.loads(Path(grid).read_text())
    lines=Path(counted).read_text().splitlines()
    check(int(lines[0].split()[-1])==table["pythagorean"])
    check(int(lines[-1].split()[-1])==table["square_tests"])
    rows=[]
    for line in lines[1:-1]:
        m,n,c,i,j=map(int,line.split())
        check(m*m+n*n==c*c)
        rows.append([m,n,i,j])
    check(sorted(rows)==table["hits"])
    a=list(map(Q,["119/120","-64/255","225/136","-811416375/1803721922",
                  "10924438/4197615","-922749440/2433039099","2368411749/1077855080"]))
    misses=[]
    for i,j in choose(range(7),2):
        x=1+a[i]*a[j]
        b=x.numerator*x.denominator
        if b<0 or isqrt(b)**2!=b:
            misses.append((i,j))
    check(misses==[(3,4),(5,6)])
    print("Both complete tables match. Printed example fails only",misses)

if __name__=="__main__":
    run(*sys.argv[1:])
