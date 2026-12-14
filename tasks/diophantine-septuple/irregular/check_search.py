"""Independent Fraction/isqrt check of the complete recorded near-hit lists.
The absence of other outputs is checked by running search.py, not here.
"""
import json,sys
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations
from pathlib import Path

def read(line):
    return tuple(map(Q,line.split()))

def failures(a):
    if 0 in a or len(set(a))!=len(a):
        raise ValueError("not a set of nonzero rationals")
    miss=0
    for x,y in combinations(a,2):
        v=1+x*y
        n=v.numerator*v.denominator
        if n<0 or isqrt(n)**2!=n:
            miss+=1
    return miss

def canon(a):
    return min(tuple(sorted(a)),tuple(sorted(-x for x in a)))

def require(x):
    if not x:
        raise ArithmeticError("control comparison failed")

def run(path):
    seeds={read(s) for s in (path/"seeds.txt").read_text().splitlines()}
    targets={read(s) for s in (path/"targets.txt").read_text().splitlines()}
    require(len(seeds)==4486 and all(not failures(t) for t in seeds))
    require(len(targets)==92 and all(failures(t)==1 for t in targets))
    for label,number in [("regular",92),("four",81),("sum",74),("quartic",17),("half",4)]:
        data=json.loads((path/(label+".json")).read_text())
        require(not data["perfect"] and data["seeds"]==4486)
        hits=set()
        for records in data["near"].values():
            for record,(base,z) in records.items():
                a=read(record)
                t=read(base)
                require(t in seeds and canon(t+(Q(z),))==a and failures(a)==1)
                hits.add(a)
        require(len(hits)==number and hits<=targets)
        print(label,"distinct controls",len(hits),"new",len(hits-targets),"perfect",len(data["perfect"]))

if __name__=="__main__":
    run(Path(sys.argv[1]))
