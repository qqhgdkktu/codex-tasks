"""Produce the regular-fifth support profile of each failed pair.
Reconstruct the auxiliary graph by evaluating the symmetric polynomial.
"""
import csv
from collections import Counter
from itertools import combinations
from math import prod
from fractions import Fraction as Q
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'general'))
import data

def reg(T):
    assert len(T)==5
    return (sum(T)-prod(T))**2==4*(1+sum(a*b for a,b in combinations(T,2))+sum(prod(t) for t in combinations(T,4)))

def main(folder):
    h=Counter()
    with open('profiles.csv','w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(('id','regular_base','low','high','common','omitted_for_x','omitted_for_y'))
        for label,B,x,y in data.load(folder)[1]:
            V=B+(x,y)
            G={i:set() for i in range(7)}
            for i,j in combinations(range(7),2):
                if reg(tuple(V[k] for k in range(7) if k not in (i,j))):
                    G[i].add(j)
                    G[j].add(i)
                    assert i>=5 or j>=5
            supports=[{i for i in range(5) if reg(B[:i]+B[i+1:]+(z,))} for z in (x,y)]
            S,T=supports
            assert S==G[6]-{5} and T==G[5]-{6}
            key=int(reg(B)),*sorted((len(S),len(T))),len(S&T)
            assert key[0]==int(5 in G[6])
            h[key]+=1
            out.writerow((label,*key,*(' '.join(str(i+1) for i in sorted(t)) for t in supports)))
    print('profiles',sorted(h.items()))
    assert h=={(0,0,1,0):14,(0,0,2,0):3,(0,1,1,0):47,(0,1,2,0):26,(1,0,1,0):2}

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled.')
    main(Path(sys.argv[1]))
