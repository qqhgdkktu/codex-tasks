"""Select a test sextuple by the product of forcing primes below 368.
The choice is made on this finite sample, not on all rational sextuples.
"""
import csv
from math import isqrt,prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'general'))
import data
from residues import T, FORCE

def main(folder):
    X,near=data.load(folder)
    assert 'S3457' in X[data.canonical(T)]
    scores={t:[] for t in X}
    for p in range(3,368,2):
        if any(p%d==0 for d in range(2,isqrt(p)+1)):continue
        sq={r*r%p for r in range(p)}
        ok=[sum(1<<t for t in range(1,p) if (1+c*t)%p in sq) for c in range(p)]
        for t in X:
            if any(x.denominator%p==0 for x in t):continue
            co=[(x.numerator*pow(x.denominator,-1,p))%p for x in t]
            if len({c in sq for c in co if c})<2:continue
            possible=(1<<p)-2
            for c in co:possible &= ok[c]
            if not possible:scores[t].append(p)
    rank=sorted(scores,key=lambda t:(-prod(scores[t]),X[t][0]))
    assert tuple(scores[data.canonical(T)])==FORCE
    with open('screen.csv','w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(('id','M','primes','canonical_values'))
        for t in rank:out.writerow((X[t][0],prod(scores[t]),' '.join(map(str,scores[t])),' '.join(map(str,t))))
    print('sextuples',len(rank),'nontrivial',sum(bool(v) for v in scores.values()),
          'top five',[(X[t][0],prod(scores[t])) for t in rank[:5]])

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled.')
    main(Path(sys.argv[1]))
