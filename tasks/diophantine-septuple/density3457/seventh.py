"""No dependence even after adding -1 to S3457 and a putative seventh entry."""
import csv
import sys
from pathlib import Path
from math import prod,isqrt,gcd
from itertools import combinations

if not __debug__:
    raise SystemExit("Assertions required")
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"unbounded/twists"))
import hilbert as H

def data():
    assert all(p>=2 and all(p%q for q in range(2,isqrt(p)+1)) for p in H.DIVISORS)
    T=H.source(ROOT/"unbounded/S3457.csv")
    coeff=[]
    for a in T[1:]:
        b=a.numerator*a.denominator
        sf=prod(p for p in H.factors(b) if H.split(b,p)[0]%2)
        assert abs(b)%sf==0 and isqrt(abs(b)//sf)**2==abs(b)//sf
        coeff.append(sf if b>0 else -sf)
    classes=[1,-1]
    for b in coeff:
        classes += [a*b//(gcd(a,b)**2) for a in classes]
    assert len(set(classes))==128
    return T,classes

def cover(T,classes):
    H.TWIST=tuple(sorted(set.union(*(H.factors(b) for b in classes))))
    models=[H.Triple(''.join(i),T) for i in combinations('0123456',3)]
    for j,d in enumerate(classes):
        for model in models:
            if model.verify(d)==2:
                yield j,d,model.code
                break
        else:
            raise AssertionError((j,d))

def check():
    T,classes=data()
    with Path(__file__).with_name("seventh.csv").open(newline="") as stream:
        certificate=[(int(m),int(d),I) for m,d,I in list(csv.reader(stream))[1:]]
    computed=list(cover(T,classes))
    assert computed==certificate and len(computed)==128
    assert len({I for m,d,I in computed})==19
    print("S3457 signed classes: 128, witness triples: 19, Kummer bound: 2")

if __name__=="__main__":
    check()
