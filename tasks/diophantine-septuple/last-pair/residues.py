"""Write local projective conditions for the S3457 numerator bound.
Usage: python3 residues.py [control]. All constants are in this file.
"""
from fractions import Fraction as Q
import sys
from itertools import combinations
from math import isqrt,prod
T=tuple(map(Q,('-181808800736923360/103234096766200689 -55/36 -27/20 '
 '1472041960599823717/3004892616524890580 5/9 '
 '16496323485300585792/29072855521122340205').split()))
FORCE=(11,13,31,37,59,73,239)
SPLIT=(229,359,307,397,571,599)
CHECK=(103,71,199,191,151,109,107,43,41,29,293,181,173,149,139,131,127,113)
def red(x,p):
    return x.numerator*pow(x.denominator,-1,p)%p
def compatible(x,y):
    t=1+x*y
    return t>=0 and isqrt(t.numerator*t.denominator)**2==t.numerator*t.denominator
def main(control=False):
    assert len(set(T))==6 and 0 not in T and all(compatible(x,y) for x,y in combinations(T,2))
    X=list(T)
    first,split,check=FORCE,SPLIT,CHECK
    if control:
        X.remove(Q(-27,20))
        first,split,check=(),SPLIT[:3],CHECK
    assert len(set(first+split+check))==sum(map(len,[first,split,check]))
    M=prod(first)
    F=prod(split)
    print(len(first),len(split),len(check))
    for p in first+split+check:
        assert p>5 and all(p%d for d in range(2,isqrt(p)+1))
        assert all(x.denominator%p for x in X),p
        sq={r*r%p for r in range(p)}
        C=[red(x,p) for x in X]
        slopes=[u for u in range(1,p) if all(((u-1)**2+red(Q(36,5),p)*a*u)%p in sq for a in C)]
        if p in first:
            # At infinity, two nonzero coefficients have opposite characters.
            assert {a in sq for a in C if a}=={True,False}
            # No nonzero finite residue of a putative seventh survives.
            assert not [u for u in range(1,p) if all((1+a*u)%p in sq for a in C)]
            assert not slopes
        assert {pow(x,-1,p) for x in slopes}==set(slopes)
        print(p,len(slopes),*slopes)
    print('M',M,'Q',F,'MQ',F*M,'floor(MQ/10)',F*M//10,file=sys.stderr)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled.')
    main(sys.argv[1:]==['control'])
