"""Independent witness verifier: seven lines (one signed rational per line)."""
from fractions import Fraction
from itertools import combinations
from math import isqrt
from pathlib import Path
import re,sys

def certify(lines,n=7):
    if len(lines)!=n or n not in (6,7):raise ValueError('wrong length')
    if not all(re.fullmatch(r'[+-]?\d+(?:/[1-9]\d*)?',t) for t in lines):
        raise ValueError('expected rational strings with positive denominators')
    x=list(map(Fraction,lines))
    if 0 in x or len(set(x))!=n:raise ValueError('zero or duplicate')
    cnt=0
    for i,j in combinations(range(n),2):
        p,q=x[i].as_integer_ratio()
        m,d=x[j].as_integer_ratio()
        y=Fraction(q*d+p*m,q*d)
        if y<0:raise ValueError('negative square')
        r,s=isqrt(y.numerator),isqrt(y.denominator)
        if r*r*q*d!=s*s*(q*d+p*m):raise ValueError(('failed edge',i+1,j+1,str(y)))
        cnt+=1
        print(i+1,j+1,y,Fraction(r,s))
    if cnt!=n*(n-1)//2:raise ArithmeticError('count')
    print(cnt,'squares',n,'distinct nonzero entries')
if __name__=='__main__':
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
    if len(sys.argv)==2 and sys.argv[1]=='--sample':
        import json
        certify(json.loads(Path(__file__).with_name('38081.json').read_text()),6)
    elif len(sys.argv)==1:certify([l.strip() for l in sys.stdin])
    else:raise SystemExit('usage: verify.py [--sample]')
