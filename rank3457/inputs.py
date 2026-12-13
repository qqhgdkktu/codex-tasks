"""Tie the explicit mask tables and both four-cover lifts to the same input."""
import ast, itertools, json, re, sys, csv
from fractions import Fraction
from math import isqrt
from pathlib import Path
from compact import check, expected, primes

if not __debug__: raise SystemExit('Enable assertions')
H=Path(__file__).resolve().parent
G=H.parent/'unbounded/genus2/certificates'
def read(p): return json.loads(p.read_bytes())
def column(row,p):
    out=[]
    for q in row['coords']:
        a=Fraction(q)
        y=a.numerator*a.denominator
        assert y%p
        out.append(int(pow(y,(p-1)//2,p)==p-1))
    return sum(a<<i for i,a in enumerate(out))

A=read(G/'fast_cert.json')
C=read(H/'certificates/second.json')
T=list(map(Fraction,A['curve']['sextuple']))
assert T==list(map(Fraction,next(csv.reader(open(H.parent/'unbounded/S3457.csv')))[1].split()))
assert A['curve']==C['curve'] and len(set(T))==6 and all(T)
for a,b in itertools.combinations(T,2):
    q=1+a*b
    assert q>=0 and isqrt(q.numerator*q.denominator)**2==q.numerator*q.denominator
check(G/'fast_cert.json')
B=A['selmer']['basis']
assert [t['coords']for t in C['selmer']['basis']]==[B[j]['coords']for j in (0,1,2,3,4,6,5)]
for i in [1,2]:
    E=read(H/f'certificates/e{i}.json')
    assert E['basis']==B[i+4]['coords']
    assert [len(E['support']),E['columns'],E['equations'],E['matrix_rank'],E['margin']]==[89,360,358,353,(65 if i==1 else 61)]
lean=(H/'formal/Masks.lean').read_text()
def table(name):return ast.literal_eval(re.search(r'def '+name+r' : List \(List Nat\) :=\s*([\[\]0-9,\s]+)',lean).group(1).strip())
assert table('table')==list(map(list,zip(*expected)))
for group,pp in [('first',[139,149]),('higher',[4799,111821,172969])]:
    assert table(group)==[[column(row,p)for row in B] for p in pp]
print('S3457, both residual representatives, orders of basis vectors and all three Lean tables agree.')
