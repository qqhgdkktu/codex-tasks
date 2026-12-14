"""Reconstruct the five necessary quartics, using exact rational arithmetic.
Usage: python3 quartics.py dyadic.zip [--write]. Pinned data are read as JSON.
The output power basis is 1, beta, ..., beta^7 where Psi(beta)=0.
No solubility or exclusivity claim is made for any quartic.
"""
import json
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys
from zipfile import ZipFile

PSI=[256,-2816,-1184,17200,47617,85798,37057,-8,2704]
ROWS=[(561,32,3904,12,'1/4'),(769,96,134528,24,'4'),
      (4096,32,132224,16,'1/25'),(4096,80,3904,12,'1/25'),
      (4096,112,134080,28,'1/25')]
ONE=[Q(1)]+[Q(0)]*7
def scale(a,u):return [Q(a)*x for x in u]
def add(*args):return [sum(col) for col in zip(*args,strict=True)]
def mul(x,y,f):
    v=[Q(0)]*15
    for i,a in enumerate(x):
        for j,b in enumerate(y):v[i+j]+=a*b
    for i in range(14,7,-1):
        for j,c in enumerate(f[:-1]):
            v[i-8+j]-=v[i]*Q(c)/f[8]
    return v[:8]
def solve(columns,rhs):
    M=[list(a)+[b] for a,b in zip(zip(*columns,strict=True),rhs,strict=True)]
    for i in range(8):
        k=next(k for k in range(i,8) if M[k][i])
        M[k],M[i]=M[i],M[k]
        M[i]=scale(1/M[i][i],M[i])
        for j in range(8):
            if j!=i:M[j]=add(M[j],scale(-M[j][i],M[i]))
    x=[r[-1] for r in M]
    assert add(*(scale(t,c) for t,c in zip(x,columns,strict=True)))==rhs
    return x
def word(u):return sum(x<<j for j,x in enumerate(u))
def bits(w):return [i for i in range(w.bit_length()) if w>>i&1]
def calculate(z):
    assert sha256(z.read_bytes()).hexdigest()=='8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041'
    with ZipFile(z) as ar:
        field=json.loads(ar.read('data/konavle_twist_basis.json'))
        cs=json.loads(ar.read('konavle_full2_field.json'))['correction_generators']
        space=json.loads(ar.read('konavle_all6_full2_solve.json'))
    f=list(map(Q,field['field_coefficients']))
    be=list(map(Q,field['beta_coefficients']))
    powers=[ONE]
    for _ in range(8):powers.append(mul(powers[-1],be,f))
    assert not any(add(*(scale(a,p) for a,p in zip(PSI,powers,strict=True))))
    v=[Q(0),Q(1)]+[Q(0)]*6
    factor=add(scale(129,mul(v,v,PSI)),scale(48,v),scale(48,ONE))
    result=[]
    for mask,index,selector,code,v0 in ROWS:
        basis=next(t['basis'] for t in space['records'] if t['mask']==mask)
        raw=0
        for i in bits(index):raw^=word(basis[i])
        assert raw==selector<<8
        c=ONE
        for i in bits(selector):c=mul(c,list(map(Q,cs[i])),f)
        c=solve(powers[:8],c)
        delta=add(scale(v0,ONE),scale(-1,v))
        a=scale(-48,mul(add(v,scale(2,ONE)),delta,PSI))
        b=scale(48,mul(factor,mul(delta,delta,PSI),PSI))
        cols=[mul(c,ONE[-i:]+ONE[:-i],PSI) for i in range(8)]
        bc=solve(cols,b)
        assert mul(c,bc,PSI)==b
        assert add(mul(a,a,PSI),scale(-4,b))==scale(-39*24**2,mul(mul(v,v,PSI),mul(delta,delta,PSI),PSI))
        result.append({'mask':mask,'word':index,'correction_bits':bits(selector),'code':code,
                       'v0':v0,'X4':list(map(str,c)),'X2Y2':list(map(str,a)),'Y4':list(map(str,bc))})
    return {'author':'Mikita Aharodni','revision':'2026-12-14',
            'field':'Q(beta), Psi(beta)=0. All coefficient arrays are in ascending powers.',
            'Psi':PSI,'equation':'Z^2 = X4 * X^4 + X2Y2 * X^2 Y^2 + Y4 * Y^4, X*Y != 0',
            'scope':'Necessary alternatives under the stated descent hypotheses. Global solubility is undetermined.',
            'quartics':result}

if __name__=='__main__':
    if not __debug__ or len(sys.argv) not in [2,3]:
        raise SystemExit('Run python3 quartics.py dyadic.zip [--write] with assertions enabled.')
    expected=json.dumps(calculate(Path(sys.argv[1])),indent=2)+'\n'
    path=Path(__file__).with_name('quartics.json')
    if sys.argv[2:]==['--write']:path.write_text(expected)
    assert path.read_text()==expected
    print('Five quartics verified in the power basis of beta.')
