"""An exact check of quadratic points and product-of-norm identities for S3457.
This checks the inputs to a possible higher pairing, not the pairing itself.
Usage: python3 checkaligned.py fast_cert.json [aligned.json]
"""
import csv,json,sys
from fractions import Fraction as Q
from pathlib import Path
from math import gcd,isqrt,prod
def is_square(x):
    x=Q(x)
    return x>=0 and isqrt(x.numerator*x.denominator)**2==x.numerator*x.denominator
def root(x):
    x=Q(x)
    assert is_square(x)
    return Q(isqrt(x.numerator),isqrt(x.denominator))
def lift(T,basis,k,U,d):
    A,B,C=U
    D=B*B-4*A*C
    assert A and d and not is_square(D) and not is_square(d)
    R=[A*a*a+B*a+C for a in T]
    assert all(R)
    for i in range(5):
        h=prod(Q(u['coords'][i])for j,u in enumerate(basis)if k>>j&1)
        assert is_square(R[i]/R[-1]/h) or is_square(R[i]/R[-1]/h/d)
    # Calculate F(theta) in Q[s]/(s^2-D) for theta=(-B+s)/(2A).
    def mul(z,t):
        x,y=z
        r,s=t
        return (x*r+y*s*D,x*s+y*r)
    v=Q(1),Q(0)
    theta=Q(-B,2*A),Q(1,2*A)
    for a in T:v=mul(v,(theta[0]-a,theta[1]))
    a,b=v
    assert b and a*a-D*b*b==prod(R)/A**6
    m=root((a*a-D*b*b)/d**2)
    for z in [m,-m]:
        u=(a/d+z)/2
        if not is_square(u)or not u:continue
        x=root(u);y=b/(2*x*d)
        assert mul((x,y),(x,y))==(a/d,b/d)
        return
    raise AssertionError('No square root over quadratic field')
def check(source,certificate):
    c=json.load(open(source));data=json.load(open(certificate))
    T=list(map(Q,c['curve']['sextuple']))
    assert len(set(T))==6 and all(T)
    basis=c['selmer']['basis']
    assert [t['label']for t in basis]==['T1','T2','T3','T4','D0','eps_1','eps_2']
    d,e=data['d'],data['e']
    assert gcd(d,e)==1 and not is_square(d*e)
    for k,U,u in zip((64,64),data['U'],(d,e)):lift(T,basis,k,U,u)
    print('Kummer coordinates in masks 64,64 over the indicated fields and both quadratic lifts checked')
    assert len(data['witnesses'])==8
    for j,(kind,i,a,b,l,r) in enumerate(data['witnesses']):
        assert (kind,i)==(('characters','coords')[j//4],j%4)
        assert a==Q(basis[5][kind][i]) and a and b
        for rad,n,(x,y,z,g) in [(d,a*b,l),(e,b,r)]:
            assert gcd(x,y)==1 and z and g
            assert (x*x-rad*y*y)*g*g==n*z*z
        rem=abs(b)
        for p in c['selmer']['support']:
            while rem%p==0:rem//=p
        assert rem>1 and all(rem%u for u in range(2,isqrt(rem)+1))
        print(kind,i,'extra prime',rem)
    print('Eight exact products of quadratic norm classes checked')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    check(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else Path(__file__).with_name('aligned.json'))
