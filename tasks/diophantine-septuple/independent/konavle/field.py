"""Cross-check from the repository root with the revision-14 ZIP as argument."""
from pathlib import Path
from zipfile import ZipFile
from fractions import Fraction as Q
import json,math
P=[256,-2816,-1184,17200,47617,85798,37057,-8,2704]
def rem(a,b,p):
 a=[v%p for v in a]
 while len(a)>=len(b):
  d=a[-1]*pow(b[-1],-1,p)%p
  for i,t in enumerate(reversed(b)):a[-i-1]=(a[-i-1]-t*d)%p
  while a and not a[-1]:a.pop()
 return a
def powmod(a,n,p):
 def mul(a,b):
  v=[0]*(len(a)+len(b))
  for i,x in enumerate(a):
   for j,y in enumerate(b):v[i+j]+=x*y
  return rem(v,P,p)
 d=[1]
 for b in bin(n)[2:]:
  d=mul(d,d)
  if b=='1':d=mul(d,a)
 return d
def irr(p):
 if P[-1]%p==0 or powmod([0,1],p**8,p)!=[0,1]:return False
 a=powmod([0,1],p**4,p)
 a[1]=(a[1]-1)%p
 while a and not a[-1]:a.pop()
 b=P
 while a:b,a=a,rem(b,a,p)
 return len(b)==1
for p in range(3,5000):
 if all(p%d for d in range(2,math.isqrt(p)+1)) and irr(p):
  print('Psi irreducible modulo',p);break
else: raise AssertionError('No 8-cycle')
assert p==83
from hashlib import sha256
import sys
if not __debug__ or len(sys.argv)!=2:
 raise SystemExit("Run with assertions enabled and pass the revision-14 ZIP.")
archive=Path(sys.argv[1])
assert sha256(archive.read_bytes()).hexdigest()=="8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041"
with ZipFile(archive) as ar:
 def read(f):return json.loads(ar.read(f+'.json'))
 K=read('data/konavle_twist_basis')
 L=read('konavle_full2_field')
 space=read('konavle_all6_full2_solve')
 pairing=read('data/konavle_selmer_pairing')
 lifts=read('konavle_known_point_lifts')
f=list(map(Q,K['field_coefficients']))
class E(tuple):
 def __new__(cls,c):
  a=[Q(c)] if isinstance(c,(int,str,Q)) else list(map(Q,c))
  while len(a)>8:
   z=a.pop()
   for i,x in enumerate(f[:-1]):a[i+len(a)-8]-=x*z
  return tuple.__new__(cls,a+[Q(0)]*(8-len(a)))
 def __mul__(self,r):
  r=E(r)
  a=[Q(0)]*15
  for i,x in enumerate(self):
   for j,y in enumerate(r):a[i+j]+=x*y
  return E(a)
 __rmul__=__mul__
 def __add__(self,r):return E([x+y for x,y in zip(self,E(r))])
 __radd__=__add__
 def __sub__(self,r):return self+(-1*E(r))
 def __rsub__(self,r):return E(r)+(-1*self)
beta=E(K['beta_coefficients'])
def ev(cs):
 x=E(0)
 for t in reversed(cs):x=x*beta+Q(t)
 return x
def pack(xs):return sum(t<<i for i,t in enumerate(xs))
def w(m,B):
 x=0
 for i,b in enumerate(B):
  if (m>>i)&1:x^=pack(b)
 return x
assert ev(P)==E(0)
k3=3*(129*beta*beta+48*beta+48)
def at19(xs):return sum(x.numerator*pow(x.denominator,-1,19)*pow(5,i,19) for i,x in enumerate(xs))%19
assert at19(f)==0 and at19([Q(j)*f[j] for j in range(1,9)])==3 and at19(beta)==16 and at19(k3)==3 and pow(3,9,19)==18
print('Quadratic extension nonsquare at (19,5)')
rows=json.loads(Path('families/quartics.json').read_text())['quartics']
for row in rows:
 m=row['mask'];bsel=row['word']
 basis=next(x['basis'] for x in space['records'] if x['mask']==m)
 bits=sum(1<<j for j in row['correction_bits'])
 assert w(bsel,basis)==bits<<8
 assert w(row['code'],[t['word'] for t in pairing['universal_basis']])==bits
 c=E(1)
 for i in row['correction_bits']:c=c*E(L['correction_generators'][i])
 d=Q(row['v0'])-beta
 a=-48*(beta+2)*d
 b=16*k3*d*d
 assert ev(row['X4'])==c and ev(row['X2Y2'])==a and ev(row['Y4'])*c==b
 assert a*a-4*b==-39*(24*beta*d)*(24*beta*d)
 print(m,bsel,bits,row['code'],'3 exact coefficients verified in theta basis')
b849=next(x['basis'] for x in space['records'] if x['mask']==849)
a849=next(x['matrix'] for x in pairing['twists'] if x['mask']==849)
assert w(32,b849)==w(16,[t['word'] for t in pairing['universal_basis']])<<8==132224<<8 and w(16,a849)==4
print('849 representative 32 = universal word 16, pairing row 4')
