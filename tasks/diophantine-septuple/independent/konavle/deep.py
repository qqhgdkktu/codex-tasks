from pathlib import Path
from zipfile import ZipFile
from fractions import Fraction as Q
import ast,json,math
from field import K,L,space,pack,w
cases=ast.literal_eval(next(t.value for t in ast.parse(Path('families/deeper_odd.py').read_text()).body if isinstance(t,ast.Assign) and str(getattr(t.targets[0],'id',None))=='cases'))
def sqrt(x):
 if p%4==3:
  t=pow(x,(p+1)//4,p)
  assert t*t%p==x%p;return t
 return next(t for t in range(1,p) if t*t%p==x%p)
def red(x):
 x=Q(x)
 return x.numerator*pow(x.denominator,-1,p)%p
def ev(v):return sum(red(a)*pow(t,i,p) for i,a in enumerate(v))%p
def ch(a):
 assert a%p
 return int(pow(a,(p-1)//2,p)==p-1)
def dbl(R):
 x,z=R
 D=((x*x-b*z*z)**2%p,4*x*z*(x*x+a*x*z+b*z*z)%p)
 assert any(D)
 return D
def diffadd(R,S,x):
 i,j=R;k,l=S
 d=((i*k-b*j*l)**2%p,x*(i*l-k*j)**2%p)
 assert any(d)
 return d
def mul(x,d):
 R,S=(1,0),(x,1)
 for e in bin(d)[2:]:
  if e=='0':R,S=dbl(R),diffadd(R,S,x)
  else:R,S=diffadd(R,S,x),dbl(S)
 return R
def order(x,d):
 G=mul(x,d)
 for j in range(64):
  if not G[1]:return j
  G=dbl(G)
 raise AssertionError
N=15382497255320355943694182090214307928114690027315865226240
chars={561:{32:3904},4096:{32:132224,80:3904,112:134080},769:{}}
allrows=[]
for m,p,t,h,d in cases:
 assert all(p%q for q in range(2,math.isqrt(p)+1)) and d%2==1
 a=-24;b=-1404
 for x in [-27,-26,-18]:assert mul(x%p,N)[1]==0
 assert not ev(K['field_coefficients'])
 B=ev(K['beta_coefficients'])
 u,v={561:(Q(1,2),Q(33,4)),769:(Q(2),Q(48)),4096:(Q(1,5),Q(177,25))}[m]
 D=(red(u*u)-B)%p
 a=96*(B+2)*D%p
 b=-39*(24*B*D)**2%p
 roots=[(-a+s*sqrt(a*a-4*b))*pow(2,-1,p)%p for s in (-1,1)]
 x0=pow(B*red(v/u),2,p)
 assert b and roots[0]!=roots[1]
 assert ch(x0)==0 and ch(x0-roots[0])==ch(x0-roots[1])==ch(3)==1
 assert order(x0,d)==h
 X=next(x for x in range(20,100) if ch(x) and not ch(x*(x*x+a*x+b)))
 k=order(X,d)
 assert k<=h
 basis=next(x['basis'] for x in space['records'] if x['mask']==m)
 row={}
 for i,word in chars[m].items():
  assert w(i,basis)==word<<8
  row[i]=ch(math.prod(ev(g) for n,g in enumerate(L['correction_generators']) if word>>n&1))
 allrows.append((m,h,row))
 print('DEEP',m,p,h,d,'alternative witness abscissa',X,'and exponent',k,'characters',row)
for m in (561,4096):
 for i in chars[m]:
  j=[max(h for m1,h,r in allrows if m1==m and r[i]!=a) for a in range(2)]
  print(m,i,j)
  assert j=={(561,32):[14,15],(4096,32):[13,19],(4096,80):[14,19],(4096,112):[14,19]}[m,i]
