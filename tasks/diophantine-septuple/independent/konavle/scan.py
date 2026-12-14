"""Cross-check from the repository root with the revision-14 ZIP as argument."""
from pathlib import Path
from zipfile import ZipFile
from fractions import Fraction as Q
import ast,json,math,subprocess
R=Path('build')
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
cases=ast.literal_eval(next(t.value for t in ast.parse(Path('families/odd_sieve.py').read_text()).body if isinstance(t,ast.Assign) and str(getattr(t.targets[0],'id',None))=='WITNESSES'))
control={561:(Q(1,2),Q(33,4)),769:(Q(2),Q(48)),849:(Q(1),Q(15)),4096:(Q(1,5),Q(177,25))}
N=15382497255320355943694182090214307928114690027315865226240
raw=[]
meta=[]
def add(P,R):
 if P is None:return R
 if R is None:return P
 x,y=P; z,w=R
 if x==z and (y+w)%p==0:return None
 slope=(3*x*x-48*x-1404)*pow(2*y,-1,p) if x==z else (y-w)*pow(x-z,-1,p)
 s=slope%p
 j=(s*s+24-x-z)%p
 return (j,(s*(x-j)-y)%p)
def mul(P,k):
 R=None
 for b in bin(k)[2:]:
  R=add(R,R)
  if b=='1':R=add(R,P)
 return R
def red(x):
 x=Q(x)
 return x.numerator*pow(x.denominator,-1,p)%p
def eval(c,x):return sum(red(t)*pow(x,i,p) for i,t in enumerate(c))%p
def bit(b):
 assert b%p
 return pow(b,(p-1)//2,p)!=1
def pack(xs):return sum(int(a)<<i for i,a in enumerate(xs))
for m,(qw,tw,places) in cases.items():
 for p,t in places:
  assert all(p%d for d in range(2,math.isqrt(p)+1))
  assert not eval(K['field_coefficients'],t)
  assert eval([(j+1)*Q(c) for j,c in enumerate(K['field_coefficients'][1:])],t)
  for x,y in [(-27,27),(-26,52),(-18,108)]:
   assert mul((x%p,y),N) is None
  be=eval(K['beta_coefficients'],t)
  u,w=map(red,control[m]); v=u*u%p
  D=(v-be)%p
  a=96*(be+2)*D%p
  b=-39*(24*be*D)**2%p
  x0=pow(be*w*pow(u,-1,p),2,p)
  F=3*(129*be*be+48*be+48)%p
  assert F*b*(a*a-4*b)%p
  first=pack(bit(eval(sol['d'],t)) for sol in L['solutions'])
  second=0;q=-1
  if not bit(F):
   g=next(z for z in range(p-1,0,-1) if z*z%p==F)
   ell=676*pow(3,-1,p)*g%p
   assert not eval(L['field_coefficients'],ell) and eval(L['K_generator_in_L'],ell)==t
   q=D*(-48*(be+2)+8*g)%p
   vs=[eval(sol['z'],ell) for sol in L['solutions']]+[eval(c,t) for c in L['correction_generators']]
   second=pack(map(bit,vs))
  raw.append(' '.join(map(str,(p,a,b,q,x0))))
  basis=[pack(v) for v in next(r['basis'] for r in space['records'] if r['mask']==m)]
  chars=[((first&k).bit_count()%2)+2*((second&k).bit_count()%2) for k in basis]
  signatures=[0]
  for h in chars:signatures+=[v^h for v in signatures]
  assert signatures[qw]==(2*bit(3) if q>=0 else 0)
  assert signatures[tw]==bit(b)+(2*bit(-q) if q>=0 else 0)
  meta.append((m,p,signatures))
out=subprocess.check_output([str(R/'scan')],input='\n'.join(raw)+'\n',text=True)

ps=list(map(lambda j:int(j.split()[0]),out.splitlines()))
ns=list(map(lambda j:int(j.split()[1]),out.splitlines()))
assert len(set(ps))==25 and len(ps)==33
assert sum(ps)==26307329 and sum(ns)==26292320
print('Affine abscissas scanned:',sum(ps),'points with infinity:',sum(ns),'label/place pairs:',len(ps))
for m,(qw,tw,_) in cases.items():
 new=[set(range(128)) for _ in range(10)]
 witness=[]
 for (mm,p,s),line in zip(meta,out.splitlines(),strict=True):
  if mm!=m:continue
  witness.append(s)
  p0,n,*rows=map(int,line.split());assert p==p0 and len(rows)==20
  for j,mask in enumerate(rows[:10]):new[j]&={v for v in range(128) if mask>>s[v]&1}
 assert len(set(zip(*witness)))==128
 assert new[0]=={0,qw,tw,qw^tw}
 assert all(words=={0,tw} for words in new[1:])
 print(m,sorted(new[0]),sorted(new[1]),'OK all ten levels')
