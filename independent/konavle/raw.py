"""Recompute the cosets directly in the quadratic algebra, without Hilbert matrices.
Only local arithmetic in K uses the original project's Ring/Ball implementation."""
from pathlib import Path
import sys
sys.path.insert(0,'families')
import field
import local_lattice as lib
from fractions import Fraction as Q
from functools import reduce
from itertools import product
from operator import mul,xor
from field import E,beta,k3,L,space,pack
def pyword(v,w):
 return reduce(xor,(t for i,t in enumerate(w) if v>>i&1),0)
def spaceof(w):return {pyword(n,w) for n in range(1<<len(w))}
def to_L(c):
 z=[E(0),E(0)]
 for i,t in enumerate(c[::-1]):
  z=[k3*z[1]*Q(676,3)+Q(t),z[0]*Q(676,3)]
 return tuple(z)
pub=[]
for sol in L['solutions']:
 a,b=to_L(sol['z']); assert a*a-k3*b*b==E(sol['d'])
 pub.append((a,b))
for u in L['correction_generators']:
 pub.append((E(u),E(0)))
class Run:
 def __init__(self,j):
  k='2:'+str(j)
  self.i=j
  C=self.C=lib.Ring(k,0,lib.ctx[k]['K'],lib.K['field_coefficients'])
  G=self.G=C.read(k3)
  self.rt=G.sqrt()
  assert (self.rt is not None)==(j==2)
  self.I=self.elem(C.u,C(0))
  self.cols=[self.elem(C.read(a),C.read(b)) for a,b in pub]
 def elem(self,a,b):
  if self.rt is not None:return a+b*self.rt,a-b*self.rt
  return a,b
 def prod(self,r,s):
  a,b=r;c,d=s
  if self.rt is not None:return self.norm((a*c,b*d))
  return self.norm((a*c+b*d*self.G,a*d+b*c))
 def norm(self,r):
  a,b=r
  assert not (a.zero() and b.zero())
  k=min(a.v,b.v)//(2*self.C.e)
  return a.scale(-2*k),b.scale(-2*k)
 def sq(self,r):
  a,b=r
  if self.rt is not None:
   assert not a.zero() and not b.zero()
   return a.sqrt() is not None and b.sqrt() is not None
  # alpha+beta*sqrt(G) is a square exactly if the norm is a square
  # and an admissible (alpha +/- sqrt(norm))/2 is a nonzero square.
  if b.zero() or b.v+self.G.v//2>a.v+2*self.C.e+4:
   assert min(b.p,b.v)+self.G.v//2>a.v+2*self.C.e
   return a.sqrt() is not None or (a/self.G).sqrt() is not None
  N=a*a-self.G*b*b
  t=N.sqrt()
  if t is None:return False
  for x in sorted(((a+t).scale(-1),(a-t).scale(-1)),key=lambda x:x.v):
   if x.p<=x.v+2*self.C.e:continue
   if x.sqrt() is not None:return True
   # Only one of the two needs testing if the first is a square.
  assert all(x.p>x.v+2*self.C.e for x in ((a+t).scale(-1),(a-t).scale(-1)))
  return False
 def classify(self,x):
  for i,y in enumerate(self.b):
   if self.sq(self.prod(x,y)):return i
  j=len(self.b); self.b+= [self.prod(x,y) for y in self.b]
  return j
 def run(self,mask,u,w,m):
  C=self.C;i=self.i
  self.b=[self.I]
  beta=C.beta;dt=C(u*u)-beta
  l=(3*C.e+beta.v+dt.v)//2
  lam=C.ipow(l) if (mask,i)!=(769,0) else C(16)*C.pi**2
  A=96*(beta+2)*dt/lam**2
  B=-39*(24*beta*dt/lam**2)**2
  Qx=(beta*w/u/lam)**2
  assert (A.v,B.v)==(4,0)
  V=(A**2-4*B).v+4*C.e
  assert V==(36,12,12)[i]
  def f(x):return x*(x*x+A*x+B)
  def dbl(x):return (x*x-B)**2/(4*f(x))
  def sign(x,is2=False):
   if not is2:assert f(x).sqrt() is not None
   # q = -A/2 + 8 dt gamma / lam^2
   r=self.elem(x+A/2,-8*dt/lam**2)
   if self.rt is not None and is2:
    r=tuple(3*x*x+2*A*x+B if y.v>80 else y for y in r)
   return self.classify(r)
  h0=-(lam*(Q(2)**(3 if mask==769 else m)))/(dt*w)
  if (mask,i)==(769,0):
   # Additional halving witness.
   H=535+5*C.pi+886*C.pi**2+923*C.pi**3
   Y=2912+4080*C.pi+3102*C.pi**2+3964*C.pi**3
   assert f(H).v==12 and (2*Y).v==10 and (Y**2-f(H)).v>=36
   x=dbl(H)
   assert x.v==4 and (x-(2*h0)**2*(x*x+A*x+B)).v>=15
  else:
   U=C(1)
   for _ in range(16):U=1-A*h0**2-B*h0**4/U
   assert (U-1+A*h0**2+B*h0**4/U).v>40
   H=U/(h0*h0)
  h=sign(H)
  tors=[C(0)]
  if self.rt is not None:tors += [-A/2+8*t*dt/lam**2 for t in (self.rt,-self.rt)]
  W=[]
  for t in tors:
   assert f(t).v>80
   W.append(sign(t,True))
   root=(B if t.zero() else t*t-B).sqrt()
   if root is None:continue
   for x in [t+root,t-root]:
    if f(x).sqrt() is not None:
     assert (dbl(x)-t).v>40
     W.append(sign(x))
  assert len(spaceof(W))==(2,2,4)[i]
  assert sign(Qx)==0
  half=[]
  # Solve two quadratics in the reverse order X+B/X -> X.
  g=(Qx**2+A*Qx+B).sqrt()
  for v in (Qx+g,Qx-g):
   root=(v*v-B).sqrt()
   if root is None:continue
   for x in [v+root,v-root]:
    if f(x).sqrt() is not None:
     assert (dbl(x)-Qx).v>40
     half.append(sign(x))
  assert len(half)==(2,2,4)[i] and all(x^half[0] in spaceof(W) for x in half)
  words=[]
  for v in next(r['basis'] for r in space['records'] if r['mask']==mask):
   x=reduce(self.prod,(self.cols[q] for q,y in enumerate(v) if y),self.I)
   words.append(self.classify(x))
  assert len(self.b)<=1<<(C.e+1+(i==2))
  assert dbl(Qx).v==-2*C.e-abs(Qx.v)
  return [s<<(i*8) for s in W],half[0]<<(i*8),h<<(i*8),[s<<(i*8) for s in words]
rings=[Run(i) for i in range(3)]
gam={561:[16,49],769:[72,85],849:[72,73],4096:[72,49]}
reps={561:([0,32],[],[],[]),769:([0],[],[],[96]),849:([0],[32],[],[]),4096:([0,32],[80,112],[],[])}
for m,u,w,mm in lib.controls:
 r=[x.run(m,u,w,mm) for x in rings]
 W=sum((x[0] for x in r),[])
 J=sum(x[1] for x in r);H=sum(x[2] for x in r)
 glob=[sum(v) for v in zip(*(x[3] for x in r))]
 assert len(spaceof(W+[J,H]))==64
 assert [a for a in range(128) if pyword(a,glob)==0]==[0,gam[m][0]]
 for row,shift in zip(reps[m],[0,H,J,J^H]):
  pre={a for a in range(128) if pyword(a,glob)^shift in spaceof(W)}
  assert pre=={a^g for a in row for g in spaceof(gam[m])},(m,row,sorted(pre))
 print('Reconstructed raw-square cosets',m,reps[m],flush=True)
