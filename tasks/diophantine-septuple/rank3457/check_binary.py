"""Second elimination using packed binary rows, independent of Sage."""
if not __debug__:raise SystemExit("Enable assertions")
from fractions import Fraction as Q
from math import prod
from collections import defaultdict, Counter
import json
from itertools import combinations
def load(path): return json.load(open(path))
base=load('unbounded/genus2/certificates/fast_cert.json')
orig=list(map(Q,base['curve']['quintic_roots']))
class Lin:
 def __init__(self):self.R={}
 def add(self,r):
    while r:
        j=r.bit_length()
        if j in self.R:r^=self.R[j]
        else:self.R[j]=r;return
 def __len__(self):return len(self.R)
def klass(q,p):
 assert q
 if not p:return int(q<0)
 v=q.numerator*q.denominator
 j=0
 while v%p==0:v//=p;j^=1
 if p==2:return j|(2 if v%4==3 else 0)|(4 if v%8 in (3,5) else 0)
 return j|(2 if pow(v,(p-1)//2,p)!=1 else 0)
def verify(W,places,rhs=None,rep=None):
 S=sorted(p for p in places if p)
 gen=[-1]+S
 m=4*len(gen)
 mat=Lin()
 for p in places:
    e={0:1,2:3}.get(p,2)
    a=Lin()
    for z in places[p]:
        w=Q(z)
        v=prod(w-y for y in W)
        assert not v or not klass(v,p)
        val=[w-y if w!=y else prod(w-z for z in W if z!=w) for y in W[:4]]
        a.add(sum(klass(x,p)<<(i*e) for i,x in enumerate(val)))
    if not places[p]:
        for j in range(4):a.add(2<<(2*j))
    assert len(a)=={0:2,2:6}.get(p,4)
    h=[klass(q,p)for q in gen]
    y=0 if rhs is None else sum(u<<i for i,u in enumerate(rhs[str(p)]))
    if rep:
        z=sum(klass(t,p)<<(j*e) for j,t in enumerate(rep))
        a.add(z^y);assert len(a)==(6 if p==2 else 4)
    for i in range(4):
        for j in range(len(gen)):
            w=(h[j]<<(e*i))
            for k,x in sorted(a.R.items(),reverse=True):
                if w>>(k-1)&1:w^=x
            hrow=i*len(gen)+j
            if hrow==0:col=[0]*(4*e)
            for k in range(e*4):
                if w>>k&1:col[k]|=1<<hrow
    for z in col:mat.add(z)
 return m-len(mat)
d=[]
for row in load('rank3457/certificates/twist-data.json'):
 W=list(map(Q,row['W']))
 assert all((W[i]-W[0])/(orig[i]-orig[0])/row['d']>0 for i in range(1,5))
 from math import isqrt
 z=(W[1]-W[0])/(orig[1]-orig[0])/row['d']
 assert isqrt(z.numerator*z.denominator)**2==z.numerator*z.denominator
 assert all((W[i]-W[0])/(orig[i]-orig[0])/row['d']==z for i in range(1,5))
 dim=verify(W,dict(row['w']))
 assert dim==row['dim']
 d.append(dim)
print('twists',Counter(d),flush=True)
for path in ['rank3457/certificates/e1.json','rank3457/certificates/e2.json']:
 r=load(path)
 places={p:[] for p in r['support']}
 for row in base['selmer']['local_witnesses']:
    if int(row['place']):places[int(row['place'])].append(row['w'])
 dim=verify(orig,places,r['local'],r['representative'])
 assert dim==7
 print(path,dim,flush=True)

# Hilbert symbols at all places in the union of the two supports.
def H(d,x,p):
    a,b=klass(d,p),klass(x,p)
    if p==0:return a*b
    if p==2:return ((a>>1 & 1)*(b>>1 & 1)+(a>>2)*(b&1)+(a&1)*(b>>2))&1
    return ((a&1)*(b>>1)+(a>>1)*(b&1)+(p//2%2)*(a&b&1))&1
for row in load('rank3457/certificates/twist-data.json'):
 k,d=row['k'],row['d']
 S=set(base['selmer']['support']) | set(p for p,r in row['w'])
 b=abs(d)
 for p in (S-{0}):
    while b%p==0:b//=p
 assert b==1
 M=Lin()
 for p in S:
    for j in range(4):
        y=sum(H(d,int(z['coords'][j]),p)<<i for i,z in enumerate(base['selmer']['basis']))
        assert (y&k).bit_count()%2==0
        M.add(y)
 assert len(M)==6
print('all 26 Hilbert symbol linear maps rank six, masks confirmed')
