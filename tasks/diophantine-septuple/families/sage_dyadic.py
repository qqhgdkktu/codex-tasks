"""Independent exact SageMath verification of local Kummer data.
Usage: Sage's python sage_dyadic.py revision14.zip. Reads JSON only.
The global Selmer upper space is a separate input.
"""
from sage.all import (QQ, ZZ, GF, EllipticCurve, PolynomialRing, NumberField,
                      matrix, pari, prod, infinity)
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
from functools import reduce
from operator import xor
from json import loads
import sys
if not __debug__:
    raise SystemExit("Assertions required.")
from sage.version import version
print("SageMath",version,flush=True)
z=Path(sys.argv[1])
assert sha256(z.read_bytes()).hexdigest()=="8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041"
def data(n):
    with ZipFile(z) as ar:
        return loads(ar.read(n+".json"))
def pack(row):
    return sum(int(a)<<i for i,a in enumerate(row))
def sums(row):
    s=[0]
    for v in row:
        s+=[t^v for t in s]
    return s
def combine(n,row):
    return reduce(xor,(v for j,v in enumerate(row) if n>>j&1),0)
def elt(F,co):
    return F(list(map(QQ,co)))
A=data('data/konavle_twist_basis')
B=data('konavle_full2_field')
loc=data('konavle_all6_full2_local')['contexts']
sol=data('konavle_all6_full2_solve')
T=PolynomialRing(QQ,'T')
K,L=[NumberField(T(list(map(QQ,c['field_coefficients']))),name)
     for c,name in [(A,'h'),(B,'l')]]
def ke(x):return elt(K,x)
def le(x):return elt(L,x)
emb=K.hom([le(B['K_generator_in_L'])],L)
beta=ke(A['beta_coefficients'])
gam=le(B['gamma'])
F=lambda v:129*v**2+48*v+48
assert gam**2==emb(3*F(beta))
assert beta.minpoly()*2704==beta.minpoly().parent()([256,-2816,-1184,17200,47617,85798,37057,-8,2704])
R=PolynomialRing(K,'X')
X=R.gen()

class Place:
    def __init__(self,F,d):
        self.F=F
        self.P=F.ideal([elt(F,v) for v in d['prime_basis']])
        assert self.P.is_prime() and self.P.norm()==2
        self.e=self.P.ramification_index()
        assert self.e==d['e'] and d['f']==1
        self.tests=[elt(F,v) for v in d['tests']]
        self.pi=self.tests[0]
        self.nf=F.pari_nf()
        self.pr=self.P.pari_prime()
        assert self.v(self.pi)==1
        self.width=len(self.tests)
        self.cache={}
        assert self.width==self.e+2
        assert [self.sig(v) for v in self.tests]==list(map(pack,d['hilbert_matrix']))
        assert matrix(GF(2),d['hilbert_matrix']).rank()==self.width
    def v(self,x):
        return x.valuation(self.P) if x else infinity
    def sig(self,a):
        assert a
        if a not in self.cache:
            self.cache[a]=pack(self.nf.nfhilbert(pari(a),pari(t),self.pr)==-1 for t in self.tests)
        return self.cache[a]

def join(places,values):
    n=s=0
    for p,a in zip(places,values,strict=True):
        s+=p.sig(a)<<n
        n+=p.width
    return s

def roots(h,C):
    """Produce strict Hensel witnesses. No completeness of the root search is needed."""
    v=C.v
    pi=C.pi
    # Slopes of the Newton polygon give candidate valuations.
    a=[(i,v(c)) for i,c in enumerate(h.list()) if c]
    slopes=set()
    for i,r in a:
        for j,s in a:
            if i>=j or (r-s)%(j-i):continue
            u=(r-s)//(j-i)
            if r+i*u==min(t+k*u for k,t in a):
                slopes.add(u)
    for u in sorted(slopes):
        p=h(pi**u*X)
        p=p/pi**min(v(c) for c in p.list() if c)
        p=R(p)
        dp=p.derivative()
        assert min(v(c) for c in p.list())==0
        # A nonzero residue must be 1. Subdivide only viable balls.
        cells=[K(1)]
        for depth in range(1,81):
            if not cells:break
            more=[]
            for x in cells:
                r=v(p(x));s=v(dp(x))
                if r>2*s and r-s>=max(36,36-u):
                    yield pi**u*x, r-s+u
                    continue
                q=p(x+pi**depth*X)
                if r<min(v(t) for t in q.list()[1:]):continue
                more.extend([x,x+pi**depth])
            cells=more
        assert not cells

def compute(C,Ds,index,mask,u,w,m):
    v=C.v;e=C.e;pi=C.pi
    d=u*u-beta
    k=(3*e+v(beta)+v(d))//2
    lam=pi**k
    a=96*(beta+2)*d/lam**2
    b=-39*(24*beta*d/lam**2)**2
    q=emb(-a/2)+emb(8*d/lam**2)*gam
    assert q*q+emb(a)*q+emb(b)==0
    f=X*(X*X+a*X+b)
    x0=(beta*w/(u*lam))**2
    xp=48*d*d/u**2
    bp=48*F(beta)*d*d
    yp=-48*beta*d*d*w/u**3
    assert x0==(xp-48*(beta+2)*d+bp/xp)/lam**2
    y0=yp*(1-bp/xp**2)/lam**3
    assert y0**2==f(x0)
    E=EllipticCurve(K,[0,a,0,b,0]);Q=E(x0,y0)
    assert (v(a),v(b))==(4,0)
    D=v(E.discriminant())
    assert D==[36,12,12][index] and v(E.j_invariant())>=0
    x2,y2=(2*Q).xy()
    assert v(x2)<0 and v(x2/y2)==e+abs(v(x0))//2
    assert v(x2/y2)<1+e*(9-3-D//12)
    def sig(x):return join([C]+Ds,[x]+[emb(x)-q]*len(Ds))
    def point_sig(x,err):
        """Check that the root lies over the local field and its Kummer word is stable."""
        assert err>v(x)+2*e
        assert err+min(0,2*v(x))>v(f(x))+2*e
        if C.sig(f(x)):return None
        for p in Ds:
            assert err*(p.e//e)>p.v(emb(x)-q)+2*p.e
        return sig(x)
    assert sig(x0)==0
    t=join([C]+Ds,[b]+[-q]*len(Ds))
    tor=[(2,t)]
    if len(Ds)==2:
        # Either q or its conjugate, with derivative in its own coordinate.
        for r,err in roots(X*X+a*X+b,C):
            assert err>2*e and v(r)==0
            values=[r]
            for p in Ds:
                assert p.e==e
                delta=emb(r)-q
                assert err>p.v(2*q+emb(a))+2*e
                if p.v(delta)>=err:values.append(q*(2*q+emb(a)))
                else:
                    assert p.v(delta)==p.v(2*q+emb(a))
                    values.append(delta)
            tor.append((2,join([C]+Ds,values)))
    p4=X**6+2*a*X**5+5*b*X**4-5*b*b*X**2-2*a*b*b*X-b**3
    assert p4==(X*X-b)*(X**4+2*a*X**3+6*b*X**2+2*a*b*X+b**2)
    for r,err in roots(p4,C):
        s=point_sig(r,err)
        if s is not None:tor.append((4,s))
    W=[]
    for order,s in tor:
        if s not in sums(W):W.append(s)
    halves=[]
    for r,err in roots((X*X-b)**2-4*x0*f,C):
        s=point_sig(r,err)
        if s is not None:halves.append(s)
    assert halves
    j=halves[0]
    Z=-QQ(2)**m*lam/(d*w)
    if mask==769 and index==0:
        scale=16*pi**2
        change=scale/lam
        xx=(535+5*pi+886*pi**2+923*pi**3)*change**2
        yy=(2912+4080*pi+3102*pi**2+3964*pi**3)*change**3
        assert v(yy**2-f(xx))>=36 and v(2*yy)==10
        x2=(xx**2-b)**2/(4*f(xx))
        assert v(x2)==4 and v(x2-Z*Z*(x2**2+a*x2+b))>=15
        h=sig(xx)
    else:
        if mask==769:Z/=2
        assert v(Z)>0
        H=1-a*Z**2-b*Z**4
        h=sig(H/Z**2)
    print(mask,index,'D',D,'x0',v(x0),'2Q depth',e+abs(v(x0))//2,
          'torsion',tor,'J',halves,'H',h,flush=True)
    return W,j,h,t

pari.allocatemem(128*1024**2,silent=True)
places=[]
cols=[0]*29
shift=0
pairs=[(ke(t['d']),le(t['z'])) for t in B['solutions']]+[(K(1),emb(ke(t))) for t in B['correction_generators']]
assert len(pairs)==29
for key in ['2:0','2:1','2:2']:
    c=loc[key]
    C=Place(K,c['K'])
    Ds=[Place(L,p) for p in c['L']]
    for p in Ds:
        assert all(p.v(emb(t))>0 for t in C.P.basis())
    assert sum(p.e for p in Ds)==2*C.e
    for i,(r,s) in enumerate(pairs):
        sig=join([C]+Ds,[r]+[s]*len(Ds))
        assert sig==pack(c['global_columns'][i]),(key,i,sig,pack(c['global_columns'][i]))
        cols[i]|=sig<<shift
    places.append((C,Ds,shift))
    shift+=C.width+sum(p.width for p in Ds)
    print('dyadic Hilbert matrices and 29 columns',key,'OK',flush=True)
assert {p.P for p,_,_ in places}==set(K.primes_above(2))
assert {p.P for _,ds,_ in places for p in ds}==set(L.primes_above(2))
for mask,u,w,m in [(561,'1/2','33/4',-2),(769,'2','48',4),(849,'1','15',1),(4096,'1/5','177/25',1)]:
    H=J=T0=0;W=[]
    for i,(C,Ds,offset) in enumerate(places):
        ws,j,h,t=compute(C,Ds,i,mask,QQ(u),QQ(w),m)
        W.extend(x<<offset for x in ws)
        J+=j<<offset;H+=h<<offset;T0+=t<<offset
    basis=next(t['basis'] for t in sol['records'] if t['mask']==mask)
    words=sums([combine(pack(v),cols) for v in basis])
    select=lambda ss:[i for i,v in enumerate(words) if v in ss]
    # Compare subspaces. Roots found in another order can change the chosen
    # torsion basis, and two halves differ by a local 2-torsion point.
    want,half,tangent,q,tors,quotients={
        561:([64,1048576,18253611008,180388626432],37648087041,3211264,16,49,[[0,32],[],[],[]]),
        769:([832,14680064,99589554176,245685551104],118997744760,53757443128,72,85,[[0],[],[],[96]]),
        849:([39627,1048576,99589554176,245685551104],2177217,53754200064,72,73,[[0],[32],[],[]]),
        4096:([39627,1048576,60934848512,148176371712],2177217,18253611008,72,49,[[0,32],[80,112],[],[]])
    }[mask]
    U=set(sums(W))
    assert len(W)==4 and len(U)==16 and U==set(sums(want))
    assert (J^half) in U and H==tangent and T0==words[tors]
    assert len(set(sums(W+[J,H])))==64 and select([0])==[0,q]
    for maskword,reps in zip([0,H,J,H^J],quotients,strict=True):
        assert set(select({t^maskword for t in U}))=={r^g for r in reps for g in sums([q,tors])}
    print('RESULT',mask,'W',W,'J',J,'H',H,'T',T0,'size',len(set(sums(W+[J,H]))),
          'kernel',select([0]),'base',select(sums(W+[J])),'all',select(sums(W+[J,H])),flush=True)


# Compare the five equations in the beta power basis with the original field.
cert=loads(Path(__file__).with_name('quartics.json').read_text())
assert len(cert['quartics'])==5
assert T(cert['Psi'])(beta)==0
for rec in cert['quartics']:
    d=QQ(rec['v0'])-beta
    c=prod(ke(B['correction_generators'][i]) for i in rec['correction_bits'])
    for name,value in [('X4',c),('X2Y2',-48*(beta+2)*d),('Y4',48*F(beta)*d*d/c)]:
        assert T(list(map(QQ,rec[name])))(beta)==value
print('PASS: all four sets of affine cosets and every quartic coefficient.')
