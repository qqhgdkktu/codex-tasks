"""Check the local Kummer spaces and their residual global candidate classes.
Place alongside coherent.py. Usage: python3 local_lattice.py dyadic.zip.
No third-party packages are used. Only JSON is read from the pinned ZIP.
The global two-Selmer spaces remain external inputs.
"""
from coherent import (F, K, L, ctx, solve, val, mul, smul, plus, e0, combine, pack, ev, Local,
                      hensel, places, controls, stats, expected, source_check, field_check, columns,
                      half769, hs, universal, reduce)
BITS=115

class Ring(Local):
    def __init__(self,k,j,P,f):
        super().__init__(k,j,P,f)
        self.h=hensel(self.g,self.e,290)
        self.cap=self.e*BITS
        self.M=1<<BITS
        self.u=self(1)
        self.pi=self.raw([0,1]+[0]*(self.e-2))
        d=self.h[0]//2
        q=pow(d,-1,self.M)
        self.ipi=self.raw([-q*t for t in self.h[1:]],-1)
        assert (self.pi*self.ipi-1).v>=self.cap-2*self.e
        self.beta=self.read(list(map(F,K['beta_coefficients'])) if not j else ev(K['beta_coefficients'],list(map(F,L['K_generator_in_L'])),self.f))
        if j:
            self.gamma=self.read(list(map(F,L['gamma'])))
            assert (self.gamma**2-3*(129*self.beta**2+48*self.beta+48)).v>100
    def raw(self,c,s=0,p=None):
        return Ball(self,c,s,self.cap if p is None else p)
    def __call__(self,x):
        if isinstance(x,Ball):
            assert x.C is self
            return x
        x=F(x)
        if not x:return self.raw([0]*self.e)
        s=val(x); x/=F(2)**s
        return self.raw(e0(self.e,(x.numerator*pow(x.denominator,-1,self.M))%self.M),s)
    def read(self,c):
        q=plus(*[smul(F(t),p) for t,p in zip(c,self.powers)])
        k=max([0]+[-val(z) for z in q])
        assert k+BITS<=285
        M=1<<(k+BITS)
        u=[z*(1<<k) for z in q]
        num=[z.numerator*pow(z.denominator,-1,M)%M for z in u]
        for i in reversed(range(self.e,len(num))):
            if num[i]:
                for j in range(self.e):num[i-self.e+j]=(num[i-self.e+j]-self.h[j]*num[i])%M
        return self.raw(num[:self.e],-k)
    def ipow(self,k):
        return self.pi**k if k>=0 else self.ipi**(-k)
    def setup_from(self,C):
        self.vpi=self.read(ev(C.P['tests'][0],list(map(F,L['K_generator_in_L'])),self.f))
        assert self.vpi.v==self.e//C.e
        assert (self.inject(C.beta)-self.beta).v>100
    def inject(self,x):
        r=self.e//x.C.e
        assert r*x.C.e==self.e
        if x.zero():return self.raw([0]*self.e,0,r*x.p)
        q=self(0)
        for t in x.c[::-1]:
            q=q*self.vpi+self(t)
        z=q.scale(x.s)
        return self.raw(z.c,z.s,min(z.p,r*x.p))
    def signature(self,x):
        assert x.p>x.v+2*self.e
        u=x*self.ipow(-x.v)
        assert u.v==0 and u.s==0 and u.p>2*self.e
        w=[j for j,s in enumerate(self.subsets) if self.canon(self.pmul(s,u.c)) in self.squares]
        assert len(w)==1
        return combine((w[0]<<1)|(x.v%2),self.sigrows)

class Ball:
    """Interval (sum c[i] pi^i) * 2^s + O(pi^p)."""
    def __init__(self,C,c,s,p):
        assert len(c)==C.e
        self.C=C
        shift=min((abs(x)&-abs(x)).bit_length()-1 for x in c if x) if any(c) else 0
        self.s=s+shift
        self.p=min(p,self.s*C.e+C.cap,C.cap)
        self.c=[(t>>shift)%C.M for t in c]
        v=self.s*C.e+next((i for i,t in enumerate(self.c) if t&1),C.cap)
        self.v=min(v,self.p)
        if self.v==self.p:
            self.c=[0]*C.e; self.s=0
    def zero(self):return self.v==self.p
    def __repr__(self):
        return f'v={self.v}[{self.p}]'+str([x%256 for x in self.c])+f'*2^{self.s}'
    def scale(self,k):return self.C.raw(self.c,self.s+k,self.p+k*self.C.e)
    def __neg__(self):return self.C.raw(smul(-1,self.c),self.s,self.p)
    def __add__(self,y):
        C=self.C;y=C(y)
        s=min(self.s,y.s)
        return C.raw([(a<<(self.s-s))+(b<<(y.s-s)) for a,b in zip(self.c,y.c)],s,min(self.p,y.p))
    __radd__=__add__
    def __sub__(self,y):return self+-self.C(y)
    def __rsub__(self,y):return self.C(y)+-self
    def __mul__(self,y):
        C=self.C;y=C(y)
        return C.raw(mul(self.c,y.c,C.h,C.M),self.s+y.s,min(self.p+y.v,y.p+self.v,(self.s+y.s)*C.e+C.cap))
    __rmul__=__mul__
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        if not n:return self.C.u
        x=self;z=self.C.u
        while n:
            if n&1:z=z*x
            n>>=1
            if n:x=x*x
        return z
    def inv(self):
        assert not self.zero()
        C=self.C
        h=C.ipow(-self.v);u=h*self
        assert u.v==0
        z=C.u
        for _ in range(C.cap.bit_length()):
            z=z*(2-u*z)
        r=z*h
        assert (r*self-1).v>=min(r.p+self.v,self.p+r.v)
        return r
    def __truediv__(self,y):return self*self.C(y).inv()
    def __rtruediv__(self,y):return self.C(y)*self.inv()
    def signature(self):return self.C.signature(self)
    def sqrt(self):
        """One root as a certified ball, or None if the class is nonsquare."""
        assert self.p>self.v+2*self.C.e
        if self.v%2:return None
        C=self.C
        a=self*C.ipow(-self.v)
        assert a.v==0 and a.p>2*C.e
        w=[C.u]
        t=C.pi
        for j in range(1,C.e+1):
            w=[z for z in w+[x+t for x in w] if (z*z-a).v>=2*j+1]
            if not w:return None
            t=t*C.pi
        x=w[0]
        assert (x*x-a).v>2*C.e
        while True:
            err=a-x*x
            if err.v>=a.p-2*C.e or err.zero():break
            y=x+err.scale(-1)*x.inv()
            assert y.s==0
            x=C.raw(y.c)
            assert (x*x-a).v>err.v
        d=(x*x-a).v
        assert d>2*C.e
        ans=C.raw(x.c,0,d-C.e)*C.ipow(self.v//2)
        assert (ans**2-self).v>=min(self.p,ans.p+ans.v)
        return ans

def fields():
    s={}
    for k,j,P,f in places():
        Z=Ring(k,j,P,f)
        if not j:s[k]=[Z]
        else:
            Z.setup_from(s[k][0])
            s[k].append(Z)
    return s
def span(words):
    w={0}
    for x in words:w.update([z^x for z in w])
    return w

def rank(words):return len(span(words)).bit_length()-1

def bits(m,w):return [i for i in range(w) if (m>>i)&1]

class Curve:
    def __init__(self,Zs,mask,u,w,m):
        C,*Ds=Zs
        self.C=C;self.Ds=Ds;self.mask=mask
        dt=C(u*u)-C.beta
        i=int(C.k[-1])
        assert dt.v==expected[mask][2][i]
        k=(3*C.e+C.beta.v+dt.v)//2
        scale=C.ipow(k)
        A=96*(C.beta+2)*dt/scale**2
        B=-39*(24*C.beta*dt/scale**2)**2
        assert A.v==4 and B.v==0
        self.scale=scale
        self.A=A;self.B=B;self.Qx=(C.beta*w/u/scale)**2
        self.qs=[]
        for D in Ds:
            q=D.inject(dt/(scale**2))*(-48*(D.beta+2)+8*D.gamma)
            assert q.v==0 and (q*q+D.inject(A)*q+D.inject(B)).v>80
            assert (2*q+D.inject(A)).v<30
            self.qs.append(q)
        self.n=len(C.sigrows)+sum(len(D.sigrows) for D in Ds)
        assert not self.sig(self.Qx)
    def f(self,x):return x*(x*x+self.A*x+self.B)
    def df(self,x):return 3*x*x+2*self.A*x+self.B
    def dup(self,x):return (x*x-self.B)**2/(4*self.f(x))
    def sig(self,x,two=False):
        if x is None:return 0
        if not two:assert not x.zero() and not self.f(x).signature()
        if two:assert self.f(x).v>60
        s=(self.B if x.zero() else x).signature();off=len(self.C.sigrows)
        for D,q in zip(self.Ds,self.qs):
            h=D.inject(x)-q
            if two and h.v>60:
                assert not x.zero()
                h=D.inject(self.df(x))
            s+=h.signature()<<off
            off+=len(D.sigrows)
        return s
    def halves(self,x):
        # y^2 = x(x^2+Ax+B). The possible half-abscissae are
        # x+s +/- r*d for r^2=x, s^2=x^2+Ax+B, d^2=2x+A+2s.
        assert not self.f(x).signature()
        r=x.sqrt()
        if r is None:return []
        s=(x*x+self.A*x+self.B).sqrt()
        assert s is not None
        roots=[]
        for t in (s,-s):
            d=(2*x+self.A+2*t).sqrt()
            if d is None:continue
            for z in (d,-d):
                R=x+t+r*z
                assert not self.f(R).signature()
                assert (self.dup(R)-x).v>40
                roots.append(R)
        return roots
    def T2(self):
        pts=[self.C(0)]
        h=((self.A/2)**2-self.B).sqrt()
        if h is not None:
            pts+=[-self.A/2+h,-self.A/2-h]
        assert len(pts)==(3 if len(self.Ds)==2 else 1)
        return pts
    def torsion(self):
        candidates=[]
        for t in self.T2():
            candidates.append((2,t,self.sig(t,two=True)))
            root=self.B.sqrt() if t.zero() else (t*t-self.B).sqrt()
            if root is None:continue
            for X in (t+root,t-root):
                if self.f(X).signature():continue
                assert (self.dup(X)-t).v>60
                candidates.append((4,X,self.sig(X)))
        basis=[]
        for entry in sorted(candidates,key=lambda x:(-x[0],x[2])):
            if entry[2] not in span([t[2] for t in basis]):
                basis.append(entry)
        return candidates,basis
def check(verbose=True,context=None):
    if context is None:context=fields()
    rs={}
    for mask,u,w,m in controls:
        if verbose:print('MASK',mask)
        offset=0
        storage=[]
        for k,Zs in context.items():
            E=Curve(Zs,mask,u,w,m)
            J=E.halves(E.Qx)
            assert len(J)==(4 if len(E.Ds)==2 else 2)
            tor,basis=E.torsion()
            if verbose:print(k,'T',[(n,s) for n,r,s in tor],'basis',[(n,s<<offset) for n,r,s in basis],'halves',[E.sig(x)<<offset for x in J],flush=True)
            storage.append((E,offset,J,tor,basis))
            offset+=E.n
        rs[mask]=storage
    return rs
def verify_hilbert(C):
    """Test z² = a x² + b y² modulo pi^(2e+3).

    One of x,y must be a unit in a primitive triple. Set it to one.
    Its derivative has valuation <=e+1, so a modular solution lifts.
    """
    e=C.e
    rad=2*e+3
    mods=[1<<((rad+e-1-i)//e) for i in range(e)]
    m=max(mods)
    def canon(x):return tuple(t%M for t,M in zip(x,mods))
    def mult(a,b):return mul(a,b,C.h,m)
    pi=[0,1]+[0]*(e-2)
    digits=[e0(e,0)];t=e0(e)
    for _ in range(e+3):
        digits+=[plus(q,t) for q in digits]
        t=mult(t,pi)
    squares={canon(mult(q,q)) for q in digits}
    tests=[]
    for row in C.P['tests']:
        a=C.read(row)
        assert a.v in (0,1) and a.p>rad
        tests.append(canon([t<<a.s for t in a.c]))
    times={a:[mult(a,z) for z in squares] for a in tests}
    def bit(a,b):
        for v,w in [(a,b),(b,a)]:
            if any(canon(plus(v,t)) in squares for t in times[w]):return 0
        return 1
    H=[[bit(a,b) for a in tests] for b in tests]
    assert H==C.P['hilbert_matrix']
    assert rank([pack(t) for t in H])==e+2

def verify_columns(Fs):
    for k,Zs in Fs.items():
        C,*Ds=Zs
        for C0 in Zs:verify_hilbert(C0)
        pairs=[]
        for r in L['solutions']:
            f=C.read(r['d'])
            g=[D.read(r['z']) for D in Ds]
            pairs.append((f,g))
        for t in L['correction_generators']:
            f=C.read(t)
            pairs.append((C.u,[D.inject(f) for D in Ds]))
        for j,(f,Y) in enumerate(pairs):
            s=f.signature()
            off=len(C.sigrows)
            for D,y in zip(Ds,Y):
                s+=y.signature()<<off
                off+=len(D.sigrows)
            assert s==pack(ctx[k]['global_columns'][j]),(k,j)
        print(k,'Hilbert matrices and all 29 columns verified')
def local_result():
    source_check()
    field_check()
    context=fields()
    verify_columns(context)
    records=check(verbose=False,context=context)
    gamma_generators={561:(16,49),769:(72,85),849:(72,73),4096:(72,49)}
    expected_reps={561:[(32,3904,12)],769:[(96,134528,24)],849:[(32,132224,16)],
        4096:[(32,132224,16),(80,3904,12),(112,134080,28)]}
    extra={561:[(32,0,0)],769:[(96,1,1)],849:[(32,0,1)],
           4096:[(32,0,0),(80,0,1),(112,0,1)]}
    Wvals={
        561:[64,1048576,18253611008,180388626432],
        769:[832,14680064,99589554176,245685551104],
        849:[39627,1048576,99589554176,245685551104],
        4096:[39627,1048576,60934848512,148176371712]}
    Jvals={561:[14337,0,37648072704],769:[31864,13697024,118984015872],
           849:[14529,2162688,0],4096:[14529,2162688,0]}
    _,words=columns()
    for mask,rs in records.items():
        w=[sig<<off for E,off,J,tor0,basis in rs for n,r,sig in basis]
        j=[min(E.sig(x)<<off for x in J) for E,off,J,tor0,basis in rs]
        assert w==Wvals[mask] and j==Jvals[mask]
        q,t=gamma_generators[mask]
        T=sum(E.sig(E.C(0),two=True)<<off for E,off,J,tor0,basis in rs)
        assert T==combine(t,words[mask]) and T in span(w)
        offset=0
        h=0
        _,u,w0,m=next(c for c in controls if c[0]==mask)
        assert stats(u,w0,m)==expected[mask]
        for i,(E,off,J,tor0,basis) in enumerate(rs):
            C=E.C
            assert (16*E.B**2*(E.A**2-4*E.B)).v==(36,12,12)[i]
            assert 3*(16*(E.A**2-3*E.B)).v>=(36,12,12)[i]
            assert E.Qx.v and E.dup(E.Qx).v==-2*C.e-abs(E.Qx.v)
            assert C.e+abs(E.Qx.v)//2<1+C.e*(9-3-(36,12,12)[i]//12)
            assert len(basis)==(1,1,2)[i]
            assert off==offset
            if mask==769 and i==0:
                h+=half769(C,E.Ds[0])<<off
            else:
                for D in [C]+E.Ds:
                    h+=D.tangent(u,w0,3 if mask==769 else m)<<offset
                    offset+=len(D.sigrows)
                continue
            offset+=E.n
        assert offset==38
        assert h==(53757443128 if mask==769 else hs[mask])
        V=words[mask]
        assert [i for i in range(128)if not combine(i,V)]==[0,q]
        wb=w+[sum(j),h]
        assert rank(wb)==6
        norm=next(r for r in solve['records'] if r['mask']==mask)
        raw=[pack(v) for v in norm['basis']]
        rel=pack(solve['trivial_correction_relation'])
        uwords=[pack(r['word']) for r in universal]
        in_space={i for i in range(128) if combine(i,V) in span(wb)}
        G=span([q,t])
        classes=set(G)
        for rep,d,code in expected_reps[mask]:
            assert combine(rep,raw)==d<<8
            assert ((combine(code,uwords)<<8)^combine(rep,raw)) in (0,rel)
            block={rep^a for a in G}
            assert block.isdisjoint(classes)
            classes.update(block)
        assert in_space==classes
        for rep,js,hb in extra[mask]:
            assert (combine(rep,V)^js*sum(j)^hb*h) in span(w)
        print(mask,'W',w,'orders',[n for E,off,J,tor0,basis in rs for n,r,sig in basis])
        print('  J',j,'H',h,'rank 6. Preimages',sorted(in_space))
        print('  Residual (index, correction, universal code)',expected_reps[mask])
    print('PASS. Uses the supplied Selmer spaces. No global class is inferred from local membership.')
if __name__=='__main__':local_result()
