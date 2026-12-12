"""Dyadic place arithmetic for the verification of a tangent Kummer class."""
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
from json import loads
from hashlib import sha256
from functools import reduce
from operator import xor


import sys
if not __debug__:
    raise SystemExit('Run with assertions enabled.')
if len(sys.argv)!=2:
    raise SystemExit('Usage: python3 coherent.py /path/to/dyadic.zip')
packet = Path(sys.argv[1])
assert sha256(packet.read_bytes()).hexdigest()=='8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041'
with ZipFile(packet) as z:
    def data(s):return loads(z.read(s+'.json'))
    K=data('data/konavle_twist_basis')
    L=data('konavle_full2_field')
    ctx=data('konavle_all6_full2_local')['contexts']
    solve=data('konavle_all6_full2_solve')
    lifts=data('konavle_known_point_lifts')
    known=data('konavle_selmer_q_tangent_admission')
    universal=data('data/konavle_selmer_pairing')['universal_basis']

def val(x):
    def v(k): return (k&-k).bit_length()-1
    x=F(x)
    return v(x.numerator)-v(x.denominator) if x else 10**6

def mul(a,b,f,mod=0):
    n=len(f)-1; assert f[-1]==1
    c=[0]*(2*n-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                c[i+j]+=x*y
    for i in range(len(c)-1,n-1,-1):
        if c[i]:
            for j in range(n):c[i-n+j]-=f[j]*c[i]
    return [t%mod if mod else t for t in c[:n]]

def transform_global(f,p):
    n=len(f)-1;f=list(map(int,f));p=list(map(F,p))
    powers=[[1]+[0]*(n-1)]
    for _ in range(n):powers.append(mul(powers[-1],p,f))
    # Solve powers[0:n]^T*[g(alpha), gen] = [-pi^n,theta]
    A=[[*powers_col,F(-powers[-1][i]),F(i==1)] for i,powers_col in enumerate(zip(*powers[:-1]))]
    for i in range(n):
        k=next(j for j in range(i,n) if A[j][i])
        A[k],A[i]=A[i],A[k]
        a=F(A[i][i])
        A[i]=[v/a for v in A[i]]
        for j in range(n):
            if i!=j and A[j][i]:
                b=A[j][i]
                A[j]=[c-b*d for c,d in zip(A[j],A[i])]
    assert all(r[-2].denominator==1 for r in A)
    return [int(r[-2]) for r in A]+[1],[r[-1] for r in A]

def places():
    for k in ['2:0','2:1','2:2']:
        row=ctx[k]
        for j,P in enumerate([row['K']]+row['L']):
            yield (k,j,P,(K if not j else L)['field_coefficients'])
def prod_poly(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): c[i+j]+=x*y
    return c

def hensel(g,e,bits):
    assert val(g[0])==1 and all(x%2==0 for x in g[:e]) and g[e]%2
    P=[0]*e+[1];Q=[x%2 for x in g[e:]]
    for r in range(1,bits):
        a=1<<r
        diff=[x-y for x,y in zip(g,prod_poly(P,Q))]
        assert all(x%a==0 for x in diff)
        s=[(x//a)%2 for x in diff]
        for j in range(e):
            if s[j]:
                P[j]+=a
                for l,q in enumerate(Q):s[j+l]^=q%2
        for j in range(len(Q)):Q[j]+=a*s[j+e]
        assert Q[-1]==1
    assert all((x-y)%(1<<bits)==0 for x,y in zip(g,prod_poly(P,Q)))
    return P

def plus(*terms):return [sum(c) for c in zip(*terms)]
def smul(x,a):return [x*y for y in a]
def e0(n,x=1):return [x]+[0]*(n-1)
def ev(c,x,f):
    w=e0(len(f)-1,0)
    for t in reversed(c):
        w=mul(w,x,f)
        w[0]+=F(t)
    return w

def pack(row):return sum(t<<j for j,t in enumerate(row))
def combine(m,l):return reduce(xor,(x for j,x in enumerate(l) if m>>j&1),0)

class Local:
    def __init__(self,k,j,P,f):
        self.k,self.j,self.P,self.f=k,j,P,list(map(int,f))
        self.e=e=P['e'];n=len(f)-1
        g,a=transform_global(f,P['tests'][0]);self.g=g
        self.h=hensel(g,e,140)
        self.powers=[e0(n)]
        for _ in range(n-1):
            self.powers.append(mul(self.powers[-1],a,g))
        assert not any(ev(f,a,g))
        assert ev(P['tests'][0],a,g)==[0,1]+[0]*(n-2)
        assert P['f']==1
        assert self.val(P['tests'][0])==1
        assert all(self.val(a)>0 for a in P['prime_basis'])
        self.tests=[self.unit(r) for r in P['tests'][1:]]
        self.sigrows=list(map(pack,P['hilbert_matrix']))
        pi=[0,1]+[0]*(e-2)
        self.one=e0(e)
        digits=[self.one]
        t=self.one
        for _ in range(e):
            t=self.pmul(t,pi)
            digits+= [plus(q,t) for q in digits]
        self.squares={self.canon(self.pmul(q,q)) for q in digits}
        assert len(self.squares)==1<<(e-1)
        self.subsets=[self.one]
        for f0 in self.tests:
            self.subsets+=[self.pmul(q,f0) for q in self.subsets]
        assert sum(self.canon(q) in self.squares for q in self.subsets)==1
    def pmul(self,x,y):return mul(x,y,self.h,8)
    def canon(self,x):return tuple(t%(4 if i else 8) for i,t in enumerate(x))
    def reduce(self,c):
        f=self.h;e=self.e
        q=plus(*[smul(F(t),p) for t,p in zip(c,self.powers)])
        k=max([0]+[-val(z) for z in q])
        assert k<=120
        M=1<<(k+10)
        num=[int((z*(1<<k)).numerator)*pow(int((z*(1<<k)).denominator),-1,M)%M for z in q]
        for i in reversed(range(e,len(num))):
            if num[i]:
                for j in range(e):num[i-e+j]=(num[i-e+j]-f[j]*num[i])%M
        return [F(z,1<<k) for z in num[:e]]
    def val(self,c):return min(10*self.e,min(self.e*val(z)+j for j,z in enumerate(self.reduce(c))))
    def unit(self,c):
        r=self.reduce(c)
        assert all(t.denominator==1 for t in r) and r[0]%2
        return [int(t)%8 for t in r]
    def sig(self,c):
        u=self.unit(c)
        w=[j for j,s in enumerate(self.subsets) if self.canon(self.pmul(s,u)) in self.squares]
        assert len(w)==1
        return combine(w[0]<<1,self.sigrows)
    def tangent(self,u,w,m):
        f=self.f;n=len(f)-1;e=self.e
        if self.j:
            beta=ev(K['beta_coefficients'],list(map(F,L['K_generator_in_L'])),f)
            gamma=list(map(F,L['gamma']))
        else:beta=list(map(F,K['beta_coefficients']))
        assert self.val(beta)==e*{'2:0':2,'2:1':-2,'2:2':0}[self.k]
        dt=plus(e0(n,u*u),smul(-1,beta))
        vdt=self.val(dt)
        assert vdt%e==0
        assert vdt==(e//(4,2,2)[int(self.k[-1])])*expected[next(mask for mask,v,*_ in controls if u==v)][2][int(self.k[-1])]
        # Square multiplier: normalize U by (dt*w/2^(v2(dt)+v2(w)))^4.
        a=smul(96,mul(plus(beta,e0(n,2)),dt,f))
        t=mul(beta,dt,f);b=smul(-39*24**2,mul(t,t,f))
        if self.j:
            q=plus(smul(-F(1,2),a),smul(8,mul(dt,gamma,f)))
            a=plus(a,q)
        lam=F(2)**(vdt//e+val(w))
        D=smul((w/lam)**2,mul(dt,dt,f))
        z=(F(2)**m/lam)**2
        A=smul(z,a);B=smul(z*z,b)
        X=plus(mul(D,D,f),smul(-1,mul(A,D,f)),smul(-1,B))
        return self.sig(X)

controls=[(561,F(1,2),F(33,4),-2),(769,F(2),F(48),4),
          (4096,F(1,5),F(177,25),1),(849,F(1),F(15),1)]
psi_coeff=(256,-2816,-1184,17200,47617,85798,37057,-8,2704)
e=(4,2,2)
vb=(8,-4,0)
def stats(u,w,m):
    v=u*u
    assert 129*v*v+48*v+48==w*w
    vn=val(sum(a*v**j for j,a in enumerate(psi_coeff)))-val(psi_coeff[-1])
    vd=[min(val(v)*a,b) for a,b in zip(e,vb)]
    j,=[i for i in range(3) if val(v)*e[i]==vb[i]]
    assert vn>sum(vd)
    vd[j]+=vn-sum(vd)
    g=[(3*a+b-d)//2-a*val(w) for a,b,d in zip(e,vb,vd)]
    assert all((3*a+b+d)%2==0 for a,b,d in zip(e,vb,vd))
    assert m==max(-((x-1)//j) for x,j in zip(g,e))
    D=10+val(w)
    fw=[val(t/w**2)+j*D for j,t in enumerate((516*u**3+96*u,774*u*u+48,516*u,129),1)]
    wb=min((a-2)//j for j,a in enumerate(fw,1))
    assert D>val(u) and wb>1
    rows=[]
    for a,d,g0 in zip(e,vd,g):
        f1=[a*(D+val(2*u))-d,a*2*D-d]
        W=min((b-2*a)//j for c in [f1,[a*b for b in fw]] for j,b in enumerate(c,1))
        assert W>a
        h=g0+D*a
        r=g0+m*a
        assert h>=r>=1 and r+W>=a+1
        rows.append((g0,W,h,r,r+W))
    return D,wb,vd,rows

expected={
  561:(8,8,[-8,0,-4],[(22,32,54,14,46),(5,12,21,1,13),(9,16,25,5,21)]),
  769:(14,9,[16,-4,0],[(-14,36,42,2,38),(-5,18,23,3,21),(-5,18,23,3,21)]),
  4096:(10,9,[0,-4,6],[(10,36,50,14,50),(3,19,23,5,24),(0,12,20,2,14)]),
  849:(10,9,[0,-4,8],[(10,36,50,14,50),(3,19,23,5,24),(-1,10,19,1,11)])}

hs={561:3211264,769:832,4096:18253611008,849:53754200064}
def general(X,c,r):
    assert not r%2
    # pi^r removed in the local ring after multiplying by rational power
    e=X.e
    d=(r+e-1)//e
    scale=F(2)**(-d)
    t=ev([0]*(d*e-r)+[1],list(map(F,X.P['tests'][0])),X.f)
    sig1=X.sig(smul(scale,mul(t,c,X.f)))
    w=ev([0]*e+[F(1,2)],list(map(F,X.P['tests'][0])),X.f)
    return sig1^(X.sig(w) if d%2 else 0)

def tor(X,u):
    f=X.f;n=len(f)-1;e=X.e
    if not X.j:return X.sig(e0(n,-39))
    beta=ev(K['beta_coefficients'],list(map(F,L['K_generator_in_L'])),f)
    gamma=list(map(F,L['gamma']))
    dt=plus(e0(n,u*u),smul(-1,beta))
    q=mul(dt,plus(smul(48,plus(beta,e0(n,2))),smul(-8,gamma)),f)
    return general(X,q,3*e+X.val(beta)+X.val(dt))
def columns():
    gs=[pack(sum((ctx[k]['global_columns'][j] for k in ['2:0','2:1','2:2']),[])) for j in range(29)]
    return gs,{x['mask']:[combine(pack(v),gs) for v in x['basis']] for x in solve['records']}

def source_check():
    M=240351519614380561620221595159598561376792031676810394160
    N=64*M
    assert val(N)==10
    assert (N-2)**2-38>16*10**115 and 4*10**115-5>10**115
    def add(P,Q):
        if P is None:return Q
        if Q is None:return P
        x,y=P; z,w=Q
        if x==z and y==-w:return None
        a=F(3*x*x-48*x-1404,2*y) if x==z else F(y-w,x-z)
        r=a*a+24-x-z
        return r,a*(x-r)-y
    basis=((-27,27),(-26,52),(-18,108))
    for P,d in zip(basis,(2,2,3)):
        R=add(P,P);X,Y=add(R,R)
        assert val(X)==-2*d and val(Y)==-3*d
    def control(c):
        S=None
        for n,(x,y) in zip(c,basis):
            for _ in range(abs(n)):
                S=add(S,(x,-y if n<0 else y))
        if S is None:return F(1),F(15)
        x,y=S
        u=F(5*y+24*x+936,5*y-51*x-936)
        w=F(2*(u-1)**2*x-153*u*u-72,15)
        return abs(u),abs(w)
    b=[(-1,-1,-1),(-1,-1,0),(-1,-1,1),(-1,0,0),
       (0,-1,1),(0,0,0),(0,0,1),(0,0,2)]
    assert sorted(map(control,b))==sorted([(u,w) for _,u,w,_ in controls]*2)
    for u in range(3):
        for x in range(3):
            C=(u-1)**2*x*x-(153*u*u+72)*x-1404*(u+1)**2
            Cu=2*(u-1)*x*x-306*u*x-2808*(u+1)
            assert (u-1)*Cu==2*C+6*((51*u+24)*x+936*(u+1))

def field_check():
    f=list(map(int,K['field_coefficients']))
    h=list(map(int,L['field_coefficients']))
    beta=list(map(F,K['beta_coefficients']))
    assert not any(ev(psi_coeff,beta,f))
    theta=list(map(F,L['K_generator_in_L']))
    assert not any(ev(f,theta,h))
    gamma=list(map(F,L['gamma']))
    assert mul(gamma,gamma,h)==ev([144,144,387],ev(beta,theta,h),h)
    gens=[list(map(F,s)) for s in K['S_unit_coefficients']]
    gens.append(plus(e0(8,F(1,25)),smul(-1,beta)))
    for m,u,w,_ in controls:
        packet_row=next(r for r in lifts['records'] if r['mask']==m)
        dt=e0(8)
        for j,g in enumerate(gens):
            if m>>j&1:dt=mul(dt,g,f)
        assert list(map(F,packet_row['delta']))==dt
        p=packet_row['points'][0]
        assert F(p['v'])==u*u
        rho=list(map(F,p['y']))
        assert mul(mul(rho,rho,f),dt,f)==smul((u*w)**2,plus(e0(8,u*u),smul(-1,beta)))

def half769(X,Y):
    e=X.e
    assert e==4 and Y.e==8
    one=e0(e)
    pi=[0,1,0,0]
    def mult(*a):return reduce(lambda v,w:mul(v,w,X.h,1<<10),a)
    def sub(x,y):return plus(x,smul(-1,y))
    def sq(x):return mult(x,x)
    def v(x):return min(40,min(e*val(z)+j for j,z in enumerate(x)))
    def inv(x):
        assert v(x)==0
        z=one
        for _ in range(7):
            z=mult(z,sub(smul(2,one),mult(x,z)))
        assert v(sub(mult(z,x),one))>=40
        return z
    def normed(x):
        assert all(y.denominator==1 for y in x)
        return [int(y)%(1<<10) for y in x]
    beta=list(map(F,K['beta_coefficients']))
    d=normed(X.reduce(smul(F(1,16),sub(e0(8,4),beta))))
    bb=normed(X.reduce(smul(F(1,4),beta)))
    assert v(d)==v(bb)==0
    # eta = 2/pi^4, pi^4 / 2 from the Eisenstein polynomial.
    eta=inv([-(a//2) for a in X.h[:-1]])
    A=smul(6,mult(eta,plus(smul(2,bb),one),d))
    B=smul(-39,sq(smul(3,mult(eta,bb,d))))
    Z=smul(-1,mult(sq(pi),inv(smul(3,d))))
    assert (v(A),v(B),v(Z))==(4,0,2)
    r=[535,5,886,923]
    y=[2912,4080,3102,3964]
    f=mult(r,plus(sq(r),mult(A,r),B))
    assert v(f)==12 and v(sub(sq(y),f))>=36 and v(smul(2,y))==10
    den=smul(4,f);num=sq(sub(sq(r),B))
    assert v(den)==20 and v(num)==24
    assert all(t%32==0 for t in num+den)
    x2=mult([a//32 for a in num],inv([a//32 for a in den]))
    # After division by 2^5, values are certified modulo pi^20.
    assert v(x2)==4
    rem=sub(x2,mult(sq(Z),plus(sq(x2),mult(A,x2),B)))
    assert min(v(rem),20)>=15
    def global_u(c):
        return ev(c,list(map(F,X.P['tests'][0])),X.f)
    R=global_u(r)
    lam2=smul(256,global_u([0,0,0,0,1]))
    xr=mul(lam2,R,X.f)
    betaL=ev(K['beta_coefficients'],list(map(F,L['K_generator_in_L'])),Y.f)
    deltaL=sub(e0(16,4),betaL)
    gamma=list(map(F,L['gamma']))
    q=mul(deltaL,plus(smul(-48,plus(betaL,e0(16,2))),smul(8,gamma)),Y.f)
    xrL=ev(xr,list(map(F,L['K_generator_in_L'])),Y.f)
    diff=smul(F(1,256),sub(xrL,q))
    assert Y.val(diff)==20
    u0,u1=X.sig(R),general(Y,diff,20)
    assert (u0,u1)==(56,496)
    return u0+(u1<<6)

def residual_4096(h,t):
    b=[pack(v) for v in next(r['basis'] for r in solve['records'] if r['mask']==4096)]
    rel=pack(solve['trivial_correction_relation'])
    cols=columns()[1][4096]
    assert [j for j in range(128) if combine(j,cols)==0]==[0,72]
    assert [j for j in range(128) if combine(j,cols)==t]==[49,121]
    assert [j for j in range(128) if combine(j,cols)==h^t]==[56,112]
    words=[pack(r['word']) for r in universal]
    assert combine(28,words)==134080
    assert [i for i in range(21) if 134080>>i&1]==[6,7,8,9,11,17]
    for j,u in ((112,28),(56,29)):
        assert (combine(j,b)^(combine(u,words)<<8)) in (0,rel)
    print('4096 translated words 56,112. Residual scalar correction word 134080.')

def main():
    source_check()
    field_check()
    loc={}
    offset=0
    H={m:0 for m,*_ in controls}
    T={m:0 for m,*_ in controls}
    H1=0
    for k,j,P,f in places():
        X=Local(k,j,P,f)
        loc[k,j]=X
        for mask,u,w,m in controls:
            assert stats(u,w,m)==expected[mask]
            H[mask]+=X.tangent(u,w,m)<<offset
            T[mask]+=tor(X,u)<<offset
        if k!='2:0':
            H1+=X.tangent(F(2),F(48),3)<<offset
        offset+=len(P['tests'])
    assert offset==38
    assert H==hs
    assert T=={561:18254659648,769:832,4096:148177420288,849:1048576}
    H1+=half769(loc['2:0',0],loc['2:0',1])
    assert H1==53757443128
    assert (pack(known['tangent_Kummer_signature'])^H[849])==(1048576^99589554176^245685551104)
    rows=columns()[1]
    expected_pre={561:[],769:[29,85],4096:[9,65],849:[]}
    for mask,h in H.items():
        s=rows[mask]
        pre=[j for j in range(128) if combine(j,s)==h]
        assert pre==expected_pre[mask]
        print(mask,'tangent',h,'torsion T',T[mask],'direct Selmer indices',pre)
    assert all(combine(j,rows[769])!=H1 for j in range(128))
    print('769 after dividing once further',H1,'direct Selmer indices []')
    residual_4096(H[4096],T[4096])
    print('PASS. No claim of exclusion from the direct indices alone.')
if __name__=='__main__':
    main()
