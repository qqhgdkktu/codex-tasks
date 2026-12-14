"""Verify odd-prime witnesses for 2-power divisibility on Konavle covers.
Use python3 odd_sieve.py revision-14.zip [full6.zip].
Only JSON is read. The seven-dimensional global upper spaces are inputs.
All finite local conclusions are recomputed. No third-party dependencies."""
from pathlib import Path
from fractions import Fraction as F
import sys, json, zipfile, math
sys.dont_write_bytecode=True
ROOT=next(path for path in Path(__file__).resolve().parents if (path/'families/arithmetic.py').is_file())
sys.path.insert(0,str(ROOT/'families'))
from arithmetic import BOUNDARY, chart, linear, psi
from verify import reductions
from dyadic import N_FINAL
from mask849 import pack, dot,rank
from hashlib import sha256
from functools import lru_cache

if not __debug__:
    raise SystemExit('Run with assertions enabled.')
Z=Path(sys.argv[1]) if __name__=='__main__' and len(sys.argv)>=2 else ROOT/'build/v2/dyadic.zip'
assert sha256(Z.read_bytes()).hexdigest()=='8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041'
def read(n):
    with zipfile.ZipFile(Z) as z:return json.loads(z.read(n+'.json'))
def conv(xs):return [(f.numerator,f.denominator) for f in map(F,xs)]
def ev(c,x,p):
    y=0
    for a,b in reversed(c):
        y=(x*y + (a if b==1 else a*pow(b,-1,p)))%p
    return y
def ch(a,p):
    v=pow(a,(p-1)//2,p);assert v in (1,p-1)
    return int(v!=1)
f=read('data/konavle_twist_basis')
fg=list(map(int,f['field_coefficients']))
assert fg==[360432,-26352,-46356,6432,-668,40,51,-2,1]
dfg=[j*c for j,c in enumerate(fg) if j]
beta=conv(f['beta_coefficients'])
gg=list(map(conv,f['S_unit_coefficients']))
h=read('konavle_full2_field')
lf=conv(h['field_coefficients']);lk=conv(h['K_generator_in_L'])
assert h['gamma']==['0','3/676']+['0']*14
ds=[conv(r['d']) for r in h['solutions']]
zs=[conv(r['z']) for r in h['solutions']]
co=list(map(conv,h['correction_generators']))
assert len(ds)==len(zs)==8 and len(co)==21
cc=read('konavle_all6_full2_solve')
lrel=pack(cc['trivial_correction_relation'])
mask0={561:F(1,4),769:F(4),849:F(1),4096:F(1,25)}
bb={r['mask']:list(map(pack,r['basis'])) for r in cc['records'] if r['mask'] in mask0}
known=read('konavle_known_point_lifts')['records']
pc={r['mask']:list(map(conv,r['points'][0]['point'])) for r in known if r['mask'] in mask0}
dc={r['mask']:conv(r['delta']) for r in known if r['mask'] in mask0}
for r in cc['records']:
    m=r['mask']
    if m not in bb:continue
    assert all(len(u)==29 for u in r['constraint_matrix']+r['basis']+[cc['trivial_correction_relation']])
    matrix=list(map(pack,r['constraint_matrix']))
    assert len(bb[m])==7 and rank(bb[m]+[lrel])==8 and rank(matrix)==21
    assert all(not dot(w,t) for w in bb[m]+[lrel] for t in matrix)

def root_eval(f,x,p):
    v=0
    for a in reversed(f):v=(v*x+a)%p
    return v

# A simple root above 19 witnesses that 3F(beta) is not a square in K.
assert root_eval(fg,5,19)==0 and root_eval(dfg,5,19)==3
assert ev(beta,5,19)==16 and ch(3*(129*16**2+48*16+48),19)==1

def common(p,t):
    reductions(p,N_FINAL)
    assert root_eval(fg,t,p)==0 and root_eval(dfg,t,p)
    b=ev(beta,t,p);assert psi(b)%p==0
    g=[ev(c,t,p) for c in gg]+[(pow(25,-1,p)-b)%p]
    h3=3*(129*b*b+48*b+48)%p
    if not b*h3 or not all(g):raise AssertionError('Required nonzero residue missing')
    d=[ev(c,t,p) for c in ds]
    if not all(d):raise AssertionError('Required nonzero residue missing')
    drow=pack([ch(x,p) for x in d])
    assert not dot(drow,lrel)
    if ch(h3,p):
        gamma=None
        zrow=None
    else:
        gamma=min(sqrt_set(h3,p))
        ell=676*gamma*pow(3,-1,p)%p
        assert ev(lf,ell,p)==0 and ev(lk,ell,p)==t
        assert ev(lf,-ell,p)==0 and ev(lk,-ell,p)==t
        z=[ev(c,ell,p) for c in zs]
        zbar=[ev(c,-ell,p) for c in zs]
        cr=[ev(c,t,p) for c in co]
        if not all(z+zbar+cr):raise AssertionError('Required nonzero residue missing')
        assert all((u*v-w)%p==0 for u,v,w in zip(z,zbar,d,strict=True))
        zrow=pack([ch(x,p) for x in z+cr])
        assert not dot(zrow,lrel)
    return b,g,gamma,drow,zrow
def curve(p,t,m,common_data):
    b,g,gamma,drow,zrow=common_data
    mu=mask0[m]
    v=mu.numerator*pow(mu.denominator,-1,p)%p
    if v in [b,0]:raise AssertionError('Required nonzero residue missing')
    relevant=[bc for bc in BOUNDARY if F(*chart(linear(bc)))**2==mu]
    assert len(relevant)==2
    for bc in relevant:
        n,dd=chart(linear(bc,p),p)
        assert dd%p and pow(n*pow(dd,-1,p),2,p)==v
    delta=math.prod(x for j,x in enumerate(g) if m>>j&1)%p
    assert delta==ev(dc[m],t,p)
    A=-48*(b+2)*delta%p
    B=48*(129*b*b+48*b+48)*delta*delta%p
    c=-2*A%p
    e=(A*A-4*B)%p
    assert e==(-39*(24*b*delta)**2)%p and B*e
    x,y=[ev(a,t,p) for a in pc[m]]
    assert x==48*delta*(v-b)*pow(v,-1,p)%p and (y*y-x*(x*x+A*x+B))%p==0
    assert x
    x0=(x+A+B*pow(x,-1,p))%p
    y0=y*(1-B*pow(x,-2,p))%p
    assert x0*y0 and (y0*y0-x0*(x0*x0+c*x0+e))%p==0
    q=(A+8*delta*gamma)%p if gamma is not None else None
    if q is not None:assert (q*q+c*q+e)%p==0
    def proj(row):return pack([dot(row,w) for w in bb[m]])
    r1=proj(drow);r2=proj(zrow) if zrow is not None else 0
    def sig(a):
        if a is None:return 0
        return ch(a or e,p)+2*(0 if q is None else ch(a-q if a!=q else q*(2*q+c),p))
    assert sig(x0)==(2*ch(3,p) if q is not None else 0)
    return c,e,x0,y0,r1,r2,sig

def rootsqrt(a,p):
    if not a:return 0
    if pow(a,(p-1)//2,p)!=1:return None
    h=p-1;s=(h&-h).bit_length()-1
    k=h>>s
    if s==1:return pow(a,(p+1)//4,p)
    z=2
    while not ch(z,p):z+=1
    c=pow(z,k,p);r=pow(a,(k+1)//2,p);t=pow(a,k,p);m=s
    while t!=1:
        i,w=0,t
        while w!=1:w=w*w%p;i+=1
        assert i<m
        b=pow(c,1<<(m-i-1),p)
        c=b*b%p
        r=r*b%p
        t=t*c%p
        m=i
    assert (r*r-a)%p==0
    return r

WITNESSES={
    561: (16, 49, [(37061, 7639), (73751, 21165), (94063, 55732), (1427093, 506092), (36793, 26114), (97841, 69464), (60167, 27567), (242197, 166703)]),
    769: (72, 85, [(94063, 55732), (110917, 95), (847201, 784442), (2671969, 713574), (215123, 39742), (242197, 166703), (344189, 145775), (283, 264)]),
    849: (72, 73, [(37139, 13878), (110917, 95), (343423, 208050), (2671969, 713574), (4610399, 641150), (242197, 166703), (17047, 9425), (593, 317)]),
    4096: (72, 49, [(110917, 95), (757481, 710442), (2527673, 2230552), (4610399, 641150), (92051, 38582), (3241853, 1228048), (19163, 10493), (77003, 5074), (242197, 166703)]),
}

def sqrt_set(a,p):
    y=rootsqrt(a%p,p)
    if y is None:
        assert ch(a,p)==1
        return set()
    assert y*y%p==a%p
    return {y,-y%p}

def recover(p,c,e,x0,sig,K):
    """Enumerate all preimages of O and +/-2Q0 under repeated doubling.
    For X != 0, z=X+e/X solves z^2-4xz-4(e+cx)=0 when x=x(2P).
    Each valid z then gives the quadratic X^2-zX+e=0.
    """
    half=(p+1)//2
    def twice(x):
        if x is None:return None
        den=(4*x*(x*x+c*x+e))%p
        return (x*x-e)**2*pow(den,-1,p)%p if den else None
    @lru_cache(maxsize=None)
    def preimage(x):
        if x is None:
            return {None,0}|{(-c+y)*half%p for y in sqrt_set(c*c-4*e,p)}
        pts=set()
        for w in sqrt_set(x*x+c*x+e,p):
            z=2*(x+w)%p
            for y in sqrt_set(z*z-4*e,p):
                X=(z+y)*half%p
                if pow(X*(X*X+c*X+e),(p-1)//2,p)!=p-1:
                    pts.add(X)
        assert all(twice(X)==x for X in pts)
        return pts
    cur={None,twice(x0)}
    for k in range(1,K+1):
        cur={u for x in cur for u in preimage(x)}
        yield {sig(x) for x in cur}

def verify(m,K=10):
    Q,T,places=WITNESSES[m]
    living=[set(range(128)) for _ in range(K)]
    rows=[]
    for p,t in places:
        a=common(p,t)
        c,e,x0,y0,r1,r2,sig=curve(p,t,m,a)
        rows.extend([r1,r2])
        def local(j):return dot(j,r1)+2*dot(j,r2)
        assert local(T)==sig(0) and local(Q)==sig(x0)
        for k,vals in enumerate(recover(p,c,e,x0,sig,K)):
            living[k]&={j for j in range(128) if local(j) in vals}
    assert rank(rows)==7
    assert living[0]=={0,Q,T,Q^T}
    assert all(r=={0,T} for r in living[1:])
    print(m,len(places),'places, rank 7, Q and T:',Q,T,'; k=1:',sorted(living[0]),f'; k=2..{K}:',sorted(living[1]))
    return living

if __name__=='__main__':
    if len(sys.argv)>2:
        path=Path(sys.argv[2])
        assert sha256(path.read_bytes()).hexdigest()=='d0844c5686065bda8b953369e12d60e1ec551f12b7887f69de7954bab997b18a'
        with zipfile.ZipFile(path) as z:
            for name in ['data/konavle_twist_basis','konavle_full2_field']:
                other=json.loads(z.read(name+'.json'))
                for k,v in read(name).items():
                    if k not in ('packet_scope',):assert other[k]==v
    for m in mask0:verify(m)
    print('Conditional conclusion: Q(u) equals +/-Q0 modulo 2048 E-prime(K).')
