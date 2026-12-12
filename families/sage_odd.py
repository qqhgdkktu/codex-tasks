"""Independent check of the source and all odd-place lists with SageMath.
Run Sage's Python with the revision-14 ZIP as argument. Only the witness
locations, expected words and pinned arithmetic data are shared. The
cyclic-factor calculation needs no iterative halving or square-root tree.
"""
from sage.all import (QQ, ZZ, EllipticCurve, GF, PolynomialRing, matrix, prod,
                      set_random_seed)
from zipfile import ZipFile
from json import loads
from hashlib import sha256
from pathlib import Path
import ast, sys

if not __debug__:
    raise SystemExit('Run with assertions enabled.')
set_random_seed(124)
from sage.version import version
print("SageMath",version,flush=True)
z=Path(sys.argv[1])
assert sha256(z.read_bytes()).hexdigest()=='8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041'
def record(n):
    with ZipFile(z) as ar:
        return loads(ar.read(n+'.json'))
tree=ast.parse(Path(__file__).with_name('odd_sieve.py').read_text())
W,=[ast.literal_eval(t.value) for t in tree.body if isinstance(t,ast.Assign)
    and any(isinstance(v,ast.Name) and v.id=='WITNESSES' for v in t.targets)]
A=record('data/konavle_twist_basis')
B=record('konavle_full2_field')
S=record('konavle_all6_full2_solve')
N=ZZ('15382497255320355943694182090214307928114690027315865226240')
E=EllipticCurve(QQ,[0,-24,0,-1404,0])
basis=[E(x,y) for x,y in [(-27,27),(-26,52),(-18,108)]]
assert E.torsion_order()==2 and E.rank(proof=True,use_database=False)==3
sat,index,reg=E.saturation(basis)
assert index==1 and len(sat)==3
print('Q source rank 3, torsion 2, saturation index 1.',flush=True)
controls=[(-1,-1,-1),(-1,-1,0),(-1,-1,1),(-1,0,0),
          (0,-1,1),(0,0,0),(0,0,1),(0,0,2)]
def chart(P):
    if not P:return 1
    x,y=P.xy()
    n=5*y+24*x+936
    d=5*y-51*x-936
    if not n and not d:return -chart(P+P.curve()(0,0))
    assert d
    return n/d
control_pts=[sum((n*P for n,P in zip(c,basis)),E(0)) for c in controls]
assert sorted(chart(t)**2 for t in control_pts)==sorted([QQ(v) for v in ('1/4','1','4','1/25')]*2)

def possible(n,d,k):
    """Parities of solutions to 2^k x = d modulo n, as far as visible mod 2."""
    e=n.valuation(2)
    if d%(1<<min(e,k)):return ()
    if not e:return (0,)
    if e<=k:return (0,1)
    return ((int(d)>>k)&1,)

def row(m,v,w,p,t):
    F=GF(p)
    R=PolynomialRing(F,'U')
    def val(c,x=t):return R(list(map(QQ,c)))(F(x))
    f=R(list(map(QQ,A['field_coefficients'])))
    assert not f(F(t)) and f.derivative()(F(t))
    C=E.change_ring(F)
    assert C.discriminant() and all(N*C(P)==0 for P in basis)
    assert sum(1 for P in control_pts if chart(P)**2==v and chart(C(P))**2==F(v))==2
    b=val(A['beta_coefficients'])
    g=3*(129*b*b+48*b+48)
    delta=F(v)-b
    packet=prod(h for j,h in enumerate([val(d) for d in A['S_unit_coefficients']]+[F(1)/25-b]) if m>>j&1)
    assert delta and packet and (delta/packet).is_square()
    a2=96*(b+2)*delta
    a4=-39*(24*b*delta)**2
    D=EllipticCurve(F,[0,a2,0,a4,0])
    Q0=D.lift_x((b*F(w))**2/F(v))
    assert Q0[1]
    split=g.is_square()
    if split:
        gamma=g.sqrt()
        ell=676*gamma/3
        assert val(B['K_generator_in_L'],ell)==F(t)
        assert not val(B['field_coefficients'],ell)
        q=-a2/2+8*delta*gamma
        assert q*q+a2*q+a4==0
    def bit(x):
        assert x
        return int(not x.is_square())
    def sig(P):
        if not P:return 0
        x=P[0]
        s=bit(x if x else a4)
        if split:s+=2*bit(x-q if x!=q else q*(2*q+a2))
        return s
    columns=[bit(val(r['d']))+(2*bit(val(r['z'],ell)) if split else 0)
             for r in B['solutions']]
    columns.extend(2*bit(val(c)) if split else 0 for c in B['correction_generators'])
    def lin(bits):
        s=0
        for v,c in zip(bits,columns,strict=True):
            if v:s^=c
        return s
    assert lin(S['trivial_correction_relation'])==0
    words=[0]
    for v in next(r['basis'] for r in S['records'] if r['mask']==m):
        words+=[i^lin(v) for i in words]
    assert words[W[m][0]]==sig(Q0) and words[W[m][1]]==sig(D(0,0))
    G=D.abelian_group()
    gens=[P.element() for P in G.gens()]
    orders=[P.order() for P in gens]
    assert prod(orders)==D.cardinality()
    target=G.discrete_log(-2*Q0)
    assert sum((n*P for n,P in zip(target,gens)),D(0))==-2*Q0
    def allowed(k,d):
        ans={0}
        for n,r,P in zip(orders,d,gens,strict=True):
            ans={a^(j*sig(P)) for a in ans for j in possible(n,r,k)}
        return ans
    out=[]
    for k in range(1,11):
        ok=allowed(k,[0]*len(gens))|allowed(k,target)
        out.append({i for i,h in enumerate(words) if h in ok})
    return words,out
pairs=set()
count=0
for m,v,w in [(561,'1/4','33/4'),(769,'4','48'),(849,'1','15'),(4096,'1/25','177/25')]:
    a,b,witness=W[m]
    live=[set(range(128)) for _ in range(10)]
    cols=[]
    for p,t in witness:
        pairs.add((p,t));count+=1
        words,tests=row(m,QQ(v),QQ(w),p,t)
        cols.append(words)
        live=[x&y for x,y in zip(live,tests,strict=True)]
    assert len(set(zip(*cols)))==128
    assert live==[{0,a,b,a^b}]+[{0,b}]*9
    print(m,len(witness),'k=1',sorted(live[0]),'k=2..10',sorted(live[-1]),flush=True)
assert len(pairs)==25 and count==33
print('PASS: 33 reductions over 25 places, all ten levels.')


# Independent group-structure verification of the later, higher-order rows.
tree=ast.parse(Path(__file__).with_name('deeper_odd.py').read_text())
extra,=[ast.literal_eval(t.value) for t in tree.body if isinstance(t,ast.Assign)
        and any(isinstance(v,ast.Name) and v.id=='cases' for v in t.targets)]
charts={561:('1/4','33/4'),769:('4','48'),4096:('1/25','177/25')}
coeffs=loads(Path(__file__).with_name('quartics.json').read_text())['quartics']
expected_bits=[[0],[1],[],[0,1,1],[1,1,0],[0,0,0]]
for (m,p,t,h,d),bits in zip(extra,expected_bits,strict=True):
    F=GF(p);R=PolynomialRing(F,'U')
    v,w=map(QQ,charts[m])
    f=R(list(map(QQ,A['field_coefficients'])))
    assert not f(F(t)) and f.derivative()(F(t))
    C=E.change_ring(F)
    assert C.discriminant() and all(N*C(P)==0 for P in basis)
    assert sum(1 for P in control_pts if chart(P)**2==v and chart(C(P))**2==F(v))==2
    b=R(list(map(QQ,A['beta_coefficients'])))(F(t))
    delta=F(v)-b
    a2=96*(b+2)*delta
    a4=-39*(24*b*delta)**2
    assert (a2*a2-4*a4).is_square() and not F(3).is_square()
    D=EllipticCurve(F,[0,a2,0,a4,0])
    Q0=D.lift_x((b*F(w))**2/F(v))
    assert Q0[1] and Q0.order().valuation(2)==h
    assert max(n.valuation(2) for n in D.abelian_group().invariants())==h
    if bits:
        scalars=[R(list(map(QQ,r['X4'])))(b) for r in coeffs if r['mask']==m]
        assert all(scalars) and [int(not c.is_square()) for c in scalars]==bits
    print(m,p,'two-primary exponent',h,'bits',bits,flush=True)
print('PASS: six additional witness places.')
