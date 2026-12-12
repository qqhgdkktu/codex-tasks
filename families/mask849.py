"""Finite deductions in Section 6, conditional on the specified Selmer and
local data of rStation discussion 128, comment BGzYAqCex9aE5i4I, revision 14.

With no argument this runs on the small numerical tables printed in the
manuscript. Pass the original ZIP to recover the tables directly from JSON.
No external programs are executed. This is not a Sage/PARI Selmer replay.
"""
from fractions import Fraction
from functools import reduce
from hashlib import sha256
from itertools import product
import json
from math import prod
from operator import xor
from pathlib import Path
import sys
from zipfile import ZipFile

from arithmetic import BOUNDARY, chart, linear, psi
from verify import reductions

HASH='8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041'
LOCAL=[1048576,53756362752,37650276810,148176372480,
       166431032064,148176371712,148176372480]
FIRST=[9,250,20,0,0,0,0]
TOR=[39627,1048576,99589554176,245685551104]
HALF=[14529,3211264,0]
VALUES=[213,114,150,19,222,50,181,259]
# 13 degree-one places. Each pair is (rational prime, residue of theta).
PLACES=[(31,8),(47,10),(53,32),(53,35),(53,36),(71,60),(97,2),
        (97,47),(101,65),(101,99),(131,6),(131,98),(137,84)]
ROWS=[0x15d9,0x11ea,0xb1a,0x1296,0xf07,0x10f7,0xa18,0xaa9,
      0x1d33,0x404,0x7f3,0x9ff,0xdb6]
TAILS=[8,14,1,10,3,15,2,4,13,0,3,4,2]
CONTROLS=[Fraction(1),Fraction(4),Fraction(1,4),Fraction(1,25)]


def pack(bits):
    assert all(v in (0,1) for v in bits)
    return sum(int(x)<<i for i,x in enumerate(bits))


def combine(mask,columns):
    assert 0<=mask<1<<len(columns)
    return reduce(xor,(x for i,x in enumerate(columns) if mask>>i & 1),0)


def dot(a,b):
    return (a&b).bit_count()%2


def rank(words):
    basis={}
    for x in words:
        while x:
            col=x.bit_length()-1
            if col not in basis:
                basis[col]=x
                break
            x^=basis[col]
    return len(basis)


def character(value,p):
    c=pow(value,(p-1)//2,p)
    assert c in (1,p-1)
    return int(c!=1)


def evaluate(poly,t,p):
    r=0
    for v in reversed(poly):
        c=Fraction(v)
        r=(r*t+c.numerator*pow(c.denominator,-1,p))%p
    return r


def import_data(path):
    assert sha256(path.read_bytes()).hexdigest()==HASH, "Expected revision 14"
    with ZipFile(path) as z:
        def read(name):
            return json.loads(z.read(name+'.json'))
        def item(name):
            return next(t for t in read('konavle_'+name)['records'] if t['mask']==849)
        field=read('data/konavle_twist_basis')
        f=list(map(int,field['field_coefficients']))
        assert f==[360432,-26352,-46356,6432,-668,40,51,-2,1]
        df=[i*c for i,c in enumerate(f) if i]
        def place(p,t):
            assert not evaluate(f,t,p) and evaluate(df,t,p)
            b=evaluate(field['beta_coefficients'],t,p)
            assert not psi(b)%p
            g=[evaluate(c,t,p) for c in field['S_unit_coefficients']]
            return b,g+[(pow(25,-1,p)-b)%p]
        for (p,t),row,tail in zip(PLACES,ROWS,TAILS,strict=True):
            b,g=place(p,t)
            assert pack([character(x,p) for x in g])==row
            assert pack([character(evaluate([u],t,p)-b,p) for u in CONTROLS])==tail
        # The extension by sqrt(3 F(beta)) is proper, but splits at
        # the chosen 29-adic place. The two known classes are independent.
        for p,t,df0,F0 in [(19,5,3,1),(29,12,20,26)]:
            b,_=place(p,t)
            F=(129*b*b+48*b+48)%p
            assert evaluate(df,t,p)==df0 and b==16 and F==F0
            assert character(3*F,p)==int(p==19)
            assert character(3,p)==character(-39,p)==1
        p,t=283,264
        b,g=place(p,t)
        assert evaluate(df,t,p)==24 and b==254
        assert prod(x for j,x in enumerate(g) if 849>>j&1)%p==259
        assert [evaluate(q['d'],t,p) for q in read('konavle_full2_field')['solutions']]==VALUES
        assert [evaluate(q,t,p) for q in item('known_point_lifts')['points'][0]['point']]==[249,170]
        solve=item('all6_full2_solve')
        basis=[pack(v) for v in solve['basis']]
        matrix=solve['constraint_matrix']
        assert all(len(v)==29 for v in matrix+solve['basis'])
        relation=pack(read('konavle_all6_full2_solve')['trivial_correction_relation'])
        constraints=list(map(pack,matrix))
        assert rank(constraints)==21 and rank([relation]+basis)==8 and len(basis)==7
        assert all(dot(x,y)==0 for x in constraints for y in basis+[relation])
        print('Frozen 29-column matrix has rank 21, quotient dimension 7.')
        assert [v&255 for v in basis]==FIRST
        assert relation&255==0
        loc=read('konavle_all6_full2_local')['contexts']
        keys=['2:0','2:1','2:2']
        cols=[pack(sum((loc[k]['global_columns'][j] for k in keys),[])) for j in range(29)]
        assert [combine(v,cols) for v in basis]==LOCAL
        assert combine(relation,cols)==0
        rows=read('konavle_selmer_q_lattice_data')['rows']
        assert [r['key'] for r in rows]==keys
        half,tor,offset=[],[],0
        for r in rows:
            h=r['Q0_half']['signature']
            half.append(pack(h)<<offset)
            tor.extend(pack(d['signature'])<<offset for d in r['torsion_generators'])
            offset+=len(h)
        assert offset==38 and half==HALF and tor==TOR
        ref=read('konavle_selmer_q_refinement')
        assert pack(ref['kernel_known_point_basis_coordinates'])==72
        assert pack(ref['torsion_basis_coordinates'])==73
        assert {pack(v) for v in ref['allowed_basis_coordinates']}.isdisjoint({32,33,104,105})
        assert pack(read('konavle_selmer_q_tangent_admission')['tangent_Kummer_signature'])==148177420288
        assert pack(read('konavle_selmer_q_third_eighth_replay')['eighth_signature'])==53754200064
    print('Pinned ZIP, field residues, local columns and signatures match.')


def separate():
    assert [sum(Fraction(*chart(linear(b)))**2==x for b in BOUNDARY)
            for x in CONTROLS]==[2,2,2,2]
    for p,t in PLACES:
        reductions(p,55440)
        for b in BOUNDARY:
            u=Fraction(*chart(linear(b)))
            assert u*u in CONTROLS
            a,d=chart(linear(b,p),p)
            assert d%p and (u.numerator*d-a*u.denominator)%p==0
    words=[pack([dot(i,r) for r in ROWS]) for i in range(8192)]
    assert len(set(words))==8192
    labels=[words.index(pack([(v>>j)&1 for v in TAILS])) for j in range(4)]
    assert labels==[849,769,561,4096]
    print('13 independent characters, labels at 1,4,1/4,1/25:',labels)


def local():
    tau={combine(i,TOR) for i in range(16)}
    sig=[combine(i,LOCAL) for i in range(128)]
    assert len(tau)==16 and len(set(sig))==64
    assert {i for i in range(128) if sig[i] in tau}=={0,1,72,73}
    assert sig[72]==0 and sig[73]==1048576
    d=pack([character(t,283) for t in VALUES])
    assert d==187
    functional=65602  # 2^1 + 2^6 + 2^16
    assert [dot(v,functional) for v in LOCAL]==[dot(v,d) for v in FIRST]==[0,1,1,0,0,0,0]
    assert [dot(v,functional) for v in TOR+HALF]==[0,0,0,0,1,1,0]
    for pattern in range(8):
        if (pattern^(pattern>>1))&1:
            coset={t^combine(pattern,HALF) for t in tau}
            matches=[i for i in range(128) if sig[i] in coset]
            assert matches==([] if pattern&1 else [34,35,106,107])
            for i in matches:
                w=combine(i,FIRST)
                assert prod(t for j,t in enumerate(VALUES) if w>>j&1)%283 in (50,229)
    # Check the two intersections used by the cited same-sign argument.
    for h in [148177420288,53754200064]:
        span={t^a^b for t in tau for a in (0,combine(7,HALF)) for b in (0,h)}
        assert len(span)==64
        assert {i for i in range(128) if sig[i] in span}=={0,1,32,33,72,73,104,105}
    print('128 words checked. Mixed-sign parity functional uses bits 1, 6, 16.')


def reduction():
    p=283
    reductions(p,77)
    b,d=254,259
    A=-48*(b+2)*d%p
    B=48*(129*b*b+48*b+48)*d*d%p
    c,e=-2*A%p,(A*A-4*B)%p
    assert B*e and (c,e)==(231,70)
    x,y=249,170
    assert 48*d*(1-b)%p==x and (x*(x*x+A*x+B)-y*y)%p==0
    x0=(x+A+B*pow(x,-1,p))%p
    y0=y*(1-B*pow(x,-2,p))%p
    assert (x0,y0)==(25,52)
    def twice(x):
        if x is None:
            return None
        den=(4*x*(x*x+c*x+e))%p
        return (x*x-e)**2*pow(den,-1,p)%p if den else None
    assert twice(x0)==253 and twice(253)==174
    squares={k*k%p for k in range(p)}
    count=good=1  # infinity
    for x in range(p):
        rhs=x*(x*x+c*x+e)%p
        if rhs not in squares:
            continue
        count+=1+int(rhs!=0)
        if twice(twice(x)) in (None,253,174):
            good+=1+int(rhs!=0)
            assert (x or e) in squares
    assert (count,good)==(288,40)
    assert 50 not in squares and 229 not in squares
    # Independent affine addition, including the point at infinity.
    def add(S,T):
        if S is None:
            return T
        if T is None:
            return S
        x,y=S
        u,v=T
        if u==x and (v+y)%p==0:
            return None
        slope=((3*x*x+2*c*x+e)*pow(2*y,-1,p)
               if u==x else (v-y)*pow(u-x,-1,p))%p
        X=(slope*slope-c-x-u)%p
        return X,(slope*(x-X)-y)%p

    def double(P):
        return add(P,P)

    def negate(P):
        return (P[0],-P[1]%p) if P else None

    P=double((x0,y0))
    targets={None,P,negate(P),double(P),negate(double(P))}
    curve=[(x,y) for x,y in product(range(p),repeat=2)
           if (x*(x*x+c*x+e)-y*y)%p==0]+[None]
    allowed=[D for D in curve if double(double(D)) in targets]
    assert len(curve)==count and len(allowed)==good
    assert all(not D or character(D[0] or e,p)==0 for D in allowed)
    print('E-prime over F_283: 288 points, 40 candidates, all first characters trivial.')


if __name__=='__main__':
    if not __debug__ or len(sys.argv)>2:
        sys.exit('Use python3 families/mask849.py [revision-14.zip] with assertions.')
    if len(sys.argv)==2:
        import_data(Path(sys.argv[1]))
    separate()
    local()
    reduction()
