"""Local and linear-algebra audit. Requires SageMath; standalone except geometry.py."""
from geometry import *
from sage.all import hilbert_symbol,gcd,lcm,ZZ,GF,kronecker_symbol,block_diagonal_matrix
from functools import reduce
from operator import mul
from collections import defaultdict

def primes(a):
 assert a
 return set(ZZ(abs(a)).prime_divisors(proof=True))

def support(q,S):
 m=abs(ZZ(q.numerator())*q.denominator())
 assert m
 for p in S:
    if m%p==0:m=m.prime_to_m_part(p)
 return m==1

def bits(q,p):
 assert q
 if not p:return [int(q<0)]
 a=q.valuation(p)
 z=q/(p**a)
 t=z.numerator()*z.denominator()
 if p==2:return [a%2,int(t%8 in [3,7]),int(t%8 in [3,5])]
 return [a%2,int(kronecker_symbol(t,p)<0)]

def independently_bound(crt,c,b,roots,W,f6):
 # Reconstruct the entire S-unit system using annihilators of local images
 # rather than reducing columns against the stored bases.
 S=list(map(ZZ,crt['selmer']['support']))
 assert len(S)==len(set(S))and 2 in S and all(p.is_prime(proof=True)for p in S)
 assert all(u.denominator()==1 for u in W)
 assert all(support(r-s,S)for r,s in itertools.combinations(W,2))
 B=crt['selmer']['basis']
 D=[-1]+S;n=4*len(D)
 GF2=GF(2)
 rows=[];locs=defaultdict(list)
 for r in crt['selmer']['local_witnesses']:
    p=ZZ(r['place']);z=QQ(r['w'])
    assert p==0 or p in S
    val=prod(z-y for y in W)
    if r['kind']=='torsion':assert z in W
    assert val==0 or not any(bits(val,p))
    delta=[z-w if z!=w else prod(z-y for y in W if y!=z)for w in W[:4]]
    locs[p].append(sum([bits(s,p)for s in delta],[]))
 for p in [ZZ(0)]+S:
    A=matrix(GF2,locs[p])
    assert A.rank()=={0:2,2:6}.get(p,4)
    T=matrix(GF2,[bits(QQ(q),p)for q in D]).transpose()
    obstruction=A.right_kernel().basis_matrix()*block_diagonal_matrix([T]*4)
    rows.extend(obstruction.rows())
 Z=matrix(GF2,rows)
 assert n-Z.rank()==len(B)
 def encode(q):
    assert support(q,S)
    return [int(q<0)]+[q.valuation(p)%2 for p in S]
 base=[]
 for item in B:
    coords=list(map(QQ,item['coords']))
    assert len(coords)==5 and prod(coords).is_square()
    base.append(sum([encode(q) for q in coords[:4]],[]))
    for j,ch in enumerate(item['characters']):
        assert (prod(coords[:4])/coords[j]/QQ(ch)).is_square()
 C=matrix(GF2,base)
 assert C.rank()==len(B) and (Z*C.transpose()).is_zero()
 # Independent good-prime torsion certificate by counting the two finite fields.
 orders=[]
 for p in prime_range(3,200):
    if p in S:continue
    nums=[]
    for d in [1,2]:
        A=GF(p**d,'a')
        ws=list(map(A,W))
        val=[prod(t-w for w in ws)for t in A]
        nums.append(1+sum(1 if not y else 2 if y.is_square()else 0 for y in val))
    nj=(nums[0]**2+nums[1])//2-p
    orders.append((p,nj))
    if any(gcd(m,nj)==16 and m%p and nj%q for q,m in orders):break
 else:raise ArithmeticError("torsion bound")
 print('Selmer dimension',len(B),'independent classes, torsion order 16',orders,flush=True)

def right(crt, five=False):
 basis=crt['selmer']['basis']
 for m in range(16):
    z=[basis[i]for i in range(4)if m>>i&1]+[basis[5 if five else 6]]
    ch=[prod(QQ(w['characters'][j])for w in z)for j in range(4)]
    if min(ch)>0:return m,ch
 raise ArithmeticError("no archimedean adjustment")

def independent_local(dat,model,five=False):
 crt,c,b,roots,W,f6=dat
 F,N,V,aux=model
 S=list(map(ZZ,b['support']))
 assert sorted(set(S))==S and 2 in S and all(p.is_prime(proof=True)for p in S)
 assert set(map(ZZ,crt['selmer']['support']))<=set(S)
 assert all(support(x,S)for x in [f6,QQ(b['epsilon_model']['lambda']),QQ(b['kummer_fk_scale'])])
 assert all(support(r-s,S)for r,s in itertools.combinations(roots,2))
 assert all(support(r.denominator(),S)for r in roots)
 assert all(y.denominator()==1 for y in F.coefficients())and gcd([ZZ(y)for y in F.coefficients()])==1
 denN=lcm([p.denominator()for p in N.list()])
 assert support(denN,S)
 for f,v,k,q,a in V.values():
    assert support(k,S) and support(a.denominator(),S)
    assert q.denominator()==1 and gcd(list(map(ZZ,q.coefficients())))==1
    assert support(f.denominator(),S) and support(v.denominator(),S)
 assert sorted(ZZ(row['p'])for row in b['local_rows'])==S
 mask,chars=right(crt,five)
 assert all(support(q,S)for q in chars)
 total=[1]*4
 minmargin=10**9
 negs=[]
 for row in b['local_rows']:
    p=ZZ(row['p']); v2=ZZ(2).valuation(p)
    z=[QQ(t)for t in row['coordinates']]
    j=row['hensel_variable']
    assert z[row['fixed_affine_coordinate']]==1 and j!=row['fixed_affine_coordinate']
    assert all(t.valuation(p)>=0 for t in z)
    d=F.derivative(R.gen(j))(*z).valuation(p);e=F(*z).valuation(p)
    assert e>2*d
    radius=e-d
    assert radius>=int(row['coordinate_error_valuation'])
    i=row['odd_pivot']; rt=QQ(row['odd_root_approximation']);vr=rt.valuation(p)
    n=vector(QQ,[N[a,i](*z)for a in range(6)])
    # Absolute precision of s^2=1+u after dividing the pivot by rt^2.
    precN=radius-ZZ(denN).valuation(p)
    loss=min(precN,(n[i]-rt**2).valuation(p))-2*vr
    assert loss>2*v2
    # y=(n+O(p^precN))/rt * (1+O(p^(loss-v2)))
    yy=n/rt
    dy=[min(precN-vr,y.valuation(p)+loss-v2)for y in yy]
    for h in range(4):
        val=[1,1]
        for k,ch in enumerate(chars):
            f,v,_,_,_=V[k,h]
            U=f(*z);w=v*yy
            err=min([radius-ZZ(f.denominator()).valuation(p)]+[c.valuation(p)+a for c,a in zip(v,dy) if c])
            for sh,m in enumerate([U+w,U-w]):
                gap=err-m.valuation(p)-2*v2
                assert gap>0,(p,h,k,sh,err)
                minmargin=min(minmargin,gap)
                val[sh]*=hilbert_symbol(m,ch,p)
        assert val[0]==val[1]
        total[h]*=val[0]
        if h==0 and val[0]<0:negs.append(int(p))
 assert len(set(total))==1 and total[0]==crt['pairing']['matrix'][0 if five else 1][1 if five else 2]
 print("positive-character mask",mask,"finite global",total,"min margin",minmargin,"negative at h=0",negs,flush=True)
 return int(total[0]),int(minmargin)
if __name__=="__main__":
 for name in sys.argv[1:]:
    print(name,flush=True)
    dat=setup(name)
    model=curves(*dat)
    independently_bound(*dat)
    independent_local(dat,model)
