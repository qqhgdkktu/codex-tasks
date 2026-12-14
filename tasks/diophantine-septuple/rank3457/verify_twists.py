"""Independent bounds from local points on monic quintics. Run in Sage's Python.
The 26 lower bounds use the norm and Kummer identities in divisors.py.
No call to the Selmer generator is made here.
"""
from pathlib import Path
import json,itertools,csv,sys
from collections import Counter
from sage.all import ZZ,QQ,GF,vector,matrix,block_diagonal_matrix,prod,hilbert_symbol
from replay import bits,support

if not __debug__: raise SystemExit('Enable assertions')
here=Path(__file__).resolve().parent
crt=json.loads((here.parent/'unbounded/genus2/certificates/fast_cert.json').read_text())
examples=json.loads((here/'divisors/examples.json').read_text())
cert=json.loads((here/'certificates/twist-data.json').read_text())
T=list(map(QQ,crt['curve']['sextuple']))
roots=[-1/a for a in T]
R=[1/(a-roots[-1])for a in roots[:-1]]
B=[list(map(QQ,s['coords'][:4]))for s in crt['selmer']['basis']]
F=GF(2)
def upper(z,d,k):
    W=list(map(QQ,z['W']))
    assert len(set(W))==5 and all(a.denominator()==1 for a in W)
    scale=(W[0]-W[1])/(R[0]-R[1])
    offset=W[0]-scale*R[0]
    assert all(offset+scale*r==a for r,a in zip(R,W))
    assert (scale**5/(d*prod(T)*prod(roots[-1]-r for r in roots[:5]))).is_square()
    sites=[ZZ(p) for p,_ in z['w']]
    assert sorted(set(sites))==sites and sites[:2]==[0,2]
    S=sites[1:]
    assert all(p.is_prime(proof=True) for p in S)
    assert all(support(r-s,S) for r,s in itertools.combinations(W,2))
    basis=[ZZ(-1)]+S
    def coords(w):
        return [w-r if w!=r else prod(w-z for z in W if z!=r)for r in W[:4]]
    def vec(row):
        assert all(support(q,S)for q in row)
        return sum(([int(q<0)]+[int(q.valuation(p))%2 for p in S]for q in row),[])
    known=matrix(F,[vec(coords(w))for w in W[:4]]+[vec([prod(B[i][j] for i in range(7) if k>>i&1) for j in range(4)])])
    assert known.rank()==5
    rows=[]
    for p,wits in z['w']:
        p=ZZ(p)
        local=[]
        for w in map(QQ,wits):
            val=prod(w-r for r in W)
            assert not val or not any(bits(val,p))
            local.append(sum((bits(x,p)for x in coords(w)),[]))
        A=matrix(F,local)
        assert A.rank()=={0:2,2:6}.get(p,4)
        trans=matrix(F,[bits(QQ(q),p) for q in basis]).transpose()
        rows.extend((A.right_kernel().basis_matrix()*block_diagonal_matrix([trans]*4)).rows())
    M=matrix(F,rows)
    assert (M*known.transpose()).is_zero()
    dim=4*len(basis)-M.rank()
    assert dim==z['dim'] and dim>=5
    return dim

def norm_test(d,k):
    sites=sorted(set(crt['selmer']['support'])|set(ZZ(d).prime_divisors(proof=True))|{-1})
    A=matrix(F,[[int(hilbert_symbol(d,x,p)==-1)for p in sites for x in row]for row in B])
    assert A.rank()==6 and (vector(F,[(k>>i)&1 for i in range(7)])*A).is_zero()
    return len(sites)
def main():
    pairs=[(k,d) for k,_,ds in examples for d in ds]
    assert len(set(pairs))==len(cert)==26
    assert [(z['k'],z['d'])for z in cert]==pairs
    dims=[]
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['mask','d','selmer_dim','rank_lower','rank_upper','norm_kernel_mask','norm_places'])
    for (k,d),z in zip(pairs,cert):
        dim=upper(z,ZZ(d),k)
        N=norm_test(ZZ(d),k)
        out.writerow([k,d,dim,1,dim-4,k,N])
        sys.stdout.flush()
        dims.append(dim)
    assert Counter(dims)=={5:7,6:11,7:8}
if __name__=='__main__': main()
