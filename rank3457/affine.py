"""Reconstruct local affine Kummer conditions on the marked 2-covering.
Run in Sage's Python with the genus2 certificate checker on the import path.
Use the preprint's basis and function conventions (geometric divisor labels).
"""
from pathlib import Path
from sage.all import QQ, ZZ, GF, vector, matrix, prod, block_diagonal_matrix
from collections import defaultdict
import json,itertools,sys
import replay as rp
import macaulay

F2=GF(2)
def square_vectors(crt,W):
    loc=defaultdict(list)
    for it in crt['selmer']['local_witnesses']:
        p=ZZ(it['place'])
        w=QQ(it['w'])
        delta=[w-r if w!=r else prod(w-z for z in W if z!=r)for r in W[:4]]
        assert prod(w-r for r in W)==0 or not any(rp.bits(prod(w-r for r in W),p))
        loc[p].append(sum((rp.bits(v,p) for v in delta),[]))
    return loc

def values_at(dat,geo):
    crt,c,b,roots,W,f6=dat
    F,N,V,_=geo
    # The preceding checker independently certifies that these precise
    # approximations determine the square classes of all eight signed values.
    out={}
    for row in b['local_rows']:
        p=ZZ(row['p']); q=vector(QQ,row['coordinates']); i=row['odd_pivot']
        y=vector(QQ,[N[j,i](*q) for j in range(6)])/QQ(row['odd_root_approximation'])
        hs=[]
        for j in range(4):
            E,w,_,_,_=V[j,0]
            h=E(*q)+w*y
            assert h
            hs += rp.bits(h,p)
        out[p]=hs
    # There is no need to evaluate at the real place. Since the split
    # branch points supply the entire real descent image, the finite
    # conditions force real solubility by reciprocity against rational
    # two-torsion (equivalently, test the real signs here as a cross-check).
    return out

def solve(path,save=None):
    dat=rp.setup(path)
    crt,c,b,roots,W,f6=dat
    rp.independently_bound(*dat)
    geo=rp.curves(*dat)
    print("Macaulay",macaulay.check(path))
    sign,gap=rp.independent_local(dat,geo)
    local=values_at(dat,geo)
    loc=square_vectors(crt,W)
    S=sorted(local)
    assert set(S)==set(b['support'])
    D=[ZZ(-1)]+S
    n=4*len(D)
    left=[];right=[]
    for p in S:
        A=matrix(F2,loc[p] if p in loc else [[int(j==2*i+1)for j in range(8)]for i in range(4)])
        assert A.rank()==(6 if p==2 else 4)
        V=matrix(F2,[rp.bits(d,p) for d in D]).transpose()
        L=block_diagonal_matrix([V]*4)
        H=A.right_kernel().basis_matrix()
        left.extend((H*L).rows())
        right.extend(H*vector(F2,local[p]))
    L=matrix(F2,left)
    r=vector(F2,right)
    print('finite',len(S),'variables',n,'equations',L.nrows(),'rank',L.rank(),'augmented',L.augment(r.column()).rank(),flush=True)
    if L.rank()!=L.augment(r.column()).rank():
        assert sign==-1
        print('inconsistent system, expected in control case')
        return
    assert sign==1 and n-L.rank()==7
    z=L.solve_right(r)
    basis=crt['selmer']['basis']
    def binary(x):
        assert rp.support(x,S)
        return [int(x<0)]+[int(x.valuation(p))%2 for p in S]
    B=matrix(F2,[sum((binary(QQ(q))for q in row['coords'][:4]),[])for row in basis])
    assert B.rank()==7 and (L*B.transpose()).is_zero()
    def unpack(v):
        return [int(prod(d**int(e)for d,e in zip(D,v[i*len(D):(i+1)*len(D)])))for i in range(4)]
    # Translate within the affine space for a short signed representative.
    def score(y):
        return sum(abs(q).bit_length() for q in y)
    pool=[unpack(z+v*B) for v in (F2**7)]
    assert len(set(map(tuple,pool)))==128
    h=min(pool,key=lambda item:(score(item),item))
    assert L*vector(F2,sum((binary(QQ(q))for q in h),[]))==r
    I=matrix(F2,loc[0])
    assert I.rank()==2
    assert matrix(F2,[[int(QQ(z)<0)for z in key['coords'][:4]]for key in basis[:4]]).row_space()==I.row_space()
    for real in b['real_rows']:
        for sh in real['hyperplanes'][0]['sheets']:
            assert vector(F2,[int(d*e<0)for d,e in zip(h,sh['function_signs'])]) in I.row_space()
    print('chosen vector',h,flush=True)
    print('bits',score(h),'distinct square-class tuples',len(set(map(tuple,pool))))
    if save:
        data=dict(file=path.name,basis=basis[5]['coords'],support=list(map(int,S)),columns=n,equations=L.nrows(),matrix_rank=int(L.rank()),margin=int(gap),representative=h,local={str(p):list(map(int,local[p]))for p in S})
        # Turn Sage integers into JSON integers.
        data['equations']=int(data['equations'])
        Path(save).write_text(json.dumps(data,sort_keys=True,indent=2)+'\n')
    return h
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    solve(Path(sys.argv[1]),*sys.argv[2:])
