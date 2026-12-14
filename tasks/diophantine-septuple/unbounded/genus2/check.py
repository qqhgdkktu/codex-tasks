"""Independent arithmetic verification. Run with SageMath's Python in genus2/."""
import csv,json
from pathlib import Path
from fractions import Fraction as Q
import jet, macaulay, replay
from sage.all import QQ,prod

if not __debug__: raise RuntimeError("Enable assertions.")

def model_5(file):
    d=json.loads(file.read_text())
    c=d['curve']
    T=list(map(QQ,c['sextuple']))
    W=list(map(QQ,c['quintic_roots']))
    e=list(map(QQ,c['roots_e']))
    A,B=map(QQ,(c['quintic_scale'],c['quintic_offset']))
    assert len(set(W))==5 and A and len(e)==6
    assert all(x*r==-1 for x,r in zip(T,e))
    assert all(B+A/(r-e[-1])==w for r,w in zip(e,W))
    assert B not in W and (prod(B-w for w in W)/prod(T)).is_square()
    return d,c,None,e,W,None

def check_rank(path,values,m):
    name=path.name
    args=replay.setup(path) if m==7 else model_5(path)
    d=args[0]
    assert len(d['selmer']['basis'])==m
    assert tuple(map(Q,d['curve']['sextuple']))==values
    replay.independently_bound(*args)
    if m==5: return 1, 'n/a'
    model=replay.curves(*args)
    print("Macaulay",name,*macaulay.check(path))
    sign,gap=replay.independent_local(args,model)
    print('GEOMETRY-PASS',name,'gap',gap)
    assert gap>=32
    return (3 if sign==1 else 1),str(sign)

def main():
    rows=list(csv.DictReader(open('manifest.csv')))
    witnesses=json.loads(Path('jets.json').read_text())
    assert len(rows)==len(witnesses)==66
    data={w['id']:w for w in witnesses}
    assert sorted(data)==sorted(row['id'] for row in rows)
    S=Path('certificates')
    seen=set()
    counts={5:0,7:0}
    for r in rows:
        i=r['id']
        print('Checking',i,flush=True)
        w=data[i]
        p,n,c,e=(int(r[j]) for j in ('p','n','c','e'))
        assert [p,n,c,e]==[w[j] for j in ('p','n','c','e')]
        A=tuple(map(Q,w['T']))
        key=min(tuple(sorted(A)),tuple(sorted(-t for t in A)))
        assert key not in seen
        seen.add(key)
        assert jet.check_jet(A,p,n,w['A'],w['B'])==(c,e) and e%p
        assert sorted(r['sequence'])==list('123456')
        seq=tuple(A[int(j)-1] for j in r['sequence'])
        m=int(r['selmer_dimension'])
        assert m in (5,7)
        bound,sign=check_rank(S/r['certificate'],seq,m)
        assert sign==r['pairing_sign']
        if i=='S3457':
            assert bound==3 and r['result']=='open'
            assert (p,n,c,e)==(37,52,26,11)
            assert A==tuple(map(Q,next(csv.reader(open('../S3457.csv')))[1].split()))
            assert check_rank(S/'reverse_cert.json',A[::-1],7)==(3,'1')
        else:
            assert bound==1 and r['result']=='excluded'
            counts[m]+=1
        print('ROW',i,p,n,c,e,sign,r['result'],flush=True)
    assert counts=={5:9,7:56} and 'S3457' in data
    print('Verified 65 exclusions (9 + 56). S3457 remains open.')

if __name__=='__main__':main()
