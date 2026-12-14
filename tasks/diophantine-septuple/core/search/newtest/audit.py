"""Standard-library audit of marked input selection, result totals and reported hits.

The program verifies every recorded candidate. It does not reconstruct the
entire list of graph vertices. Run the search scripts to recompute the graphs.
"""
import json
from calibration import *

CENSUS='d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496'

def canonical(v):
    u=tuple(sorted(v))
    return min(u,tuple(-x for x in reversed(u)))

def failures(v):
    assert len(v)==len(set(v)) and 0 not in v
    return [[i,j] for i,j in combinations(range(len(v)),2) if not sq(1+v[i]*v[j])]

def inputs(folder):
    assert hashlib.sha256((folder/'bank.csv').read_bytes()).hexdigest()==DIGEST
    assert hashlib.sha256((folder/'census.csv').read_bytes()).hexdigest()==CENSUS
    bank={}; census={}; old=set(); excluded=set(); known=set()
    with (folder/'bank.csv').open() as f:
        for record in csv.DictReader(f):
            v=tuple(map(Q,record['entries_sorted'].split()))
            pair,=failures(v)
            bank[record['id']]=v
            for i in pair:known.add(canonical(v[:i]+v[i+1:]))
            excluded.update(canonical(t) for t in combinations(v,3))
    with (folder/'census.csv').open() as f:
        for record in csv.DictReader(f):
            v=tuple(map(Q,record['entries'].split()))
            assert len(v)==6 and not failures(v)
            census[record['id']]=v
            known.add(canonical(v))
            old.add(canonical(sorted(v,key=height)[:3]))
    assert len(bank)==92 and len(census)==4388
    return bank,census,excluded,old,known

def select(census,excluded,old):
    best={}; counts=Counter()
    for name,v in census.items():
        # Directly enumerate every regular 4- and 5-subset in the sextuple.
        sets=[]
        for n in (4,5):
            sets.append([frozenset(t) for t in combinations(v,n) if regular(t)])
        for ix in combinations(range(6),3):
            T=tuple(v[j] for j in ix)
            counts['all']+=1
            r4,r5=(sum(A.issuperset(T) for A in s) for s in sets)
            if r4 or r5>1:continue
            counts['eligible']+=1
            key=canonical(T)
            if key in excluded:continue
            counts['nonbank']+=1
            if key in old:continue
            counts['unused']+=1
            h=max(map(height,T))
            if h<100:continue
            counts['large']+=1
            label=(len(sets[1]),r5,h,name,''.join(str(i+1) for i in ix))
            best[key]=min(best.get(key,label),label)
    counts['distinct']=len(best)
    print('selection',dict(counts))
    return sorted(best.values())

def audit_hits(census,known,prefix):
    seen=set()
    data=Counter()
    with open(prefix+'-hits.jsonl') as f:
        for line in f:
            name,indices,kind,n,plain,*other=json.loads(line)
            v=tuple(map(Q,plain))
            key=(name,indices,v)
            assert key not in seen and canonical(v)==v
            seen.add(key)
            T=tuple(census[name][int(i)-1] for i in indices)
            if not set(T)<=set(v):T=tuple(-t for t in T)
            assert set(T)<=set(v)
            z=tuple(x for x in v if x not in T)
            assert score(T,z)==(0,n)
            ff=failures(v)
            if kind=='other_triangle':
                assert not ff and len(v)==6 and canonical(census[name])!=v
                data[name,indices,'triangles']+=1
                data[name,indices,'eligible']+=int(n<=1)
                data[name,indices,'strict']+=int(n==0)
                data[name,indices,'outside']+=int(v not in known)
            else:
                assert len(v)==7 and [ff]==other
                assert (kind,len(ff)) in [('near',1),('septuple',0)]
                data[name,indices,kind]+=1
    return data

def audit_all(census,known,selection,prefix):
    totals=Counter(); S=Counter(); by_source=Counter()
    hits=audit_hits(census,known,prefix)
    with open(prefix+'-search.csv') as f:
        records=csv.DictReader(f)
        for nr,loc,ht,name,indices in selection:
            row=next(records)
            assert (name,indices)==(row.pop('id'),row.pop('indices'))
            R={k:int(v) for k,v in row.items()}
            assert (nr,loc)==(R.pop('all_r5'),R.pop('seed_r5'))
            N=R['vertices']
            assert N>=3 and R['pairs']==N*(N-1)//2 and 3<=R['edges']<=R['pairs']
            for field in ('triangles','eligible','strict','outside','near','septuple'):
                expected=hits.pop((name,indices,field),0)+int(field in ['triangles','eligible'] or field=='strict' and loc==0)
                assert R[field]==expected,(name,indices,field,R[field],expected)
            totals.update(R)
            by_source[nr,loc]+=1
            S[name]+=1
        assert next(records,None) is None and not hits
    print('census selection by (global, local) R5',dict(by_source))
    print('graphs',sum(S.values()),'source rows',len(S),'totals',dict(totals))

def audit_tight(bank):
    expected={}
    with open('marked.csv') as f:
        for rec in csv.DictReader(f):
            if int(rec['regular_quartets']) or int(rec['regular_quintuples'])>1:continue
            y=int(rec['best_chart_height']),rec['chart_order']
            name=rec['id']
            expected[name]=min(y,expected.get(name,y))
    assert len(expected)==92
    results=Counter()
    with open('tight-hits.jsonl') as f:
        for line in f:
            name,indices,n,plain,ff=json.loads(line)
            u=tuple(map(Q,plain))
            assert ff==failures(u) and len(u)==7
            assert u==canonical(bank[name]) and n<=1
            results[name]+=1
    assert results==Counter(bank.keys())
    H=Counter()
    with open('tight-search.csv') as f:
        for row in csv.DictReader(f):
            name=row.pop('id');order=row.pop('order')
            v=bank[name]
            T=tuple(v[int(i)-1] for i in order)
            z=tuple(x for x in v if x not in T)
            assert expected.pop(name)==(int(row['required']),order)
            assert score(T,z)==(0,int(row['r5']))
            assert int(row['raw'])>=4 and int(row['vertices'])>=4
            assert int(row['near'])==1 and int(row['septuple'])==0
            H.update({k:int(row[k]) for k in ('raw','vertices','edges','triangles','near','septuple')})
            H['strict']+=int(row['r5']=='0')
    assert not expected
    print('admissible bank graphs',dict(H))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    bank,census,exclude,old,known=inputs(Path(sys.argv[1]))
    selection=select(census,exclude,old)
    audit_all(census,known,selection,'all')
    audit_tight(bank)
