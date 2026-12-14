"""Verify the obstruction on the anchored integer grid, using only Python."""
from collections import defaultdict
from math import comb, gcd, isqrt
from pathlib import Path
from descent import certified

HERE = Path(__file__).resolve().parent
LIMIT = 80
SIZE = 7


def read_pairs():
    lines = (HERE/'pairs.csv').read_text(encoding='ascii').splitlines()
    assert lines[0] == 'a,b'
    rows = [tuple(map(int,line.split(','))) for line in lines[1:]]
    assert rows == sorted(set(rows)) and (4,9) in rows
    for a,b in rows:
        assert a*b and a<b
        d = gcd(a,b)
        assert not any(d%(j*j)==0 for j in range(2,isqrt(d)+1))
    return rows


def incompatible(rows,limit):
    graph = defaultdict(set)
    for a,b in rows:
        for i in range(1,isqrt(limit**2//max(abs(a),abs(b)))+1):
            u,v = a*i*i,b*i*i
            graph[u].add(v)
            graph[v].add(u)
    return dict(graph)


def search(graph,limit=LIMIT,size=SIZE):
    """Count all ordered grid subsets, without omitting multiples or ties."""
    eliminated = [0]*(size+1)
    survivors = []
    def visit(prefix,old,tail):
        need = size-len(prefix)
        if not need:
            survivors.append(prefix)
            return
        for i in range(len(tail)+1-need):
            x = tail[i]
            new = set(old)
            for y in prefix:
                u = x*y
                if u in graph and not graph[u].isdisjoint(new):
                    eliminated[len(prefix)+1] += comb(len(tail)-i-1,need-1)
                    break
                new.add(u)
            else:
                visit((*prefix,x),new,tail[i+1:])
    # All positive sets. Otherwise fix the least element -m. The greatest
    # allowed entry is limit-m. Each case then has limit-1 further choices.
    visit((),set(),list(range(1,limit+1)))
    for m in range(1,limit+1):
        more = [i for i in range(1-m,limit-m+1) if i]
        more.sort(key=lambda i:(abs(i),i))
        visit((-m,),set(),more)
    total = comb(limit,size)+limit*comb(limit-1,size-1)
    assert sum(eliminated)+len(survivors) == total
    return eliminated,survivors


if __name__ == '__main__':
    rows = read_pairs()
    for a,b in rows:
        assert certified(a,b), (a,b)
    print('Split 2-descent and torsion checks:',len(rows),flush=True)
    graph = incompatible(rows,LIMIT)
    print('Forbidden unordered pairs after square scaling:',sum(map(len,graph.values()))//2,flush=True)
    rejected,live = search(graph)
    print('Eliminated by prefix length:',rejected)
    print('Signed index sets:',sum(rejected)+len(live),'survivors:',len(live))
    assert len(rows)==22338 and sum(map(len,graph.values()))==2*107190
    assert sum(rejected)==25413731200 and not live
