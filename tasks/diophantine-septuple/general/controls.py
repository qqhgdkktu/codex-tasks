"""Control examples, local graph edge cases, and a second finite search."""
from data import *
from factors import core,values,b
from antipodal import slopes
from lattice_check import a,r,s,F,B,D
from graph import graph
from collisions import generate,match,rotate
from verify import certify
from itertools import combinations as pairs,combinations_with_replacement as repeats
from contextlib import redirect_stdout
import io

def more():
    raw=slopes(D,30_000_000)
    require(len(raw)==217024,'unexpected count')
    def find(fac):
        res=set()
        for f in fac:
            for t in raw:
                m=t*f
                for g in fac:
                    if f==g:continue
                    y=m/g
                    n=D*(y.numerator**2+y.denominator**2)
                    if isqrt(n)**2!=n:break
                else:res.add(m)
        return res
    v5=find(F[:4])
    v6=find(F)
    require({t/(r*s) for t in v5}=={B,1/a} and v6=={a},'slope search')
    print(len(raw),'slopes, m for first five',sorted(map(str,v5)), 'm for six',list(map(str,v6)))

def checks(folder):
    xs,near=load()
    require(canonical(values) not in xs,'present in the bank')
    require(not set(map(abs,values))&{abs(t) for row in xs for t in row},'shared entry')
    require(not edges(values),'six')
    c=core[-1]
    require(all(root(1+x*x) is None for x in core),'strong')
    k=root(1+b*c)
    require(-1/c<core[1] and root(k) is None and 1+c*((k-1)/c)==k,'fixed points')
    for ts in [list(values)+[Q(0)],list(values)+[b],list(fixture('gibbs')),list(values)]:
        try:
            with redirect_stdout(io.StringIO()):certify(list(map(str,ts)))
        except ValueError:pass
        else:raise RuntimeError('invalid witness accepted')
    for z in ['1','-3/4','17/13','5/12']:
        graph(Q(z),24,brute=True)
        graph(Q(z),25,7,brute=True)
    # Check the old-centre and new-centre collision generator directly on
    # small signed rational trial extensions. New poles are separate cases.
    for ts in [local()[0],fixture('antipodal-six'),values]:
        c0,b0,z0,inc=generate(ts)
        test={Q(i,j) for i in range(-20,21) for j in range(1,16)}|c0|b0|z0
        for u in test-set(ts)-{0}:
            require(sum(match(u,x) for x in ts)==6-len(edges(ts+(u,))),'edge oracle')
            if -1/u in ts:require(u in z0,'missing pole')
            for z in ts+(u,):
                if -1/z in ts+(u,):continue
                v=[rotate(z,y) for y in (Q(0),)+ts+(u,) if y!=z]
                if len({x*y for x,y in repeats(v,2)})!=28:
                    require(inc or u in c0|b0|z0,'missing collision')
    for i,ts in enumerate(local()):
        for z in ts:
            v=[rotate(z,y) for y in (Q(0),)+ts if y!=z]
            require(len({x*y for x,y in pairs(v,2)}-{1})==15,'old shape')
    gs=json.loads((folder/'graphs.json').read_text())
    require(set(gs[2]['near'][0])==set('-91/180 3895/4032 512/315 -2135/3844 -1053/2240 9855/5488 68425/46656'.split()),'third control')
    for y in fixture('gibbs')[:5]:
        v=[rotate(y,t) for t in (Q(0),)+fixture('gibbs') if t!=y]
        require(len({s*t for s,t in pairs(v,2)}-{1})==21,'Gibbs shape')
    print('verified 432 marked sextuples, five Gibbs centres, and three graph controls')
    for name in ['cal','compare']:
        bank=json.loads((folder/(name+'.json')).read_text())
        for case in ([{'rows':bank,'mode':'cal','height':'variable'}] if name=='cal' else bank['trials']):
            rows=case['rows']
            six={canonical(tuple(map(Q,t)))for row in rows for t in row['six']}
            sev={canonical(tuple(map(Q,t)))for row in rows for t in row['seven']}
            alm={canonical(tuple(map(Q,t)))for row in rows for t in row['near']}
            print(case['mode'],case['height'],'graphs',len(rows),'possible pairs',sum(row['vertices']*(row['vertices']-1)//2 for row in rows),
                  'K4',sum(row['K4'] for row in rows),'distinct six',len(six),'unlisted',len(six-xs.keys()),
                  'almost',len(alm),'seven',len(sev))
            require(not sev,'septuple detected')

if __name__=='__main__':
    checks(Path(sys.argv[1]))
    more()
