"""Calibration and a balanced comparison on a prescribed small population."""
from graph import graph,canonical,root,require,Q,local
from fractions import Fraction
from math import gcd
from pathlib import Path
import sys,json

def key(xs):
    return tuple(map(str,canonical(mapq(xs))))
def mapq(xs):return tuple(map(Q,xs))
def height(q):return max(abs(q.numerator),q.denominator)
def best(t):
    return min((max(height(root(1+b*x)) for x in t if x!=b),abs(b))
               for b in t if -1/b not in t)
def calibration():
    selected={}
    for t in local():
        h,b=best(t)
        selected[b]=max(selected.get(b,0),h)
    require(max(selected.values())==608,'maximum minimum')
    results=[]
    for b,h in sorted(selected.items(),key=lambda x:x[1]):
        results.append(graph(b,h))
        print(b,h,results[-1]['K5'],results[-1]['almost'],flush=True)
    found={key(t) for r in results for t in r['six']}
    require(not {key(t) for t in local()}-found,'missing target')
    return results

def compare():
    # Pilot used only to rank the full population. Treat pilot costs separately.
    # Three fixed arms. Each uses 24 bases per round and the same cap on
    # pair tests per graph up to rounding of the root heights.
    import hashlib
    pop=[Q(i,j) for i in range(1,13) for j in range(1,13) if gcd(i,j)==1]
    pop.sort(key=lambda t:hashlib.sha256(str(t).encode()).digest())
    pilot=[graph(b,75) for b in pop]
    rank=sorted(pilot,key=lambda r:-Q(r['K4'],r['vertices']))
    out={'pilot':pilot,'trials':[]}
    for h in (151,213):
        def count(z,bound):
            nice=[False,True]+[False]*(2*z-1)
            for i in range(2,len(nice)):
                nice[i]=(not bound or any(i%p==0 and nice[i//p] for p in range(2,bound+1)))
            return sum(nice[j] and nice[abs(i-j)] and nice[i+j] and gcd(i,j)==1
                       for i in range(1,z+1) for j in range(1,z+1))
        n=count(h,0)
        lo,hi=h,4*h
        require(count(hi,79)>n,'smooth range')
        while hi>lo+1:
            mid=(hi+lo)//2
            if count(mid,79)<=n:lo=mid
            else:hi=mid
        hs=min([lo,hi],key=lambda t:abs(count(t,79)-n))
        for mode,bs,H,S in [('all',pop[:24],h,0),('smooth',pop[:24],hs,79),('dense',[Q(r['b']) for r in rank[:24]],h,0)]:
            data=[graph(b,H,S) for b in bs]
            item={'mode':mode,'height':H,'rows':data}
            out['trials'].append(item)
            print(mode,H,'graphs',len(data),'K4',sum(r['K4'] for r in data),
                  'K5',sum(r['K5'] for r in data),'almost',sum(r['almost'] for r in data),flush=True)
    return out

if __name__=='__main__':
    data=calibration() if sys.argv[1]=='cal' else compare()
    Path(sys.argv[2]).write_text(json.dumps(data,indent=2)+'\n')
