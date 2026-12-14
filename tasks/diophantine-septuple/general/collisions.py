"""All ratio collisions involving the new entry, including as the centre."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from functools import reduce
from math import gcd,isqrt
from pathlib import Path
import json
import hashlib
from data import load,require,root,canonical,fixture,local,edges

def rotate(b,x):
    return (b-x)/(b*(1+b*x))

def inverse(b,z):
    return b*(1-z)/(1+b*b*z)

def F(b,t):
    return (1+b*b*t)/(1+b*b)

def checklift(a,x,y):
    # Compare against a sign-free inverse of two square conditions.
    s=x+y
    p=x*y
    norm=1+a*s+a*a*p
    v=root(norm)
    if v is None:return False
    for w in {v,-v}:
        z=root(2+a*s+2*w)
        if z:
            r=(z+a*(x-y)/z)/2
            t=z-r
            require(r*r==1+a*x and t*t==1+a*y and r*t==w,'lift')
            return True
    return False

def split(a,x,y):
    s,p=x+y,x*y
    delta=root(s*s-4*p)
    require(delta and {(s+delta)/2,(s-delta)/2}=={x,y},'split')
    require(all(checklift(i,x,y) for i in a),'double edges')
    return root(1+p) is not None

def controls(near):
    cnt=0
    for xs in local()+[fixture('antipodal-six')]:
        for x,y in combinations(xs,2):
            a=tuple(t for t in xs if t!=x and t!=y)
            require(split(a,x,y),'control')
            cnt+=1
    for name,a,x,y in near+[('Gibbs',*gibbs())]:
        require(not split(a,x,y),name)
        for b in a:
            if any(1+b*z==0 for z in a+(x,y)):continue
            u,v=rotate(b,x),rotate(b,y)
            require(inverse(b,u)==x and inverse(b,v)==y and F(b,u*v)==(1+x*y)*F(b,u)*F(b,v),name)
    require(checklift(Q(1),Q(-1),Q(3)),'one zero')
    require(not checklift(Q(1),Q(1),Q(7)),'square product alone')
    require(not checklift(Q(1),Q(-2),Q(-5)),'negative factors')
    require(root(Q(0))==0 and root(Q(-1)) is None,'root domain')
    return cnt

def gibbs():
    t=fixture('gibbs')
    return t[:-2],t[-2],t[-1]

def known_anchor(b,others):
    """Known centre, unknown in a product. Equal factors allowed."""
    if any(1+b*x==0 for x in others):return set(),False
    v=[Q(1)]+[rotate(b,u) for u in others]
    products={x*y for x,y in combinations_with_replacement(v,2)}
    collides=len(products)<len(v)*(len(v)+1)//2
    z={h/t for t in v for h in products}
    for h in products:
        r=root(h)
        if r:z.update((r,-r))
    z.difference_update(v)
    z.discard(-1/(b*b))
    return {inverse(b,t) for t in z if t},collides

def new_anchor(xs):
    """Unknown centre t. The quadratic denominator 1+t² has no real roots."""
    r=set()
    pairs=[(x+y,x*y) for x,y in combinations_with_replacement((Q(0),)+xs,2)]
    for (s,p),(u,q) in combinations(pairs,2):
        A=q-p
        B=(1+p)*u-(1+q)*s
        if not A:
            require(B,'identically equal products')
            continue
        v=root(B*B+4*A*A)
        if v:
            r.add((v-B)/(2*A))
            r.add((-v-B)/(2*A))
    return r

def generate(xs):
    c=set()
    inc=False
    for b in xs:
        t,collision=known_anchor(b,[u for u in xs if u!=b])
        c.update(t)
        inc|=collision
    # Subtract old values even when the centre is new.
    n=new_anchor(xs)
    z={-1/x for x in xs}
    for t in (c,n,z):
        t.difference_update(xs)
        t.discard(0)
    return c,n,z,inc

def match(u,v):
    # For q=n/d, q is a nonnegative rational square iff n*d is
    # an integer square. This criterion does not require lowest terms.
    d=u.denominator*v.denominator
    z=(u.numerator*v.numerator+d)*d
    return z>=0 and isqrt(z)**2==z

def run():
    corpus,near=load()
    result={'sextuples':len(corpus),'controls_4plus2':controls(near),'known_5plus2':len(near)}
    held={}
    for i,base,x,y in near:
        for keep,miss in [(x,y),(y,x)]:
            s=base+(keep,)
            t=canonical(s)
            held.setdefault(t,[]).append((i,miss if t==tuple(sorted(s)) else -miss))
    n=Counter()
    counts=Counter()
    hits=set()
    digest=hashlib.sha256()
    coverage=Counter()
    for seq,(xs,ids) in enumerate(corpus.items()):
        c,b,z,inc=generate(xs)
        n['bases_with_old_collision']+=inc
        n['bases_with_zero']+=any(u*v==-1 for u,v in combinations(xs,2))
        n['old_center']+=len(c)
        n['new_center']+=len(b)
        n['new_zero']+=len(z)
        candidates=c|b|z
        for i,k in held.get(xs,[]):
            coverage['targets']+=1
            if k in c:coverage['old_center']+=1
            if k in b:coverage['new_center']+=1
            if k in z:coverage['new_zero']+=1
            if k in candidates:coverage['union']+=1
        for u in sorted(candidates):
            k=sum(match(u,v) for v in xs)
            counts[k]+=1
            if k>=5:
                out=canonical(xs+(u,))
                require(len(edges(out))==6-k,'second square check')
                hits.add(out)
                if k==6:print('FOUND',list(map(str,out)),flush=True)
        digest.update((str(seq)+':'+','.join(map(str,sorted(candidates)))+'\n').encode())
        if seq%500==0:print(seq,sum(counts.values()),dict(counts),flush=True)
    old={canonical(a+(x,y)) for _,a,x,y in near}
    result.update({'events':dict(n),'new_edges':dict(counts),'total_tests':sum(counts.values()),
        'unique_at_least_twenty':len(hits),'in_bank':len(old&hits),
        'outside_bank':[list(map(str,y)) for y in sorted(hits-old)],'recovered':dict(coverage),
        'candidate_digest':digest.hexdigest()})
    return result

if __name__=='__main__':
    import sys
    out=json.dumps(run(),sort_keys=True,indent=2)
    if len(sys.argv)>1:Path(sys.argv[1]).write_text(out+'\n')
    print(out)
