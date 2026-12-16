"""Known quadratic points and deliberately invalid arithmetic inputs."""
from fractions import Fraction as Q
import importlib.util
from itertools import combinations
import json
from math import gcd, isqrt, lcm, prod
import sys
import check as C


def good_assignment(roots,delta,triples,d,places,gens,coefficients,q):
    evaluated = (coefficients<<1)|1
    counts = [0,0]
    for p in places:
        if p==2 or d%p==0:
            continue
        width,choices = C.options(roots,delta,triples,d,p)
        counts[width-1] += 1
        expected = C.pack([C.symbol(z,p)&((1<<width)-1) for z in q],width)
        assert expected in choices, (p,d,expected,choices)
        lhs = C.columns(gens,p,width)
        assert C.pack([C.parity(coefficients,r) for r in lhs],1)==expected
        equations = C.constraints(p,gens,width,choices)
        assert all(not C.parity(evaluated,r) for _,_,r in equations)
    return counts


def synthetic():
    # The five roots are ±a, ±b, -(d+1)/2.
    # At w=sqrt(d) the product is the square of k*(1+sqrt(d)).
    examples = [(7,1,2,3),(17,1,3,8),(23,3,4,7),(31,1,4,15),
                (41,1,6,10),(71,1,6,35),(119,3,8,55),(367,2,19,33),
                (-7,2,9,22),(-17,2,5,21),(-23,1,2,18),(-31,3,7,40)]
    counts = [0,0]
    for d,a,b,k in examples:
        roots = [-a,a,-b,b,-((d+1)//2)]
        assert len(set(roots))==5 and d%2==1 and (d-a*a)*(d-b*b)==2*k*k
        def divide(n):
            n = abs(n)
            primes = set()
            p = 2
            while p*p<=n:
                while n%p==0:
                    primes.add(p)
                    n //= p
                p += 1
            if n>1:
                primes.add(n)
            return primes
        S = set(C.factor_squarefree(d)) | {2,3,5,7,11,13,17,19,23,29,31,53,61}
        for u,v in combinations(roots,2):
            S.update(divide(u-v))
        S = sorted(S)
        gens = [-1]+S
        norms = [r*r-d for r in roots]
        delta = [C.radical(n,sorted(divide(n))) for n in norms]
        assert all(C.radical(u,S)==u for u in delta)
        assert C.radical(prod(delta),S)==1
        for sign_mask in range(16):
            triples,q,bits = [],[],[]
            for i,(r,u,n) in enumerate(zip(roots[:4],delta[:4],norms[:4],strict=True)):
                flip = sign_mask>>i&1
                t = isqrt(n//u)
                assert t and u*t*t==n
                triples.append((-r,1-2*flip,t))
                # Replacing gamma by its conjugate changes q by its norm.
                x = u if flip else 1
                q.append(x)
                e = int(x<0) + sum(1<<j for j,p in enumerate(S,1) if x%p==0)
                assert prod(g for j,g in enumerate(gens) if e>>j&1)==x
                bits.append(e)
            c = good_assignment(roots,delta,triples,d,S,gens,C.pack(bits,len(gens)),q)
            counts = [u+v for u,v in zip(counts,c)]
    print(len(examples),"synthetic quadratic points,",len(examples)*16,
          "norm choices,",counts[0],"inert and",counts[1],"split controls passed")


def known():
    # Import the earlier exact intersections C with Y=G(X), avoiding any
    # dependence of this file on a similarly named module in another path.
    directory = C.BASE/"divisor3457"
    sys.path.insert(0,str(directory))
    spec = importlib.util.spec_from_file_location("cubic_controls",directory/"controls.py")
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    W,S,B,cases = C.inputs()
    c = json.loads(C.SOURCE.read_text())["curve"]
    R = Q(c["P0_W"])
    a = list(map(Q,c["sextuple"]))
    s = (W[0]-R)*(a[0]-a[-1])
    counts = [0,0]
    pairs = list(old.known_pairs())
    assert len(pairs)==22
    for k,(A,B0,C0) in pairs:
        D = B0*B0-4*A*C0
        assert D and (D<0 or isqrt(D)**2!=D)
        h = -B0-2*A*a[-1]
        # w = w0+w1*sqrt(D), with X=(-B0+sqrt(D))/(2*A).
        w1 = -2*A*s/(h*h-D)
        w0 = R-h*w1
        delta = [C.radical(prod(v[j] for i,v in enumerate(B) if k>>i&1),S)
                 for j in range(5)]
        triples,q = [],[]
        for w,u in zip(W,delta,strict=True):
            X,Y = w0-w,w1
            m = lcm(X.denominator,Y.denominator)
            x,y = int(X*m),int(Y*m)
            g = gcd(x,y)
            x,y = x//g,y//g
            t = isqrt((x*x-D*y*y)//u)
            assert t and x*x-D*y*y==u*t*t
            triples.append((x,y,t))
            # z_i = (g/m) gamma_i. The square class g*m is enough.
            q.append(g*m)
        # D need not be squarefree. Check only p not dividing 2D and use
        # the known q_i themselves as generators for this local control.
        q = q[:4]
        c = good_assignment(W,delta,triples[:4],D,S,q,C.pack([1,2,4,8],4),q)
        counts = [u+v for u,v in zip(counts,c)]
    print(len(pairs),"S3457 quadratic pairs,",counts[0],"inert and",counts[1],"split controls passed")


def support_test():
    W,S,B,cases = C.inputs()
    k,d,triples = next(case for case in cases if case[0]==107)
    assert d==4523473849 and C.factor_squarefree(d)==[17,19,61,229583]
    assert set(C.factor_squarefree(d))-set(S)=={229583}
    outside = []
    for (x,y,t),u in zip(triples,C.target(k,B,S)[:4],strict=True):
        remaining = abs(t)
        for p in set(S+C.factor_squarefree(d)):
            remaining //= p**C.valuation(remaining,p)
        if remaining==1:
            continue
        p = remaining
        assert C.factor_squarefree(p)==[p]
        r = C.square_root(d,p)
        assert not (x+y*r)%p and (x-y*r)%p
        assert C.valuation(u*t*t,p)==C.valuation(x*x-d*y*y,p)==2
        outside.append((p,r,(x-y*r)%p))
    assert outside==[(239,83,230),(773,345,126)]
    print("Mask 107, split factors outside the support verified",outside)


def reject():
    W,S,B,cases = C.inputs()
    k,d,triples = next(case for case in cases if case[0]==107)
    delta = C.target(k,B,S)
    x,y,t = triples[0]
    for bad in [[x+1,y,t],[2*x,2*y,2*t]]:
        try:
            C.case(W,S,k,d,delta,[bad]+triples[1:])
        except AssertionError:
            pass
        else:
            raise AssertionError("invalid or imprimitive norm accepted")
    proof = C.case(W,S,k,d,delta,triples)["proof"]
    for p,h,r in proof:
        assert r and C.xor(v for a,_,v in proof if a!=p)!=1
        assert C.xor(v^(a==p) for a,_,v in proof)==0
    print("Two invalid norm inputs rejected and",2*len(proof),"witness mutations detected")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    synthetic()
    known()
    support_test()
    reject()
