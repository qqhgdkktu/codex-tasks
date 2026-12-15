"""Linear disjointness tests for a multinorm local-global argument modulo squares."""
from sage.all import ZZ,QQ,GF,matrix,prod,kronecker_symbol,prime_range
from localpoints import d,e,alpha,basis
import json
def run():
    roots=[d,e]
    for i,k in enumerate(roots):
        for j,v in enumerate(alpha[i][:4]):
            a,b=v[0],v[1+i]
            w=(a*a-k*b*b)/QQ(basis[6]["coords"][j])
            if i:w/=QQ(basis[0]["coords"][j])
            assert w.is_square()
    primes=list(prime_range(1000,2200))
    def word(t):
        return [int(kronecker_symbol(t,p)==-1) for p in primes if p not in [1571,1619,1777]]
    primes=[p for p in primes if all(kronecker_symbol(q,p)!=0 for q in [d,e]+[ZZ(q) for row in basis for q in row['coords'][:4]])]
    v=[matrix(GF(2),[word(ZZ(q)) for q in row["coords"][:4]]) for row in basis]
    def delta(m):
        return sum(t for j,t in enumerate(v) if m>>j&1)
    U=matrix(GF(2),[word(k) for k in roots])
    assert U.stack(delta(64)).rank()==6
    groups=json.load(open("optimum.json"))["chosen"]
    XY=[[m for j,m in groups if j==l] for l in [0,1]]
    from itertools import combinations
    for i,X in enumerate(XY):
        assert U.stack(delta(64+i)).rank()==6
        Y=X+[m^(64+i) for m in X]
        print("fields",Y)
        L=[(a,b,c) for a,b,c in combinations(Y,3) if U.stack(delta(a^b)).stack(delta(a^c)).rank()<10]
        print("bad triples",L)
        assert not L
        print("seed pairs",[(a,b) for a,b in combinations(Y,2) if all(not(a in t and b in t) for t in L)])
    pairs=[(a,b,c,h) for a,b in combinations(XY[0],2) for c,h in combinations(XY[1],2) if U.stack(delta(a^b)).stack(delta(c^h)).rank()==10]
    assert (47,50,34,37) in pairs
    print("good cross",pairs)
if __name__=="__main__":run()
