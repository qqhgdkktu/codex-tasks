"""Produce a polynomial ideal-membership certificate for the seven-cycle.
The returned multipliers are checked by multiplication in QQ[a,...,g].
"""
from itertools import combinations
from sage.all import QQ, PolynomialRing, prod

def run():
    R=PolynomialRing(QQ, names=tuple("abcdefg"), order="degrevlex")
    x=R.gens()
    universe=set(range(7))
    edges=[{i,(i+1)%7} for i in range(7)]
    triples=[set(t) for t in combinations(range(7),3) if not any(w<=set(t) for w in edges)]
    def entries(t):
        return [x[i] for i in sorted(t)]
    generators=[]
    for t in triples:
        a=entries(universe-t)
        generators.append(2*sum(v*v for v in a)-sum(a)**2-4*prod(a)-4)
    for t,u in combinations(triples,2):
        if len(t&u)==2:
            a=entries(universe-t-u)
            generators.append(sum(entries(t^u))-2*sum(a)-4*prod(a))
    a=entries(universe-edges[0])
    generators.append((sum(a)-prod(a))**2-4*(1+sum(prod(b) for j in (2,4) for b in combinations(a,j))))
    if len(generators)!=15 or len(triples)!=7:
        raise ArithmeticError("incorrect cycle generation")
    target=x[0]-x[1]
    coeffs=target.lift(R.ideal(generators))
    if len(coeffs)!=len(generators) or sum(a*b for a,b in zip(coeffs,generators))!=target:
        raise ArithmeticError("membership identity failed")
    print("C7 exact identity checked for",target)
    print("Generator count",len(generators),"multiplier degrees",[int(a.degree()) for a in coeffs])

if __name__=="__main__":
    run()
