"""Necessary 3-adic conditions for a rational Diophantine heptagon.
All cones use exact rational linear arithmetic with strict inequalities.
No cutoff on valuations or on the heights of entries.
"""
from collections import Counter
from itertools import combinations, product
from math import prod
import ppl

V = [ppl.Variable(i) for i in range(7)]
Poly = ppl.NNC_Polyhedron


def require(ok, *msg):
    if not ok:
        raise ArithmeticError(msg)


def constraints():
    """Uncollected monomial lists of the two Vieta relations."""
    for i in range(7):
        a,b = (i-1)%7,(i+1)%7
        q = [(i+j)%7 for j in range(2,6)]
        alpha = [(1,[]),(-2,q),(1,q+q)]
        s = [(c,[j]+v) for j in (a,b) for c,v in alpha]
        s += [(-2,[j]+v) for j in q for v in ([],q)]
        s += [(-4,list(t)) for t in combinations(q,3)]
        p = [(c,[a,b]+v) for c,v in alpha]
        p += [(-1,[j,j]) for j in q]+[(2,list(t)) for t in combinations(q,2)]
        p += [(4,[]),(4,q)]
        yield s
        yield p


def regions(n):
    """Words in cyclic order up to rotation and reversal."""
    for word in product("-0+",repeat=7):
        if word.count("-") != n or word.count("0")>1:
            continue
        w = "".join(word)
        if any(s[i:]+s[:i]<w for s in (w,w[::-1]) for i in range(7)):
            continue
        skip = False
        for i in range(7):
            q = (w*2)[i:i+4]
            ext = w[i-1]+w[(i+4)%7]
            # Integral quartets have two integral roots. Exactly one
            # pole in Q forces at least one pole among the extensions.
            if (q.count("-")==0 and "-" in ext) or (q.count("-")==1 and "-" not in ext):
                skip = True
        if not skip:
            yield w


def leading_system(w):
    positive = [i for i in range(7) if w[i]=="+"]
    signs = []
    for row in product([1,-1],repeat=len(positive)):
        s = [1]*7
        for j,r in zip(positive,row):
            s[j] = r
        signs.append(s)
    polys = []
    for terms in constraints():
        rows = {}
        for c,mon in terms:
            expo = tuple(mon.count(i)*{"-":-1,"0":0,"+":1}[w[i]] for i in range(7))
            vals = tuple(c*prod(s[j] for j in mon)%3 for s in signs)
            if expo in rows:
                vals = tuple((a+b)%3 for a,b in zip(rows[expo],vals))
            rows[expo] = vals
        live = []
        for v,coef in rows.items():
            if any(z != v and all(a<=b for a,b in zip(z,v)) for z in rows):
                continue  # Strictly larger weight on the whole open orthant.
            live.append((ppl.Linear_Expression(list(v),0),coef))
        polys.append(live)
    return sorted(polys,key=len), signs


def impose(region,condition):
    child = Poly(region)
    child.add_constraint(condition)
    return child


def split(region,terms):
    """Maintain the least weight and the mod-3 sum attaining it."""
    def visit(poly,m,s,i):
        if i==len(terms):
            yield poly,s
            return
        y,c = terms[i]
        tie = tuple((a+b)%3 for a,b in zip(s,c))
        for test,new,coeff in [(y>m,m,s),(y<m,y,c),(y==m,m,tie)]:
            nxt = impose(poly,test)
            if not nxt.is_empty():
                yield from visit(nxt,new,coeff,i+1)
    yield from visit(region,*terms[0],1)


def pair_constraints(w,poly,signs):
    for s in signs:
        cells = [poly]
        for j in range(7):
            if w[j] != "+":
                continue
            for i in range(7):
                if w[i] != "-":
                    continue
                # Opposite signs forbid negative valuation of a product.
                # Equal signs forbid valuation zero (1+1 is nonsquare).
                options = [V[j]>=V[i]] if s[j]<0 else [V[j]>V[i],V[j]<V[i]]
                cells = [r for p in cells for test in options
                         if not (r:=impose(p,test)).is_empty()]
        yield from cells


def survive(w):
    equations,signs = leading_system(w)
    start = Poly(7,"universe")
    for j,c in enumerate(w):
        start.add_constraint(V[j]==0 if c=="0" else V[j]>0)

    def visit(i,p,live):
        if i==len(equations):
            yield from pair_constraints(w,p,[signs[j] for j in live])
            return
        for child,c in split(p,equations[i]):
            keep = {j for j in live if c[j]==0}
            if keep:
                yield from visit(i+1,child,keep)
    yield from visit(0,start,set(range(len(signs))))


def maximum_test(w,poly):
    # Every closed or open face of this cell must satisfy the stated
    # conclusion at all included points. Try every possible maximizer.
    neg = [i for i in range(7) if w[i]=="-"]
    pos = [i for i in range(7) if w[i]=="+"]
    require(len(neg) in (3,4),w)
    if w=="+++----":
        for z in [V[3]-V[6],V[4]-V[6],V[5]-V[6],V[0]-2*V[6],V[2]-2*V[6]]:
            require(impose(poly,z>0).is_empty() and impose(poly,z<0).is_empty())
        require(impose(poly,V[1]<=V[6]).is_empty())
    for i in neg:
        c = Poly(poly)
        for j in neg:
            c.add_constraint(V[i]>=V[j])
        if c.is_empty():
            continue
        # Fewer than three maxima would give n-2 strict inequalities.
        for indices,count in [(neg,len(neg)-2),(pos,len(pos)-1)]:
            for subset in combinations(indices,count):
                trial = Poly(c)
                for j in subset:
                    trial.add_constraint(V[j]<V[i])
                require(trial.is_empty(),w,i,subset)


def main():
    for n in range(1,8):
        checked,counts = 0,Counter()
        for w in regions(n):
            checked += 1
            for cell in survive(w):
                maximum_test(w,cell)
                counts[w] += 1
        print(n,"words after quartet tests",checked,"surviving cells",dict(counts),flush=True)
    print("PASS. Necessary constraints only. Nonempty cells need not lift.")


if __name__=="__main__":
    main()
