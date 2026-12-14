"""Run with SageMath. See README.md for compilation and replay instructions."""
import sys
from pathlib import Path
from itertools import product
from sage.all import gcd, QQ, prod
import eliminate as el
from models import (R,K,P,h,u,C,X,A,f,S,Q,T,Z,require,num,den,base_conditions,
                    standard_conditions,distinct,chart_checks,star,adjacent,
                    singles,cross,fourth_leaf)
from eliminate import (guard_list,components,clean,sub,safe,roots,plane,fiber,
                       eliminate,stats,primes,curves)


def residual(v,gs):
    """For the large norm, first divide by explicit monomials in the guards."""
    for q in (P,C,X):
        require(q in gs)
        while True:
            a,b = v.quo_rem(q)
            if b:
                break
            require(a*q == v)
            v = a
    return components(v,gs)


def standard():
    gs = guard_list(standard_conditions())
    W,N,E,scale = cross()
    require(clean(scale,gs).is_constant(), "scale")
    V,D = star(Z)
    blocks = {"V": components(V,gs), "D": components(D,gs),
              "W": components(W,gs), "N": residual(N,gs), "E": residual(E,gs),
              "L": components(singles(Z)[0],gs),
              "J": components(fourth_leaf(),gs)}
    degrees = {k:sorted(int(a.degree(P)) for a in v) for k,v in blocks.items()}
    print("P degrees",degrees,flush=True)
    require(degrees == dict(V=[6],D=[5,5],W=[2,5],N=[10,10],
                            E=[12],L=[6,6],J=[2]))
    for tag,keys in [("2924","DVN"),("42100","WNE"),("2428","JLN"),("6840","WLN")]:
        for i,polys in enumerate(product(*(blocks[k] for k in keys)),1):
            eliminate(tag+"."+str(i),polys,gs,allow_curves=(tag=="6840"))
        print(tag,"complete",dict(sorted(stats.items())),flush=True)


def close_adjacent():
    gs = guard_list(base_conditions())
    D,rows = adjacent()
    branches = components(D,gs)
    require(len(branches)==2)
    for i,poly in enumerate(branches,1):
        require(poly.degree(P)==1)
        a,b = poly.coefficient({P:1}),poly.coefficient({P:0})
        # The vertical case a=b=0 uses whichever row has nonzero coefficient.
        exc = plane(set(el.factors(a)),set(el.factors(b)))
        print("6825."+str(i),"vertical",sorted(exc),flush=True)
        for y,t in sorted(exc):
            for coeff,rhs in rows:
                z = rhs/coeff
                more = guard_list(base_conditions()+[coeff]+distinct(z))
                polys = [safe(j,more) for j in singles(z)]
                fiber(polys,more,y,t)

        # The affine case a != 0. Reduce z AFTER specializing and verify
        # its denominator BEFORE it is used. Do not divide by a possibly
        # vanishing specialized Ci at a point of the chart.
        val = -b/a
        require(sub(poly,P,val) == 0)
        def sp(v):
            return K(v)(P=val)
        guards = guard_list([a]+[sp(c) for c in base_conditions()])
        n0,r0 = rows[0]
        z = sp(r0)/sp(n0)
        safe(z,guards)
        for coeff,rhs in rows:
            require(sp(coeff)*z == sp(rhs))
        guards = guard_list([a]+[sp(c) for c in base_conditions()]+
                           distinct(z,*map(sp,(X,A,f,S,P,T,Q))))
        windows = singles(z,*map(sp,(X,f,S,P,T,Q)))
        lhs,rhs = (components(v,guards) for v in windows)
        require(len(lhs)==len(rhs)==2)
        pts = plane(set(lhs),set(rhs))
        for y,t in sorted(pts):
            require(any(v.subs({h:y,u:t})==0 for v in guards),
                    "unresolved adjacent point",y,t)
        print("6825."+str(i),"ordinary candidates",len(pts),"cleared",flush=True)


def curve_text():
    require(sorted(c.degrees()[1:] for c in curves)==[(7,10),(8,8)])
    lines = ["# bidegrees h,u. Each block gives i j coeff of h^i u^j."]
    for c in sorted(curves,key=lambda v:v.degrees()):
        d = R(c*c.denominator())
        require(len(d.dict())=={7:57,8:61}[d.degree(h)])
        lines.append("curve %d %d" % d.degrees()[1:])
        for (i,j,k),v in sorted(d.dict().items()):
            require(i==0)
            lines.append("%d %d %d"%(j,k,v))
    return "\n".join(lines)+"\n"


def main():
    el.binaries = Path(sys.argv[1]).resolve()
    chart_checks()
    print("Regularity and coordinate identities verified",flush=True)
    close_adjacent()
    standard()
    generated = curve_text()
    (el.binaries/"curves.txt").write_text(generated)
    require(generated == Path(__file__).with_name("curves.txt").read_text(),
            "published curve mismatch")
    print("prime witnesses",dict(sorted(primes.items())))
    print("Four pentagonal types excluded. Two necessary loci for 6840.")
    import elliptic
    elliptic.main()
    print("The 7-cycle and the unrestricted septuple problem are not decided.")


if __name__ == "__main__":
    main()
