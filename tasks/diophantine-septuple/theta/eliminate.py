"""Exact projection, specialization and rational-root certificates."""
from pathlib import Path
from collections import Counter
from functools import lru_cache
import subprocess
from sage.all import ZZ, GF, gcd, prime_range
from models import R, P, h, u, K, num, den, QQ, prod, require, PolynomialRing

stats = Counter()
primes = Counter()
binaries = None


def factors(f):
    require(f != 0, "zero factorization")
    dec = f.factor()
    require(f == dec.unit()*prod(g**n for g,n in dec), "factor product")
    return [v for v,n in dec]


def normalize(f):
    require(f != 0)
    return R(f / f.lc())


def clean(f, guards):
    """Remove only common factors with a proven nonzero polynomial."""
    f = R(f)
    if f == 0:
        return f
    for v in guards:
        require(v != 0, "vanishing guard")
        if f.is_constant():
            break
        while not (g := f.gcd(v)).is_constant():
            a,b = f.quo_rem(g)
            require(b == 0 and a*g == f)
            f = a
    return f


def guard_list(values):
    gs = []
    for v in values:
        require(clean(den(v),gs).is_constant(), "unguarded denominator", den(v))
        require(v != 0)
        gs.append(num(v))
    return gs


def safe(v, gs):
    require(clean(den(v),gs).is_constant(), "pole", den(v))
    return num(v)


def components(f, gs):
    raw = safe(f,gs)
    return sorted(normalize(a) for a in factors(raw) if not clean(a,gs).is_constant())


def roots(f):
    """Every non-linear factor has a prime of good leading coefficient
    for which it has no root. No irreducibility claim is needed.
    """
    require(f != 0, "unresolved line")
    if f.is_constant():
        return []
    poly = f.univariate_polynomial()
    stats["max_degree"] = max(stats["max_degree"],int(poly.degree()))
    ans = set()
    for a in factors(poly):
        if a.degree() == 1:
            ans.add(-a[0]/a[1])
            continue
        v = PolynomialRing(ZZ,"t")((a*a.denominator()).list())
        for p in prime_range(3,1000):
            p = int(p)
            if v.leading_coefficient() % p == 0:
                continue
            mod = v.change_ring(GF(p))
            if all(mod(i) != 0 for i in range(p)):
                primes[p] += 1
                break
        else:
            raise ArithmeticError(("no prime",a.degree(),str(a)[:80]))
    return sorted(ans)


def put(f, x, path):
    f = R(f*f.denominator())
    records = []
    for (i,j,k),v in f.dict().items():
        require(v in ZZ)
        if x == P:
            records.append((i,j,k,int(v)))
        else:
            require(x == u and i == 0)
            records.append((k,j,0,int(v)))
    path.write_text("".join("%d %d %d %d\n" % row for row in sorted(records)))
    return R({(i,j,k):v for i,j,k,v in records})


@lru_cache(None)
def project(f, g, x):
    """Exact fixed-degree resultant including specializations at infinity.
    Resultant interpolation and Sylvester matrix checks are independent.
    """
    require(f.degree(x) > 0 and g.degree(x) > 0)
    paths = [binaries / name for name in ("left.txt","right.txt","projection.txt")]
    for v,path in zip((f,g),paths):
        encoded = put(v,x,path)
        expected = R(v*v.denominator())
        require(encoded == (expected if x == P else expected.subs({u:P})))
    with paths[2].open("w") as out:
        subprocess.run([binaries/"resultant",*paths[:2]],check=True,
                       stdout=out,stderr=subprocess.PIPE)
    subprocess.run([binaries/"determinant",*paths],check=True)
    data = {}
    for line in paths[2].read_text().splitlines():
        j,k,v = map(int,line.split())
        require((0,j,k) not in data and (x == P or k == 0))
        data[0,j,k] = v
    result = R(data)
    require(result != 0)
    stats["primary" if x == P else "secondary"] += 1
    return result


def sub(v, x, ratio):
    """Homogenized specialization, clearing only a known denominator."""
    if not v:
        return R.zero()
    a,b = num(ratio),den(ratio)
    n = v.degree(x)
    return sum(v.coefficient({x:i})*a**i*b**(n-i) for i in range(n+1))


def plane(F,G):
    """Find all rational common zeroes away from any shared curves."""
    require(F and G)
    candidates = set()
    for f in sorted(F):
        for g in sorted(G):
            if not f.degree(u) or not g.degree(u):
                v = f if not f.degree(u) else g
            elif min(f.degree(u),g.degree(u)) == 1:
                v = f.resultant(g,u)
            else:
                v = project(f,g,u)
            candidates.update(roots(v))
    ans = set()
    for y in sorted(candidates-{0,-1}):
        rr = gcd(R(prod(F).subs({h:y})),R(prod(G).subs({h:y})))
        for t in roots(rr):
            ans.add((y,t))
    return ans


def fiber(polys, guards, y, t):
    """Check all rational P in a fiber. Most residual gcds are units."""
    stats["fibers"] += 1
    mapping = {h:y,u:t}
    gs = [R(v.subs(mapping)) for v in guards]
    if 0 in gs:
        stats["zero_guard"] += 1
        return
    residual = clean(gcd([R(v.subs(mapping)) for v in polys]),gs)
    require(not roots(residual), "surviving P", y, t, residual)
    stats["cleared"] += 1


def branch(polys, guards, x, ratio):
    stats["charts"] += 1
    z = u if x == h else h
    gs = [sub(v,x,ratio) for v in guards]+[den(ratio)]
    if 0 in gs:
        stats["vacuous"] += 1
        return
    fs = [clean(sub(v,x,ratio),gs) for v in polys]
    if any(v.is_constant() and v for v in fs):
        return
    projections = []
    for i,a in enumerate(fs):
        if a == 0:
            continue
        if not a.degree(P):
            projections.append(a)
        else:
            for b in fs[:i]:
                if b and b.degree(P):
                    projections.append(a.resultant(b,P))
    require(projections)
    for r in roots(gcd(projections)):
        if not den(ratio).subs({z:r}):
            continue
        value = QQ(num(ratio).subs({z:r}))/QQ(den(ratio).subs({z:r}))
        y,t = (value,r) if x == h else (r,value)
        fiber(polys,guards,y,t)


@lru_cache(None)
def projected_components(a,b):
    return frozenset(normalize(v) for v in factors(project(a,b,P)))


curves = set()


def eliminate(name, polys, guards, allow_curves=False):
    a,b,c = polys
    F,G = projected_components(a,b),projected_components(a,c)
    exceptional = []
    for common in sorted(F & G):
        if clean(common,guards).is_constant():
            continue
        if common.degree(h) == 1 or common.degree(u) == 1:
            x = h if common.degree(h) == 1 else u
            coeff = common.coefficient({x:1})
            require(clean(coeff,guards).is_constant(), "line denominator", coeff)
            ratio = -common.coefficient({x:0})/coeff
            require(sub(common,x,ratio) == 0)
            branch(polys,guards,x,ratio)
            exceptional.append(str(x)+"="+str(ratio))
        else:
            require(allow_curves, "unresolved component", common)
            curves.add(common)
            exceptional.append("curve"+str(common.degrees()[1:]))
    pts = plane(F-G,G-F)
    for y,t in sorted(pts):
        fiber(polys,guards,y,t)
    stats["systems"] += 1
    print(name, "off-shared candidates",len(pts),"shared",", ".join(exceptional),
          flush=True)
