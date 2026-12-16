"""Recompute the affine systems and direct dual witnesses with SageMath.

No import from the primary search or a pairing implementation. Pairwise
differences replace nearest-root enumeration, Hensel lifting replaces the
conjugate shortcut, and linear algebra is performed by Sage over GF(2).
"""
from itertools import product, combinations
import csv
import json
from pathlib import Path
from sage.all import ZZ, QQ, GF, PolynomialRing, vector, matrix, prod, block_diagonal_matrix, gcd

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
F2 = GF(2)


def read_data():
    raw = json.loads((BASE/"unbounded/genus2/certificates/fast_cert.json").read_text())
    with (BASE/"unbounded/S3457.csv").open() as f:
        a = list(map(QQ,next(csv.reader(f))[1].split()))
    c = raw["curve"]
    w = list(map(ZZ,c["quintic_roots"]))
    R = PolynomialRing(QQ,"X")
    X = R.gen()
    r = QQ(c["P0_W"])
    slope = (w[-1]-r)*(a[-2]-a[-1])
    leading = prod(r-x for x in w)
    assert slope and leading and leading.is_square()
    factors = [(r-x)*(X-a[-1])+slope for x in w]
    assert all(f(t)==0 for f,t in zip(factors,a[:5],strict=True))
    assert prod(factors)*(X-a[-1]) == leading*prod(X-t for t in a)
    support = list(map(ZZ,raw["selmer"]["support"]))
    assert all(p.is_prime(proof=True) for p in support)
    assert all(supported(u-v,support) for u,v in combinations(w,2))
    basis = raw["selmer"]["basis"]
    assert [row["label"] for row in basis]==["T1","T2","T3","T4","D0","eps_1","eps_2"]
    return w,support,basis


def supported(x,support):
    x = abs(ZZ(x))
    if not x:
        return False
    for p in support:
        x = x.prime_to_m_part(p)
    return x==1


def bits(x,p):
    x = ZZ(x)
    e = x.valuation(p)
    return (int(e%2),int((x//p**e).kronecker(p)<0))


def possible(w,p,inert):
    # For each pair, z_i-z_j = w_j-w_i. Distinct valuations fix the
    # character of the term with lower valuation. Equal valuations
    # below the valuation of the difference force matching characters.
    dif = {(i,j):(int((y-x).valuation(p)),0 if inert else bits(y-x,p)[1])
           for i,x in enumerate(w) for j,y in enumerate(w) if i!=j}
    cap = max(d for d,_ in dif.values())+2
    table = {((0,0),)*5}
    def extend(row):
        i = len(row)
        if i==5:
            if all(sum(s[j] for s in row)%2==0 for j in (0,1)):
                table.add(row)
            return
        for e,h in product(range(cap+1),range(2)):
            for j,(f,t) in enumerate(row):
                v,c = dif[i,j]
                if e<f and (v!=e or c!=h):
                    break
                if f<e and (v!=f or dif[j,i][1]!=t):
                    break
                if e==f and (e>v or (e<v and h!=t)):
                    break
            else:
                extend(row+((e,h),))
    extend(())
    return {tuple((e%2,h) for e,h in row) for row in table}


def lift_characters(triples,delta,d,p):
    # Direct evaluation to more than the valuation of each norm.
    r = min(ZZ(t) for t in GF(p)(d).sqrt(all=True))
    power = p
    values = []
    for (x,y,z),u in zip(triples,delta[:4],strict=True):
        bound = (u*z*z).valuation(p)
        while power<=p**bound:
            r += power*((d-r*r)//power*(2*r).inverse_mod(p)%p)
            power *= p
        assert (r*r-d)%power==0
        value = x+y*r
        assert value and value.valuation(p)<=bound
        values += list(bits(value,p))
    return vector(F2,values)


def local_rows(w,p,delta,triples,d,gen):
    inert = d.kronecker(p)<0
    size = 1 if inert else 2
    classes = possible(w,p,inert)
    goal = [bits(t,p) for t in delta]
    rows = []
    if inert:
        assert all(z%p for x,y,z in triples)
        assert not any(e for e,t in goal)
        for row in classes:
            if all(t==b for (_,t),(_,b) in zip(row,goal)):
                rows.append(vector(F2,[v for v,t in row[:4]]))
    else:
        gamma = lift_characters(triples,delta,d,p)
        for row in classes:
            other = tuple(((e+u)%2,(h+b)%2) for (e,h),(u,b) in zip(row,goal))
            if other in classes:
                vals = [v for pair in row[:4] for v in pair]
                rows.append(vector(F2,vals)+gamma)
    assert rows
    G = matrix(F2,[bits(a,p)[:size] for a in gen]).transpose()
    P = block_diagonal_matrix([G]*4)
    annihilator = matrix(F2,[v-rows[0] for v in rows]).right_kernel().basis_matrix()
    equations = (annihilator*P).augment(annihilator*rows[0])
    return rows,P,equations


def inspect(case,triples,w,support,basis):
    d = ZZ(case["radicand"])
    k = case["mask"]
    assert abs(d)>1 and d.is_squarefree() and 32<=k<128
    gen = [-ZZ(1)]+sorted(set(support)|set(abs(d).prime_divisors(proof=True)))
    assert gen==case["generators"] and len(gen)*4==case["variables"]==296
    delta = list(map(ZZ,case["delta"]))
    assert len(delta)==5 and prod(delta).is_square()
    for i,a in enumerate(delta):
        target = prod(ZZ(row["coords"][i]) for j,row in enumerate(basis) if k>>j&1)
        assert supported(a,support) and a.is_squarefree() and (target*a).is_square()
    triples = [tuple(map(ZZ,u)) for u in triples]
    for (x,y,t),u in zip(triples,delta[:4],strict=True):
        assert t and gcd([x,y,t])==1 and x*x-d*y*y==u*t*t
    proof = {p:(selector,eq) for p,selector,eq in case["proof"]}
    assert len(proof)==len(case["proof"]) and min(proof)>=53
    dual = vector(F2,297)
    full,reduced = [],[]
    count,nlarge = 0,0
    for p in gen[1:]:
        if p==2 or d%p==0:
            continue
        choices,P,A = local_rows(w,p,delta,triples,d,gen)
        full.extend(A.rows())
        count += 1
        if p>=53:
            reduced.extend(A.rows())
            nlarge += 1
        if p in proof:
            selector,eq = proof.pop(p)
            assert 0<selector<2**P.nrows()
            h = vector(F2,[(selector>>j)&1 for j in range(P.nrows())])
            const = {h*v for v in choices}
            assert len(const)==1
            r = [const.pop()]+list(h*P)
            assert eq==sum(int(x)<<j for j,x in enumerate(r))
            dual += vector(F2,r)
    assert not proof and dual==vector(F2,[1]+[0]*296)
    assert [count,nlarge]==[case["places"],case["places_from_53"]]
    for system,key in [(full,"system"),(reduced,"system_from_53")]:
        A = matrix(F2,system)
        assert [A.nrows(),A[:,:-1].rank(),A.rank()]==case[key]
        assert A[:,:-1].rank()<A.rank()
    print("verified",k,d,"dual sum 0 = 1 with",len(case["proof"]),"places")


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    w,support,basis = read_data()
    cases = json.loads((HERE/"certificates.json").read_text())
    norms = json.loads((HERE/"norms.json").read_text())
    ledger = json.loads((BASE/"divisor3457/fields.json").read_text())
    assert sorted(ledger["survivors"])==[[case["mask"],case["radicand"]] for case in cases]
    assert len(cases)==len(norms)==7
    for case in cases:
        k,triples = norms[str(case["radicand"])]
        assert k==case["mask"]
        inspect(case,triples,w,support,basis)
    print("Seven contradictions verified by the pairwise-difference calculation.")


if __name__=="__main__":
    main()
