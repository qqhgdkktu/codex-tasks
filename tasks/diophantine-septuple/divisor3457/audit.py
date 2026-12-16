"""Small independent checks on the two search ledgers. Run with Sage Python."""
from collections import Counter
import json
from pathlib import Path
from sage.all import ZZ, QQ, hilbert_symbol, PolynomialRing, prod
from search import D, HERE, BASE, ANCHORS
from fields import coordinates


def audit_fields():
    ledger = json.loads((HERE/"fields.json").read_text())
    assert ledger["limit"]==10**10
    cases = []
    remaining = []
    for k in range(32,128):
        V = [prod([ZZ(r[i]) for j,r in enumerate(D.basis) if (k>>j)&1])
             for i in range(5)]
        assert all((u*v).is_square() for u,v in zip(V,coordinates(k)))
        cases.extend((k,s) for s in (1,-1) if s==1 or min(V)>0)
    assert cases==[(row["mask"],row["sign"]) for row in ledger["rows"]]
    hits=0
    for row in ledger["rows"]:
        k=row["mask"]
        V=coordinates(k)
        assert len(row["hits"])==len(set(row["hits"]))
        for d in row["hits"]:
            hits+=1
            d=ZZ(d)
            assert 0<d*row["sign"]<=10**10 and d!=1
            if not d.is_squarefree():
                continue
            places = set(D.primes)|set(abs(d).prime_divisors(proof=True))|{-1}
            if all(hilbert_symbol(d,x,p)==1 for x in V for p in places):
                remaining.append([k,int(d)])
    assert hits==521 and remaining==ledger["survivors"]==[
        [52,60838489], [52,2008984849], [52,3309603529], [96,5150040289],
        [107,4523473849], [116,9553716649], [127,138625999]]
    # The two colliding pairs force U(0,1) and U(1,0) to vanish modulo 2.
    delta = coordinates(127)+[1]
    for i,j,root in [(0,5,0),(1,3,-1)]:
        assert D.normalize(i,2)==D.normalize(j,2)==root
        assert D.vdata[2][i][j]>=3
        t = QQ(delta[i])/delta[j]
        assert t.valuation(2)==0 and (t.numerator()*t.denominator())%8==5
    assert 138625999%8==7
    data = json.loads((HERE/"twist.json").read_text())
    assert [data["mask"],data["radicand"]]==remaining[0]
    assert list(map(int,data["block"]["left_class"]))==coordinates(52)
    for k,d in [remaining[1],remaining[2],remaining[4]]:
        aux = json.loads((HERE/f"twist-{d}.json").read_text())
        assert (aux["mask"],aux["radicand"])==(k,d)
        assert list(map(int,aux["block"]["left_class"]))==coordinates(k)
    print("120 signed cases, 521 hits checked with Hilbert symbols and squarefree tests")
    print("mask 127 excluded at 2, three exclusions for mask 52 linked to the twist certificates")


def audit_supports():
    ledger = json.loads((HERE/"supports.json").read_text())
    assert ledger["default"]==10**42
    assert ledger["anchor_exponents"]=={str(k):v for k,v in ANCHORS.items()}
    tags = [(k,t) for k in range(32,128) for _,_,t in D.enumerate_cells(k)]
    assert len(set(tags))==1194 and tags==[(r["mask"],r["tag"]) for r in ledger["cells"]]
    assert dict(Counter(r["stage"] for r in ledger["cells"]))==ledger["summary"]
    rows = ledger["supports"]
    expected = json.loads((BASE/"rank3457/divisors/examples.json").read_text())
    def orient(U):
        return tuple(v if U[0]>0 else -v for v in U)
    assert sorted((e["mask"],orient(e["support"])) for e in rows)==sorted(
        (k,orient(U)) for k,U,_ in expected if max(map(abs,U))<=10**42)
    assert len(rows)==12
    R=PolynomialRing(QQ,"z")
    z=R.gen()
    for rec in rows:
        a,b,c = rec["support"]
        U=a*z**2+b*z+c
        assert U.is_irreducible()
        K=QQ.extension(U.monic(),"t")
        t=K.gen()
        W=K(1)
        for q in D.T:
            W*=t-QQ(q)
        assert W.norm().is_square() and not W.is_square()
    print("1194 distinct lattice tags, 12 supports checked by quadratic-field arithmetic")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit_fields()
    audit_supports()
