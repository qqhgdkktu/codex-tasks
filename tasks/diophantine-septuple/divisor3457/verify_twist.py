"""Sage arithmetic replay of the twist computation, without pairing-generator imports.

The geometric and local checks adapt unbounded/genus2/{geometry,replay}.py
to the twists and the indicated entries of their stored rows.
"""
from itertools import combinations, product
import json
from pathlib import Path
import sys
from search import BASE, D
from fields import coordinates

sys.path.insert(0, str(BASE / "unbounded" / "genus2"))
import geometry as G
import replay as R
import macaulay
from sage.all import QQ, ZZ, GF, matrix, vector, prod, prime_range, hilbert_symbol, gcd, lcm


def model(data):
    c,b = data["curve"],data["block"]
    d = ZZ(data["radicand"])
    assert (data["mask"],int(d)) in [(52,60838489),(52,2008984849),(52,3309603529),(107,4523473849)]
    roots,W = (list(map(QQ,c[key])) for key in ("roots_e","quintic_roots"))
    T = list(map(QQ,D.T))
    assert roots == [-1/t for t in T]
    f6 = QQ(c["leading"])
    assert f6 == d*QQ(c["y_scale"])**2*prod(T) and f6
    scale,offset = QQ(c["scale"]),QQ(c["offset"])
    assert scale and len(W)==5
    assert W == [offset+scale/(r-roots[-1]) for r in roots[:5]]
    assert offset not in W and (prod(offset-w for w in W)/f6).is_square()
    basis = data["selmer"]["basis"]
    assert [r["label"] for r in basis] == ["T1","T2","T3","T4"]+["eps_"+str(i+1) for i in range(len(basis)-4)]
    for i,w in enumerate(W[:4]):
        v = [w-a if w!=a else prod(w-z for z in W if z!=w) for a in W]
        assert all((x/QQ(y)).is_square() for x,y in zip(v,basis[i]["coords"],strict=True))
    E = list(map(QQ,b["left_class"]))
    assert b["left_label"]==("eps_2" if d==60838489 else "required") and E==coordinates(data["mask"])
    good_masks=[]
    for mask in range(1,1<<len(basis)):
        if all((e*prod(QQ(v["coords"][j]) for i,v in enumerate(basis) if mask>>i&1)).is_square()
               for j,e in enumerate(E)):
            good_masks.append(mask)
    assert len(good_masks)==1
    print("verified twist",d,"mask",data["mask"],"in the twist basis",good_masks)
    assert all(not prod(y).is_square() for k in range(1,5) for y in combinations(E[:4],k))
    assert len(b["epsilon_model"]["coefficients"])==21
    M,H,rays = G.shape(b,roots)
    weights = [v*M*v*prod(r-s for s in roots if s!=r) for v,r in zip(rays,roots,strict=True)]
    assert all((weights[i]/weights[-1]/E[i]).is_square() for i in range(5))
    F,N,V = G.build(b)
    assert len(b["functions"])==16 and set(V)==set(product(range(4),repeat=2))
    assert len(b["odd_product_terms"])==36 and F.degree()==4 and F.is_homogeneous()
    x,y,z,t = G.R.gens()
    L = matrix(G.R,[[0,0,t,0,z,y],[0,-t,0,z,0,-x],[t,0,0,-y,-x,0],[-z,y,-x,0,0,0]])
    A = L*H*L.transpose()
    v = vector(G.R,G.R.gens())
    assert A.adjugate()==QQ(b["kummer_fk_scale"])*F*v.column()*v.row()
    ij = [(0,1),(0,2),(1,2),(0,3),(3,1),(2,3)]
    for i,(r,s) in enumerate(ij):
        for j,(k,l) in enumerate(ij):
            assert N[i,j]==-f6*(A[r,k]*A[s,l]-A[r,l]*A[s,k])
    for (i,h),(f,v,k,q,a) in V.items():
        assert f.degree()==q.degree()==2 and f.is_homogeneous() and q.is_homogeneous()
        assert f*f-v*N*v==k*q*q+a*F and k and (k/E[i]).is_square()
    for p in prime_range(101,2053):
        if p in b["support"]:
            continue
        ring = G.R.change_ring(GF(p))
        if all(ring.ideal(ring(F),ring(f),ring(q)).dimension()==1 for f,_,k,q,a in V.values()):
            u=macaulay.nonglobal(F,V,p)
            if u is None:
                continue
            print("twist model and sixteen norm identities verified, dimension test at",p)
            print("degree-six matrices of rank 28, plane parameter",u)
            break
    else:
        raise ArithmeticError("common locus")
    R.independently_bound(data,c,b,roots,W,f6)
    return F,N,V,f6,roots


def positive(basis,index):
    # Adding rational 2-torsion does not change the global value.
    for mask in range(16):
        use = [basis[index]]+[basis[i] for i in range(4) if mask>>i&1]
        chars = [prod(QQ(w["characters"][j]) for w in use) for j in range(4)]
        if min(chars)>0:
            return mask,chars
    raise ArithmeticError("no archimedean adjustment")


def verify(data):
    F,N,V,f6,roots = model(data)
    b = data["block"]
    S = list(map(ZZ,b["support"]))
    assert sorted(set(S))==S and 2 in S and all(p.is_prime(proof=True) for p in S)
    assert set(map(ZZ,data["selmer"]["support"]))<=set(S)
    assert all(R.support(x,S) for x in [f6,QQ(b["epsilon_model"]["lambda"]),QQ(b["kummer_fk_scale"])])
    assert all(R.support(r-s,S) for r,s in combinations(roots,2))
    assert all(R.support(r.denominator(),S) for r in roots)
    assert all(t.denominator()==1 for t in F.coefficients()) and gcd([ZZ(t) for t in F.coefficients()])==1
    den = lcm([t.denominator() for t in N.list()])
    assert R.support(den,S)
    for f,v,k,q,a in V.values():
        assert R.support(k,S) and R.support(a.denominator(),S)
        assert q.denominator()==1 and gcd(list(map(ZZ,q.coefficients())))==1
        assert R.support(f.denominator(),S) and R.support(v.denominator(),S)
    assert sorted(ZZ(row["p"]) for row in b["local_rows"])==S
    basis = data["selmer"]["basis"]
    labels = {60838489:["eps_1","eps_3"],2008984849:["eps_1"],
              3309603529:["eps_2"],4523473849:["eps_1","eps_2"]}[int(data["radicand"])]
    expected = 1 if data["radicand"]==4523473849 else -1
    targets = [positive(basis,i) for i,v in enumerate(basis) if v["label"] in labels]
    assert all(R.support(t,S) for _,v in targets for t in v)
    total = [[1]*4 for _ in targets]
    minimum = 10**9
    for row in b["local_rows"]:
        p = ZZ(row["p"])
        v2 = ZZ(2).valuation(p)
        z = [QQ(t) for t in row["coordinates"]]
        j = row["hensel_variable"]
        assert z[row["fixed_affine_coordinate"]]==1 and j!=row["fixed_affine_coordinate"]
        assert all(t.valuation(p)>=0 for t in z)
        d = F.derivative(G.R.gen(j))(*z).valuation(p)
        e = F(*z).valuation(p)
        assert e>2*d
        radius = e-d
        i = row["odd_pivot"]
        rt = QQ(row["odd_root_approximation"])
        vr = rt.valuation(p)
        n = vector(QQ,[N[a,i](*z) for a in range(6)])
        precision = radius-ZZ(den).valuation(p)
        loss = min(precision,(n[i]-rt**2).valuation(p))-2*vr
        assert loss>2*v2
        yy = n/rt
        dy = [min(precision-vr,y.valuation(p)+loss-v2) for y in yy]
        for h in range(4):
            values = [[1,1] for _ in targets]
            for k in range(4):
                f,v,_,_,_ = V[k,h]
                U,w = f(*z),v*yy
                error = min([radius-ZZ(f.denominator()).valuation(p)]+
                            [c.valuation(p)+a for c,a in zip(v,dy) if c])
                for sign,m in enumerate([U+w,U-w]):
                    gap = error-m.valuation(p)-2*v2
                    assert gap>0,(p,h,k,sign,gap)
                    minimum = min(minimum,gap)
                    for a,(_,chars) in enumerate(targets):
                        values[a][sign] *= hilbert_symbol(m,chars[k],p)
            for a,(u,v) in enumerate(values):
                assert u==v
                total[a][h] *= u
    print("replayed",len(S),"finite places, minimum margin",minimum)
    for (mask,_),label,totals in zip(targets,labels,total,strict=True):
        assert totals==[expected]*4==[row[label] for row in b["global_products"]]
        print(label,"positive-character mask",mask,"global signs",totals)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    path = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("twist.json")
    verify(json.loads(path.read_text()))
