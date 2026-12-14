"""Find extenders from only a triple via quartic searches in rational slope charts."""
from graphs import *
from cypari2 import Pari

def ratio_height(x):return int(max(abs(x.numerator),x.denominator))

def h(a,b,z):
    r=root(1+a*z);s=root(1+b*z)
    return min(ratio_height((t-1)/(u-1)) for t in (s,-s) for u in (r,-r))

def best_order(v,bad,overlap=False):
    # Explicitly calibrated using all entries, including the omitted ones.
    return min((max(h(v[i],v[j],v[z]) for z in range(len(v)) if z not in (i,j,k)),
                  i,j,k) for i,j in itertools.combinations(range(len(v)),2) for k in range(len(v))
                  if k not in (i,j) and all(t not in bad for t in (i,j,k))
                  and (not overlap or count_good(Curve((v[i],v[j],v[k])),
                          tuple(v[r] for r in range(len(v)) if r not in (i,j,k)))>=2))

def quartic(pari,T,H):
    a,b,c=T
    D=math.lcm(*(int(x.denominator) for x in T))
    A,B,C=[int(x*D) for x in T]
    coeff=[A*A,-4*A*C,4*(A+B)*C-2*A*B,-4*B*C,B*B]
    F=pari.Pol(coeff)
    assert pari.poldisc(F)!=0
    slopes=sorted(set(Q(str(row[0])) for row in pari.hyperellratpoints(F,[H,H])))
    vs={}
    for t in slopes:
        m,n=t.numerator,t.denominator
        d=B*n*n-A*m*m
        if not d:continue
        z=Q(4*D*m*n*(n-m)*(A*m-B*n),d*d)
        assert all(edge(z,x) for x in T)
        if z!=0 and z not in T:
            vs.setdefault(z,[]).append(t)
    return vs
