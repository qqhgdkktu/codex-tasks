"""Eliminate four consecutive poles in the heptagon. The remaining five
words are tested for a limitation of fixed, monomial-normalized precision.
"""
from itertools import product, combinations
from math import prod
from collections import defaultdict
from sage.all import QQ, PolynomialRing
from ternary import require, constraints


def windows():
    for k in range(7):
        ix = [(k+j)%7 for j in range(5)]
        yield ([(1,[i,i]) for i in ix]+[(-2,list(t)) for t in combinations(ix,2)]
               +[(1,ix*2)]+[(-2,ix+[i]) for i in ix]+[(-4,[])]
               +[(-4,list(t)) for t in combinations(ix,4)])


def at_weight(v,row):
    terms = [(sum(v[j] for j in t),c,t) for c,t in row]
    lo = min(w for w,c,t in terms)
    return [(w-lo,c,t) for w,c,t in terms]


def series():
    # q=3^a, g=q*x6. In this calculation letters v,w are correction
    # variables, not valuations. Every denominator is a power of 2 or g.
    R = PolynomialRing(QQ, "g,v,j,w,l,m,n,q")
    g,v,j,w,l,m,n,q = R.gens()
    units = [2/g**2+q*v,-3/(4*g)+q*j,-2/g**2+q*w,
             g+q*l,g+q*m,g+q*n,g]
    weights = (2,1,2,-1,-1,-1,-1)
    eqs = list(constraints())
    for i,order,expected in [(6,1,m+n+1-4*g*g*j), (12,1,l+m+n-1-4*g*g*j),
                             (8,1,l+n), (7,2,1-n*n), (10,1,m-2*l),
                             (3,1,2*g**3*(g**3*(w-v)-2*(l+m+n)))]:
        row = eqs[i]
        offset = min(sum(weights[j] for j in t) for c,t in row)
        require(offset == (-4 if i==3 else -2 if i==7 else -1),i,offset)
        lhs = sum(c*q**e*prod(units[j] for j in t)
                  for e,c,t in at_weight(weights,row))
        rem = R.fraction_field()(lhs-q**order*expected)
        require(rem.numerator() % q**(order+1) == 0)
        denom = rem.denominator()
        require(len(denom.dict())==1 and denom==denom.lc()*g**denom.degree(g))
        require(all(c.valuation(3)>=0 for c in rem.numerator().dict().values()))
        require(denom.lc().valuation(3)==0)
    def initial(index,degree):
        raw = sum(c*q**e*prod(units[j] for j in t)
                  for e,c,t in at_weight(weights,eqs[index]))
        return raw.numerator().coefficient({q:degree})/raw.denominator()
    require(g*(initial(12,2)-initial(6,2)) == g**3*(w-v)/2
            -4*g**2*j*(l+m-n-6)+3*l*m-4*l-7*m-7*n)
    require(initial(8,2) == 3/(2*g))
    require(initial(7,3) == 4*g*j-3*n/(2*g))
    print("Leading and next coefficients at the consecutive poles checked.")


def lifts():
    # With a=1, use x1=9*y1 and allow y1=0 modulo 3. This includes b>2.
    # Work with the 14 Vieta equations, without additional square constraints.
    v = [2,2,2,-1,-1,-1,-1]
    polys = [[(c*3**e,t) for e,c,t in at_weight(v,p) if e<4]
             for p in constraints()]

    def values(x):
        return tuple(sum(c*prod(x[j] for j in t) for c,t in p) for p in polys)

    for sign in (-1,0,1):
        # The reversal has fixed x0/9 = +2/g^2 modulo 3.
        s = (-1,sign,1,1,1,1,1)
        require(all(a%3==0 for a in values(s)))
        jac = [[sum(c*prod(s[j] for k,j in enumerate(t) if k!=index)
                    for c,t in p for index,letter in enumerate(t) if letter==i)%3
                for i in range(7)] for p in polys]
        table = defaultdict(list)
        for t in product(range(3),repeat=7):
            table[tuple((-sum(a*b for a,b in zip(t,row)))%3 for row in jac)].append(t)
        keep,counts = [s],[]
        for k in (1,2,3):
            m = 3**k
            next_level = []
            for x in keep:
                err = tuple((a//m)%3 for a in values(x))
                for t in table.get(err,[]):
                    z = tuple(a+m*b for a,b in zip(x,t))
                    if k==1 and any((z[j]-z[i])%9==0 for i,j in [(3,5),(4,6)]):
                        continue
                    require(all(a%(3*m)==0 for a in values(z)))
                    next_level.append(z)
            keep = next_level
            counts.append(len(keep))
        require(not keep)
        print("x1/9 residue",sign,"survivors mod 9,27,81",counts)


controls = [
    ((2,-2,2,-2,2,-2,0),(-1,1,-1,1,-1,1,1)),
    ((2,2,-2,3,-2,0,-2),(-1,-1,1,-2,1,1,1)),
    ((1,1,-1,1,-1,1,-1),(-1,-1,1,-1,1,-1,1)),
    ((1,-1,1,-1,1,-1,-1),(-1,1,-1,1,-1,1,1)),
    ((3,3,-3,5,-3,-1,-3),(-1,-1,1,-2,1,1,1))
]


def boundary():
    for v,s in controls:
        for i,j in combinations(range(7),2):
            if v[i]+v[j]<0:
                require(s[i]*s[j]%3==1)
            if v[i]+v[j]==0:
                require({s[i],s[j]}=={-1,1})
        for row in list(constraints())+list(windows()):
            require(sum(c*prod(s[j] for j in t)
                        for e,c,t in at_weight(v,row) if e==0)==0)
        print("Exact least-weight cancellations",v)


if __name__=="__main__":
    series()
    lifts()
    boundary()
    print("PASS. Four consecutive poles excluded. Exact heptagons undecided.")
