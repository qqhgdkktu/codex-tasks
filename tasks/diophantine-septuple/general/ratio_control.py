"""Verify the repeated square-class rank condition on two antipodal sextuples."""
from data import fixture,require,root,edges
from factors import values
from factors import Q,columns,bits,primes
from itertools import combinations
def check(xs):
    b=xs[0]
    require(xs[1]==-1/b and not edges(xs),'input')
    marks=[Q(1)]+[(b-x)/(b*(1+b*x)) for x in xs[2:]]
    U=sorted(map(root,marks))
    require(all(U) and len(set(U))==5,'labels')
    T=1/b**2
    for s,t in combinations(U,2):
        u,v=s*s,t*t
        e=(Q(0),-u,-v)
        pts=set()
        cls=set()
        for w in set(marks)-{u,v}:
            x=T/w
            y=root(x*(x+u)*(x+v))
            require(y is not None,'point')
            for z in {y,-y}:
                pts.add((x,z))
                col=columns(e,(x,z))
                require(root(col[0]) and root(col[1]/(1+T)) and root(col[2]/(1+T)),'classes')
                cls.add(bits(col,primes(127)))
        require(len(pts)>=5 and len(cls)==1,'cardinality')
    print('positive square roots',list(map(str,U)),'checked 10 pairs')
if __name__=='__main__':check(values);check(fixture('antipodal-six'))
