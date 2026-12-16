from cover import check,GAP,QB
from fractions import Fraction as Q
if not __debug__:raise SystemExit('enable assertions')
if __name__=='__main__':
    print('q',QB,'uniform spectral gap',GAP,flush=True)
    stats=[check(n,GAP) for n in range(1,7)]
    print('TOTAL',*map(sum,zip(*stats)))
    assert QB<Q(221392,10**6)
    for n,r in [(5,41000),(6,97000)]:
        assert Q(9,52)**n * GAP**2 > Q(1,r**2)
        print('n',n,'guaranteed radius 1/'+str(r))
    print('GAP PASS')
