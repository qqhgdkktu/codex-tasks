"""Cross-check every product certificate and a sample of the torsion theorem."""
from cypari2 import Pari
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
from spacing import read_pairs

if not __debug__:
    raise RuntimeError('Assertions required')
p = Pari()
p.allocatemem(128*1024*1024,512*1024*1024,silent=True)


def classify(z,w):
    if z+w == 1 or abs(z-w) == 1:
        return 3
    if z*z+w*w == 1 or abs(z*z-w*w) == 1:
        return 4
    return 0


def order(z,w):
    u,v = 1/z**2-1,1/w**2-1
    E = p.ellinit([0,p(str(u+v)),0,p(str(u*v)),0])
    P = [1,p(str(1/(z*w)))]
    assert p.ellisoncurve(E,P)
    return int(p.ellorder(E,P))


def sample(limit=12):
    values = sorted({Q(a,b) for a in range(1,limit+1) for b in range(1,limit+1) if a!=b})
    outcomes = Counter()
    for z,w in combinations(values,2):
        k = classify(z,w)
        assert k==order(z,w), (z,w,k)
        if k:
            assert z.denominator==w.denominator
        outcomes[k]+=1
    print('Torsion sample:',len(values),'parameters,',dict(outcomes),flush=True)


def check():
    print('PARI',p.version(),flush=True)
    sample()
    orders = Counter()
    for i,(a,b) in enumerate(read_pairs(),1):
        E = p.ellinit([0,a+b,0,a*b,0])
        t = int(p.elltors(E)[0])
        assert t==(8 if (a,b)==(4,9) else 4)
        r = p.ellrank(E)
        assert int(r[0])==int(r[1])==0,(a,b,r)
        orders[t]+=1
        if not i%5000:
            print(i,dict(orders),flush=True)
    print('Rank zero, torsion by order:',dict(orders),flush=True)


if __name__ == '__main__':
    check()
