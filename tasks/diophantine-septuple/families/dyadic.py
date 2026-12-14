"""Six additional lifts. Input: the modulus and classes of verify.py."""
from fractions import Fraction
from itertools import product
from arithmetic import BASIS, BOUNDARY, add, linear, mul, passes, chart
from verify import FINAL_MODULUS as M, reductions

steps=[
 (4,[859,1321,1693,2711,2777,3343,79,1319,2459]),
 (4,[383,607,1427,2459,7541,9749,24077,127,2803,4673,7459]),
 (4,[2803,11827,13187,14669,59077,5701,11681,29191,34031,57859]),
 (4,[5701,14939,15287,29191,34031,57947,6719,21419,34693,64271,120121]),
 (4,[11311,21419,42193,119993,125921,26633,26647,26737,97463]),
 (8,[4127,6053,12251,20347,26633,36527,86249,89759,122753])]

N_FINAL = 64*M


def reject_odd(N, q, primes):
    # Forbid exactly the shifts contradicting the proposed extra factor 2.
    odd = tuple(w for w in product(range(q),repeat=3) if any(i%2 for i in w))
    tests = []
    for p in primes:
        tests.append((p, [mul(X,N,p) for X in reductions(p,q*N)]))
    for b in BOUNDARY:
        live = set(odd)
        for p, gens in tests:
            start = linear(b,p)
            assert passes(start,p)
            for w in tuple(live):
                W = start
                for X,j in zip(gens,w,strict=True):
                    W = add(W,mul(X,j,p),p)
                if not passes(W,p):
                    live.remove(w)
        assert not live, (N,q,b,live)
    print(f'N/M={N//M}, q={q}, {len(odd)*len(BOUNDARY)} odd shifts eliminated.')


def depth(x):
    return ((x.numerator&-x.numerator).bit_length()
            -(x.denominator&-x.denominator).bit_length())


def verify_extra():
    N=M
    for q,primes in steps:
        assert q in (4,8)
        reject_odd(N,q,primes)
        N*=2
    assert len({p for _,ps in steps for p in ps})==52
    assert N==N_FINAL and depth(N)==10
    assert (N-2)**2-38 > 16*10**115
    assert 4*10**115-5 > 10**115
    H=linear((-1,-1,1))
    assert H==(Fraction(-624,25),Fraction(8424,125))
    assert 5*H[1]-24*H[0]-936==5*H[1]+51*H[0]+936==0
    for P,d in zip(BASIS,(2,2,3),strict=True):
        x,y=mul(P,4)
        assert depth(x)==-2*d and depth(y)==-3*d
    assert {b for b in BOUNDARY if Fraction(*chart(linear(b)))**2==1}=={(0,0,0),(-1,-1,1)}
    assert N%77==0
    reductions(283,77)
    print(f'N={N}. Formal depths 2,2,3. Reduction mod 283 verified.')
    print('Together with verify.py, both H(u) and H(x_2) must exceed 10^(10^115).')


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify_extra()
