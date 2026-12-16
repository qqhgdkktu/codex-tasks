"""Independent exact check of the selection rules, including omitted sectors."""
from itertools import product, permutations
from collections import Counter
if not __debug__:raise SystemExit('Enable assertions')
from replay import reps

def charge(word,k):
    bits=[(word>>(5-k+j))&1 for j in range(k)]
    return tuple(b-bits[-1] for b in bits[:-1])

def diff(i,j,k):
    return tuple(a-b for a,b in zip(charge(i,k),charge(j,k)))

def projected_ids(k,m):
    if k==2:
        ids=[*range(8),*range(24,32),*range(8,24)]
        def sign(a):return (a>=16)-2*(a>=24)
        return {(ids[i],ids[j]) for i,j in product(range(32),repeat=2) if sign(i)-sign(j)==m}
    order=[0,7,1,2,4,3,5,6]
    groups={0:[*range(4),*range(28,32)]}
    for l in order[2:]:groups[l]=list(range(l*4,l*4+4))
    return {(i,j) for a,b in product(groups,repeat=2)
            if (a==(m|b) and (b&m)==0) or (b==((7^m)|a) and (a&(7^m))==0)
            for i,j in product(groups[a],groups[b])}

def check(k,ms,sizes):
    outids=list(product(range(32),repeat=2))
    n=2**(5-k)
    for m,expected in zip(ms,sizes):
        selected={(i,j) for i,j in outids if diff(i,j,k)==charge(m*n,k)}
        assert selected==projected_ids(k,m)
        assert len(selected)==expected
    for v in range(32):
        high=v//n
        representative=next(j for j in ms if (j.bit_count()==high.bit_count() or
                            (j==0 and high==2**k-1)))
        assert charge(v,k) in {charge(representative*n,k)} or any(
            charge(v,k)==charge(n*sum(1<<p[i] for i in range(k) if (representative>>i)&1),k)
            for p in permutations(range(k)))
    transitions=0
    for num,S in reps.items():
        if (num==0)!=(k==3):continue
        for b in S:
            assert charge(b,k)==(0,)*(k-1)
            for a,i in outids:
                if ((a^b)&(a^i))==0:
                    j=i^a^b
                    assert diff(i,j,k)==charge(a,k)
                    transitions+=1
    print('PASS high bits',k,'sizes',sizes,'transitions',transitions)

def parity_corner():
    for num,mask in [(77,7),(78,15)]:
        S=reps[num]
        assert all((s&mask).bit_count()%2==0 for s in S)
        for m in [0,1]:
            ids=projected_ids(2,m)-{(0,0)}
            counts=Counter(((a^b)&mask).bit_count()%2 for a,b in ids)
            assert counts==({0:191,1:192} if m==0 else {0:128,1:128})
        assert {(a>>3,b>>3) for a,b in projected_ids(2,0) if a>>3!=b>>3}=={(0,3),(3,0)}
    print('PASS corner masks and sizes')

def sort_symmetries():
    for num,S in reps.items():
        a=S[-1]-24
        swaps=[]
        if num==0:swaps=[(0,1)]
        if num in [2,3,4]:swaps={1:[(1,2)],3:[(0,1)],7:[(0,1),(1,2)]}[a]
        if num in [9,11,12,14]:swaps=[(0,1)]
        if num in [77,78]:swaps=[(0,1),(1,2)]
        for p,q in swaps:
            def flip(i):
                return i^((1<<p)|(1<<q)) if ((i>>p)^(i>>q))&1 else i
            assert set(map(flip,S))==set(S)
        if num:
            det=sum((-1)**(sum(i>j for l,i in enumerate(p) for j in p[l+1:]))*
                    (((S[1]>>p[0])&1)*((S[2]>>p[1])&1)*((S[3]>>p[2])&1))
                    for p in permutations(range(3)))
            assert abs(det)==(2 if num in [77,78] else 1)
    print('PASS phase ranks and permutations')
if __name__=='__main__':
    check(2,[0,1],[384,256])
    check(3,[0,1,3],[160,96,96])
    parity_corner()
    sort_symmetries()
