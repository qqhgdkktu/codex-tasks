"""Two isogeny descents over Q(sqrt(22)). No external packages."""
from itertools import product

if not __debug__:
    raise SystemExit("Assertions required")

# Integers a+b sqrt(22)
def plus(x,y):
    return x[0]+y[0],x[1]+y[1]

def times(x,y):
    a,b=x
    c,d=y
    return a*c+22*b*d,a*d+b*c

def square(x):
    return times(x,x)

def norm(x):
    a,b=x
    return a*a-22*b*b

def divide(x,y):
    a,b=times(x,(y[0],-y[1]))
    q=norm(y)
    assert q and a%q==b%q==0
    return a//q,b//q

one=(1,0)
unit=(197,42)
A=(-55,10)
B=(-475,100)
dualA=times((-2,0),A)
dualB=plus(square(A),times((-4,0),B))

def use_mod(a,b,ds,p,k,sign=0):
    m=p**k
    if p==3:
        # Split. Take one of the two projections to Z/3^k.
        root,=[r for r in range(sign%3,m,3) if (r*r-22)%m==0]
        def mod(z):
            return (z[0]+z[1]*root)%m
        inputs=((i,0) for i in range(m))
    else:
        def mod(z):
            return z[0]%m,z[1]%m
        inputs=product(range(m),repeat=2)
    squares=[square(z) for z in inputs]
    target={mod(z) for z in squares}
    def ok(d):
        h=divide(b,d)
        for t in squares:
            # At least one of the homogeneous coordinates is a unit.
            if (mod(plus(times(plus(times(d,t),a),t),h)) in target or
                mod(plus(times(plus(times(h,t),a),t),d)) in target):
                return True
        return False
    return [d for d in ds if ok(d)]

def bound(a,b,dual):
    gens=[(-1,0),unit,(-5,-1),(5,0)]
    if dual:
        gens.append((-5,1))
    ds=[one]
    for g in gens:
        ds += [times(d,g) for d in ds]
    sizes = [len(ds)]
    if dual:
        # The discriminant of the quadratic factor is 16B, negative
        # at both real embeddings. Its x-coordinate must be positive.
        assert B[0]<0 and norm(B)>0
        ds=[d for d in ds if d[0]>0 and norm(d)>0]
    sizes.append(len(ds))
    for p,k,s in [(3,5,1),(3,5,-1),(5,2,0),(2,5,0)]:
        ds=use_mod(a,b,ds,p,k,s)
        sizes.append(len(ds))
    assert len(ds)==2
    print(a,b,sizes,ds)
    return ds

def main():
    assert norm(unit)==1 and norm((14,3))==-2
    assert norm((-5,-1))==norm((-5,1))==3
    assert norm(B)==3**2*5**4 and (B[0]-B[1])%3!=0
    assert dualB==times((-15,0),B)
    assert bound(A,B,False)==[one,(-197,-42)]
    assert bound(dualA,dualB,True)==[one,(2955,630)]
    # At split primes of good reduction the gcd kills all odd torsion.
    for p,expected in [(13,[12,16]),(29,[24,24])]:
        orders=[]
        for r in range(p):
            if (r*r-22)%p:
                continue
            a,b=(sum((x,y*r))%p for x,y in (A,B))
            assert b*(a*a-4*b)%p
            orders.append(1+sum((y*y-x*(x*x+a*x+b))%p==0
                                for x in range(p) for y in range(p)))
        assert sorted(orders)==expected
        print(p,orders)

if __name__=="__main__":
    main()
