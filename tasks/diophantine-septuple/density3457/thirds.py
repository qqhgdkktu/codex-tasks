"""Two finite reduction certificates for the affine action on thirds of P."""
from itertools import product
from math import prod

if not __debug__:
    raise SystemExit("Assertions required")

# In k = F_97[t]/(t^3-2), encode elements in the order (1,t,t^2).
p=97
assert pow(2,32,p)!=1
def elt(x):
    return (x%p,0,0) if isinstance(x,int) else x

def add(x,y):
    return tuple((a+b)%p for a,b in zip(elt(x),elt(y)))

def sub(x,y):
    return tuple((a-b)%p for a,b in zip(elt(x),elt(y)))

def mul(x,y):
    a,b,c=elt(x)
    u,v,w=elt(y)
    return ( (a*u+2*(b*w+c*v))%p, (a*v+b*u+2*c*w)%p, (a*w+b*v+c*u)%p )

def power(x,n):
    if n==0:
        return elt(1)
    t=power(mul(x,x),n//2)
    return mul(x,t) if n%2 else t

def check(R):
    if R is not None:
        x,y=R
        assert mul(y,y)==mul(mul(add(x,2673),sub(x,972)),sub(x,1100))
    return R

def plus(R,T):
    if R is None or T is None:
        return R or T
    x,y=R
    a,b=T
    if a==x:
        if add(y,b)==elt(0):
            return None
        u=sub(add(mul(3,mul(x,x)),mul(1202,x)),4469256)
        v=mul(2,y)
    else:
        u,v=sub(y,b),sub(x,a)
    m=mul(u,power(v,p**3-2))
    assert mul(m,v)==u
    xx=sub(sub(sub(mul(m,m),601),x),a)
    return check((xx,sub(mul(m,sub(x,xx)),y)))

def main():
    size13=1+sum((y*y-prod(x-r for r in (-2673,972,1100)))%13==0
                 for x,y in product(range(13),repeat=2))
    assert size13==12
    R=check(((21,2,13),(30,86,24)))
    P=check((elt(0),elt(53460)))
    S=check((elt(1296),elt(15876)))
    T=check((elt(8),elt(20)))
    assert plus(plus(R,R),R)==P
    assert plus(R,T)==tuple(power(b,p) for b in R)
    assert plus(plus(T,T),T) is None and T[0]!=S[0]
    group=list(product(range(3),repeat=3))
    fixed=[(u,a,b) for u,a,b in group if any((u*y+a)%3==b==0 for y in range(3))]
    assert len(fixed)==7
    print("Thirds: #E(F_13) =",size13,"Frob_97(R)-R = (8,20). Fixed-point elements:",len(fixed),"/",len(group))
    return fixed
if __name__=="__main__":
    main()
