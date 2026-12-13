"""Check the two rational maps and all exceptional fibers of the hexagon.
The elliptic descent argument is given in the paper. These tests recheck
its congruences, point counts and coordinate identities by exact arithmetic.
"""
from pathlib import Path
from sage.all import QQ, PolynomialRing, gcd, prod
from models import R,h,u,P,X,f,A,Q,T,require,num
from eliminate import roots

here = Path(__file__).parent


def read_curves():
    result = []
    for line in (here/"curves.txt").read_text().splitlines():
        if line.startswith("#"):
            continue
        if line.startswith("curve"):
            result.append(R.zero())
        else:
            i,j,c = map(int,line.split())
            result[-1] += c*h**i*u**j
    require(len(result)==2)
    return result


def read_maps():
    maps = {}
    seen = set()
    for line in (here/"maps.txt").read_text().splitlines():
        if line.startswith("#"):
            continue
        i,j,a,b,c = map(int,line.split())
        require((i,j,a,b) not in seen and c)
        seen.add((i,j,a,b))
        maps[i,j] = maps.get((i,j),R.zero())+c*h**a*u**b
    return maps


def descent():
    for a,b,d,m in [(30,-31,-1,16),(9,864,2,81),(-18,-3375,-1,81),
                    (-18,-3375,3,16),(-18,-3375,5,81)]:
        require(b%d == 0)
        squares = {j*j%m for j in range(m)}
        for j in range(m):
            # One of the two coprime variables is a unit. Scale it to 1.
            for c,e in [(d,b//d),(b//d,d)]:
                require((c*j**4+a*j*j+e)%m not in squares)
        print("descent",a,b,d,"obstruction mod",m)
    for a,b,p,n in [(-15,64,3,4),(-15,64,5,8),(9,864,7,6),(9,864,11,18)]:
        require((b*(a*a-4*b))%p != 0)
        require(n == 1+sum((x**3+a*x*x+b*x-y*y)%p==0
                           for x in range(p) for y in range(p)))
        print("good reduction",a,b,p,n)
    require(8**3-15*8**2+64*8 == 8**2)
    x = PolynomialRing(QQ,"x").gen()
    cubic = x**3+1728*x-20736
    require(3*x**4+36*x**3+6*864*x*x-864**2 == 3*(x+12)*cubic)
    require(cubic(11)<0<cubic(12) and (-12)**3+9*144-864*12<0)


def first(F, g, t):
    def D(w):
        return w.derivative(h)*F.derivative(u)-w.derivative(u)*F.derivative(h)
    B = [64,-288,468,-324,85,-6,1]
    require(((g*D(t)-t*D(g))**2-sum(B[i]*t**i*g**(6-i) for i in range(7)))%F==0)
    s = PolynomialRing(QQ,"s").gen()
    sextic = sum(c*s**j for j,c in enumerate(B))
    require(sextic == (s-1)*(s-2)*(s**4-3*s**3+74*s**2-96*s+32))
    v = 2*(s-1)/(s-2)
    Y2 = 4*sextic/(s-2)**6
    require(Y2 == v*(16*v**4-79*v**3+130*v*v-79*v+16))
    w = v+1/v
    x = 16*(w-2)
    require(256*Y2*(v-1)**2/v**4 == x*(x*x-15*x+64))
    require(x == 8*s*s/((s-2)*(s-1)))
    require((x-8)*(s-2)*(s-1) == 8*(3*s-2))
    return [g,t,g-t,2*g-t,2*g-3*t]


def second(F, a, b, d):
    r,s,l,k = PolynomialRing(QQ,"r,s,l,k").gens()
    def H(r,s):
        return r**3*s**3-r**3*s+8*r*r*s*s-r*s**3+33*r*s+24
    # r=(a-b)/(a+b), s=d/a, with denominators treated separately.
    lhs = (a-b)**3*d**3-(a-b)**3*d*a*a+8*(a-b)**2*(a+b)*d*d*a
    lhs += -(a-b)*(a+b)**2*d**3+33*(a-b)*(a+b)**2*d*a*a+24*(a+b)**3*a**3
    require(lhs%F==0)
    require(H(r,r)==r**6+6*r**4+33*r**2+24)
    def quad(L,b0,c0):
        return L*(L*L-1)*b0*b0-3*(L*L-1)*b0*c0+24*L**3*c0*c0
    L = (r*s+3)/(r-s)
    require((r-s)**3*quad(L,r*(r*r-9),r*r-1) == H(r,s)*(r*r+3)**3)
    D2 = -3*(l*l-1)*(32*l**4-3*l*l+3)
    require((2*l*(l*l-1)*k-3*(l*l-1))**2-D2 ==
            4*l*(l*l-1)*quad(l,k,1))
    x = 9*(1/l**2-1)
    require(81*D2/l**6 == x*(x*x+9*x+864))
    return [a,b,a+b,a-b,a+2*b,2*a+b]


def fibers(F,conditions,var):
    other = h if var==u else u
    points = set()
    for g in conditions:
        res = F.resultant(g,var)
        for t in roots(res):
            z = gcd(F.subs({other:t}),g.subs({other:t}))
            for v in roots(z):
                points.add((t,v) if var==u else (v,t))
    return points


def main():
    descent()
    maps = read_maps()
    c0,c1 = read_curves()
    coords = [(c0,first(c0,maps[0,0],maps[0,1])),
              (c1,second(c1,maps[1,0],maps[1,1],maps[1,3]))]
    require(num(A-f)%(h*u-u+2)==0 and num(f*f-f*T+X*Q)%(u-1)==0)
    for F,conditions in coords:
        points = fibers(F,conditions,u)
        require(points == fibers(F,conditions,h))
        print("bidegree",F.degrees()[1:],"candidates",sorted(points))
        for y,t in points:
            require(y*(y+1)*t*(y+t)*(y*t-t+2)*(t-1)==0)
    print("PASS. No candidate survives the nonzero and distinctness conditions.")


if __name__=="__main__":
    main()
