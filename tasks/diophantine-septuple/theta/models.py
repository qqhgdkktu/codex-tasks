"""From complementary regular quintuple equations to three coordinates.

Physical x,x' have product P, physical y,y' have product Q. All capital
singletons and pair sums, and f, are scaled by m=aP. X=m^2.
"""
from itertools import combinations
from sage.all import QQ, PolynomialRing, prod

R = PolynomialRing(QQ, names="P,h,u")
P, h, u = R.gens()
K = R.fraction_field()


def require(ok, *args):
    if not ok:
        raise ArithmeticError(args)


def num(v):
    return R(K(v).numerator())


def den(v):
    return R(K(v).denominator())


def elementary(xs, j):
    return sum(prod(t) for t in combinations(xs, j))


def unscaled_checks():
    a, b, c, t, z = PolynomialRing(QQ, names="a,b,c,t,z").gens()
    d, s, q = a*b*c, a+b+c, a*b+b*c+a*c
    U, V, C = 1+a*b, 1+a*c, 1+b*c
    pi, k = U*V*C, 2*d+s
    entries = [a,b,c,t,z]
    E = [elementary(entries,j) for j in range(6)]
    require((E[1]-E[5])**2-4*(1+E[2]+E[4])
            == (d*t*z+k-t-z)**2-4*pi*(1+t*z))
    e = [elementary(entries[:4],j) for j in range(5)]
    alpha = (1-e[4])**2
    beta = 2*e[1]*(1-e[4])-4*(e[1]+e[3])
    gamma = e[1]**2-4*(1+e[2]+e[4])
    require(beta**2-4*alpha*gamma ==
            16*prod(1+i*j for i,j in combinations(entries[:4],2)))
    D = d*d*(s*s-4*q-12)-6*d*s-4*q-3
    require(D == (d*k-1)**2-4*pi*(1+d*d))
    require(D == (U*V-C*(U+V))**2-4*U*V*C**2)
    require(D.coefficient({c:4}) == (a*b)**2)
    require(D.coefficient({c:3}) == -2*(a+b)*(a*b)**2)


C = 1+P
lam = -(1+h)/P
X = C*h*h-1
A = X/P
S = P*(C*(lam*lam-2*lam)-2)
f = 1+2*lam*C/u
k0 = 2*X+A+S
Q = (1+C*(2*h*u+u*u))/X
T = 2+C*u*u-2*C*(P+h+1)*u/P
ds, dt = S*S-4*X*P, T*T-4*X*Q
Z = ((S-T)**2-4*X*C*(1+Q))/(A*(1-P*Q)**2)


def chart_checks():
    unscaled_checks()
    require(X == P*(1+C*(P*lam**2+2*lam)))
    require(X*Q*(f-1)**2 == (k0-f)**2-4*X*C**3*lam**2)
    require(T == (X*Q-1)*f+2*k0)
    require(X*(1+Q) == C*(h+u)**2)
    require(A-f == C*(h+1)*(h*u-u+2)/(P*u))
    # A and Z are the two regular fifths of (x,x',y,y').
    def window(v):
        return (S+T+(1-P*Q)*v)**2-4*(X*(1+P)*(1+Q)+S*T+
                                      (S+T+P*T+Q*S)*v)
    require(window(A) == 0 and window(Z) == 0)


def base_conditions():
    """Valid in every case below, including the adjacent leaves."""
    values = [P,C,X,h,h+1,u,h+u,f,Q,ds,dt,A-f]
    for v in (A,f):
        values.extend([v*v-v*S+X*P,v*v-v*T+X*Q])
    return values


def distinct(z, M=X, a=A, w=f, s=S, p=P, t=T, q=Q):
    return [z,z-a,z-w,z*z-z*s+M*p,z*z-z*t+M*q]


def standard_conditions():
    return base_conditions()+[1-P*Q]+distinct(Z)


def star(z):
    """Second star, outside triple z,y,y', neighbours f,x,x'."""
    n, s, q = z*Q, z+T, z*T+Q*X
    return (n*n*P*f-X*(S+f-4*n-2*s),
            n*n*(s*s-4*q-12*X)-6*n*s*X-4*q*X-3*X**2)


def adjacent():
    """D and two equations Ci*z=Ri for the unknown scaled vertex."""
    n = A*Q
    C2 = n**2*P-X
    R2 = X*(S-4*n-2*(A+T))
    C1 = n*n*S-2*n*X
    R1 = 2*n*(S+A+T)*X+(4*A*T+4*Q*X+3*X)*X-n*n*P*X
    D = star(A)[1]
    require(C1*R2-C2*R1 == -X*D)
    return D, [(C2,R2),(C1,R1)]


def one(M,s,p,z,w,t,q):
    """R5 on z,w,a pair (s,p) and one root of Y^2-tY+Mq.
    Return the product over both roots, each R5 multiplied by m^10.
    """
    e1 = z+w+s
    e2 = z*w+(z+w)*s+M*p
    e3 = z*w*s+(z+w)*M*p
    e4 = z*w*M*p
    a = (M**2-e4)**2
    b = -2*M**2*e1*(M**2+e4)-4*M**3*e3
    c = M**4*e1**2-4*M**3*(M**2+M*e2+e4)
    j, k = b+a*t, c-M*q*a
    return k*k+j*k*t+M*q*j*j


def singles(z, M=X, w=f, s=S, p=P, t=T, q=Q):
    return [one(M,t,q,z,w,s,p),one(M,s,p,z,w,t,q)]


def cross():
    """W and four reduced coefficients of 4*m^10 R5(A,Z,f,x,y).
    The scaled entries x=(S+r)/2, y=(T+t)/2 have r^2=ds,t^2=dt.
    """
    b = A*Z*f
    k = 2*b+X*(A+Z+f)
    pi = (X+A*Z)*(X+A*f)*(X+Z*f)
    W = (b*X*Q+X*k-X**2*T)**2-4*X**2*pi*(1+Q)
    # First reduce with x^2=Sx-XP, y^2=Ty-XQ.
    v00 = X**2*(b*b*P*Q+k*k-X**3*(P+Q)-4*pi)
    v01 = -b*b*P*X*T+2*b*X**3*P+X**4*T-2*X**3*k
    v10 = -b*b*Q*X*S+2*b*X**3*Q+X**4*S-2*X**3*k
    v11 = b*b*S*T-2*b*X**2*(T+S)+2*b*X*k+2*X**4-4*pi*X
    c,e,g,a = 4*v00+2*v01*T+2*v10*S+v11*S*T,2*v10+v11*T,2*v01+v11*S,v11
    # r,t replaced by P*r,P*t. Common multiple clears all denominators.
    scale = u**2*P**10*(2*P*h*u+P*u*u-h*h+1)**4
    c,e,g,a = [R(scale*v) for v in (c,e/P,g/P,a/P**2)]
    d,j = R(P**2*ds), R(P**2*dt)
    N = (c*c+a*a*d*j-e*e*d-g*g*j)**2-4*(c*a-e*g)**2*d*j
    return W, N, c*g-a*e*d, scale


def fourth_leaf():
    w = S+f+T-2*A
    return w*w-3*S*w+9*X*P
