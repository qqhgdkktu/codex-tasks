"""Symbolic cross-checks for the local obstruction. Run with SageMath."""
from itertools import combinations as choose, product
from sage.all import QQ, PolynomialRing, prod
from partition import check, vieta, double_fifth
from bases import regular


def sym(X, j):
    return sum(prod(t) for t in choose(X, j))


def reg(X):
    return (sum(X)-sym(X, 5))**2-4*(1+sym(X, 2)+sym(X, 4))


def rows(X):
    for i in range(7):
        a, b = X[i-1], X[(i+1) % 7]
        q = [X[(i+j) % 7] for j in range(2, 6)]
        s, t, u, d = (sym(q, j) for j in range(1, 5))
        yield (a+b)*(1-d)**2-2*s*(1+d)-4*u
        yield a*b*(1-d)**2-s**2+4*(1+t+d)


def value(X, row):
    return sum(c*prod(X[j] for j in t) for c, t in row)


def check_constants():
    R = PolynomialRing(QQ, names=tuple("abcdefg"))
    X = R.gens()
    check(list(rows(X)) == [value(X, f) for f in vieta()])
    for k in (4, 5):
        for t in choose(range(7), k):
            check(value(X, regular(t)) == reg([X[j] for j in t]))
    a, b, c, d, x, y, z = X
    Q = [a, b, c, d]
    A = (1-prod(Q))**2
    B = 2*sum(Q)*(1+prod(Q))+4*sym(Q, 3)
    C = reg(Q)
    check(reg(Q+[x]) == A*x**2-B*x+C)
    check(B**2-4*A*C == 16*prod(1+i*j for i, j in choose(Q, 2)))
    check(A+a*B+a**2*C == ((1+a*b)*(1+a*c)+a*(d-a)*(1+b*c))**2)
    check(C == (a+b-c-d)**2-4*(1+a*b)*(1+c*d))
    check(list(map(lambda f: value(X, f), double_fifth(4, 5, (0, 1, 2, 3)))) ==
          [A*(x+y)-B, A*x*y-C])
    signs = [w for w in product((1, -1), repeat=7)
             if all(e % 3 == 0 for e in rows(w))]
    check(len(signs) == 14 and all(sum(w[i] == w[i-1] for i in range(7)) == 1
                                  for w in signs))
    print("Vieta, discriminant, evaluation, four-set identities and all 128 unit words checked.")


def integral(f, R):
    f = R.fraction_field()(f)
    check(f.denominator().degree() == 0)
    y = R(f)
    check(all(c.valuation(3) >= 0 for c in y.dict().values()))
    return y


def consecutive():
    R = PolynomialRing(QQ, names=("q", "v", "w", "j", "l", "m", "n"))
    q, v, w, j, l, m, n = R.gens()
    X = [q**2*(2+q*v), q*(-QQ(3)/4+q*j), q**2*(-2+q*w),
         1/q+l, 1/q+m, 1/q+n, 1/q]
    row = list(rows(X))
    U = {i: integral(q*row[2*i], R) for i in (3, 4, 5, 6)}
    V1, V3 = integral(q**4*row[3], R), integral(q**2*row[7], R)
    for f, h in [(U[3], m+n+1-4*j), (U[6]-U[3], l-2), (U[4], l+n),
                 (U[5], m-2*l), (V1, 2*(w-v-2*(l+m+n)))]:
        check((f-q*h) % q**2 == 0)
    check((U[6]-U[3]).coefficient({q: 2}) ==
          (w-v)/2-4*j*(l+m-n-6)+3*l*m-4*l-7*m-7*n)
    check(U[4].coefficient({q: 2}) == QQ(3)/2)
    check((V3-q**2*(1-n**2)-q**3*(4*j-3*n/2)) % q**4 == 0)
    # Independent first reduction before introducing the corrections.
    p, r, h = v, w, j
    raw = list(rows([q**2*p, q*h, q**2*r, 1/q+l, 1/q+m, 1/q+n, 1/q]))
    for f, expected in [(q**6*raw[2], p+r), (q**4*raw[3], p*r+4),
                        (q*raw[6], -3-4*h)]:
        check(integral(f, R).coefficient({q: 0}) == expected)
    print("Consecutive poles: first reduction, five linear and three higher terms checked.")


def irregular_bases():
    R = PolynomialRing(QQ, names=("q", "r", "s", "w", "u", "t"))
    q, r, s, w, u, t = R.gens()
    P, B, C = 1/q, 1/q+r, 1/q+s
    X, Z = -q+q**2*t, q*w
    for f, expected in [
            (q**2*reg([P, B, C, Z]), -3-4*w),
            (reg([B, C, X, u]), (r-s)**2+u*(2*r+2*s-4*t+u)),
            (reg([B, C, X, u, Z]), (r-s)**2+(1+w)*u*(2*r+2*s-4*t+(1+w)*u))]:
        check(integral(f, R).coefficient({q: 0}) == expected)
    print("Irregular bases: three constant terms checked, with no negative q-powers.")


if __name__ == "__main__":
    check_constants()
    consecutive()
    irregular_bases()
