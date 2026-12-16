"""Sharp threshold on one external block of a three-qubit stabilizer code.

python-flint 0.9.0. All decisive tests use integers or rationals.
Coordinates are t=1-4q/3 and m=(1-r_y^2)/4. See README.md for the argument.
"""
from itertools import product
from math import comb, gcd
from flint import fmpz_mat, fmpq as Q, fmpq_poly as Poly, fmpz_mpoly_ctx

if not __debug__:
    raise SystemExit("Run without -O or -OO")

QL=Q(22003334355208244007710509646385997,10**35)
QU=QL+Q(1,10**35)
TL,TU=1-4*QU/3,1-4*QL/3
ML=Q(156336770858563432241141,10**24)
MU=ML+Q(1,10**24)

# Each row j lists the coefficients of m^j in ascending powers of t^2.
L=[[1,5,7,3],[0,4,24,20],[0,0,0,64]]
N=[[1,3,-3,-11,-6,0],[0,4,20,-32,-44,4],[0,0,0,64,-96,-32]]
P=[[1,6,3,-40,-69,30,157,132,36,0,0],
   [0,8,60,24,-436,-488,516,1224,772,0,-144],
   [0,0,16,288,224,-2592,-944,3616,3072,864,-192],
   [0,0,0,0,576,1664,-9088,1536,9536,1920,0],
   [0,0,0,0,0,0,5120,-14336,4096,10240,-1024],
   [0,0,0,0,0,0,0,0,4096,-8192,4096]]
ROOT=[316,-6364,14839,200497,-591257,-3255457,9159370,33627890,
      -83333068,-233211788,504794199,1097102615,-2159607307,-3444091745,
      6667769451,6915567037,-14897589665,-7950570087,23622493848,4403554972,
      -27510659464,-173882642,22567705223,626202405,-12164621123,-1471982541,
      3635353278,312675336,-603935136,21564144,56682720,-16381440,1617408]

def at_t(table,t):
    return Poly([Poly(row)(t*t) for row in table])

def noise(R,p,d):
    for k in (1,2,4):
        R=[[(3*d-4*p)*R[i][j] if (i^j)&k else
            (3*d-2*p)*R[i][j]+2*p*R[i^k][j^k] for j in range(8)] for i in range(8)]
    return R

# Unnormalised basis E_ij + E_{i xor 3, j xor 3}, with opposite parities.
coords=[(i,j) for i in range(8) if i<(i^3) for j in range(8) if (i^j).bit_count()%2]
assert len(coords)==16

def system(q,x,z):
    p,d=int(q.p),int(q.q)
    k=(3*d)**3
    u=[x,0,0,x,0,z,z,0]
    v=[[int(i in pos) for i in range(8)] for pos in [(1,2),(4,7)]]
    def C(w):return noise([[a*b for b in u] for a in w],p,d)
    rho=C(u)
    B=[C(w) for w in v]
    assert sum(rho[i][i] for i in range(8))==2*k*(x*x+z*z)
    for i,j in product(range(8),repeat=2):
        assert rho[i][j]==rho[i^3][j^3]
        if (i^j).bit_count()%2: assert not rho[i][j]
        for T in B:
            assert T[i][j]==T[i^3][j^3]
            if not (i^j).bit_count()%2: assert not T[i][j]
    A=[]
    for i,j in coords:
        row=[]
        for a,b in coords:
            entry=sum((j==e)*rho[i][c]+(i==c)*rho[e][j] for c,e in [(a,b),(a^3,b^3)])
            row.append(2*entry)
        A.append(row+[2*T[i][j] for T in B])
    for i in range(2):
        A.append([row[16+i] for row in A[:16]]+[k*int(i==j) for j in range(2)])
    assert all(A[i][j]==A[j][i] for i,j in product(range(18),repeat=2))
    return A,k

def minors(q,x,z):
    A,k=system(q,x,z)
    def cut(I):return int(fmpz_mat([[A[i][j] for j in I] for i in I]).det())
    rows=list(range(16))
    return (cut(rows)*k*k, (cut(rows+[16])+cut(rows+[17]))*k, cut(rows+[16,17]))

def formulas():
    # 55 values of t, 33 values of z at x=1. See degree bounds in README.
    for j in range(55):
        t=Q(j,54)
        q=(1-t)*Q(3,4)
        scale=(3*int(q.q))**54
        ell,n,p=[at_t(tab,t) for tab in (L,N,P)]
        for z in range(-16,17):
            s=1+z*z
            m=Q(z*z,s*s)
            common=scale*s**16*(1-t*t)**12*(1-t*t+4*t*t*m)**2
            assert minors(q,1,z)==(common*ell(m)**2,common*2*n(m)*ell(m),common*p(m))
    print("Three polynomial identities on 55 x 33 points PASS")

def primitive(A):
    a=A.numer().coeffs()
    return Poly([int(k)//gcd(*a) for k in a])

def roots(A,a,b):
    assert A(a) and A(b)
    seq=[primitive(A),primitive(A.derivative())]
    while True:
        T=-(seq[-2]%seq[-1])
        if not T:break
        seq.append(primitive(T))
    def changes(t):
        values=[p(t) for p in seq if p(t)]
        return sum(x*y<0 for x,y in zip(values,values[1:]))
    return changes(a)-changes(b)

def endpoint_checks():
    # Actual rational input with z/x close to the optimizer.
    x,z=19555136,9592513
    m=Q(x*x*z*z,(x*x+z*z)**2)
    assert at_t(P,TU)(m)<0 and minors(QL,x,z)[2]<0
    assert at_t(P,TL)(m)>0 and minors(QU,x,z)[2]>0
    assert roots(at_t(P,TU),0,Q(1,4))==2
    upper=at_t(P,TL)
    assert upper(0)>0 and roots(upper,0,Q(1,4))==0
    print("Negative determinant at lower endpoint and zero roots at upper endpoint PASS")
    print("q lower",QL,"q upper",QU)
    # This point gives the earlier fixed input with Bloch y=2/3.
    m0=Q(5,36)
    assert at_t(P,1-4*Q(22002341824,10**11)/3)(m0)<0
    assert at_t(P,1-4*Q(22002341825,10**11)/3)(m0)>0
    print("Earlier outer block at m=5/36 PASS")

def isolation():
    # Signs at all t in [TL,TU] by a rational Lipschitz bound in t.
    for table,derivative,signs in [(N,0,[1,1,1]),(P,0,[1,0,0,0,0,1]),(P,1,[1,1,-1,-1,1])]:
        p=at_t(table,TL)
        if derivative:p=p.derivative()
        d=p.degree()
        bound=sum(abs(k)*2*i*(j if derivative else 1)
                  for j,row in enumerate(table) for i,k in enumerate(row))
        assert d==len(signs)-1
        for i,sgn in enumerate(signs):
            if sgn==0:continue
            val=sum(p[j]*Q(comb(i,j),comb(d,j)*4**j) for j in range(i+1))
            assert sgn*val>(TU-TL)*bound
        if derivative:
            assert p(ML)<-(TU-TL)*bound and p(MU)>(TU-TL)*bound
    print("Positive trace, positive ends and unique interior minimizing branch PASS")
    print("m lower",ML,"m upper",MU)
    # Independent algebraic identification. The discriminant need not be factored at runtime.
    ctx=fmpz_mpoly_ctx.get(('t','m'))
    t,m=ctx.gens()
    p=sum(k*t**(2*i)*m**j for j,row in enumerate(P) for i,k in enumerate(row))
    d=sum(k*t**(2*i) for i,k in enumerate(ROOT))
    extra=-2**46*(3*t*t+1)**2*(13*t**4-6*t*t+1)**2*(2*t*t-1)**3
    extra*=(t*t-1)**4*(t*t+1)**7*t**56
    assert p.discriminant(1)==d*extra
    assert 0<TL*TL<TU*TU<Q(1,2)
    assert roots(Poly(ROOT),TL*TL,TU*TU)==1
    print("Discriminant identity and single root of degree-32 polynomial in t^2 PASS")

if __name__=='__main__':
    formulas()
    endpoint_checks()
    isolation()
    print("Sharp external block PASS")
