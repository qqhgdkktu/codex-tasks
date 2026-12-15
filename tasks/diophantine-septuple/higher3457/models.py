"""Marked points on the four-cover over two degree-32 fields and
Kummer constants for the eight-cover above them. Run using Sage Python.
Coordinates of E are ordered by the 4-bit mask of products of sqrt(alpha_j).
"""
from sage.all import ZZ,QQ,QuadraticField,prod,PolynomialRing,GF,kronecker_symbol,prime_range,matrix
from localpoints import d,e,W,alpha_at,crt,nrm,U,test,check
from functions import fac,prodm,sign
from solve import N
import json

def basepoint():
    X=PolynomialRing(QQ,'x').gen()
    F=prod(X-w for w in W)
    z=QQ(crt['curve']['P0_W'])
    y=F(z).sqrt()
    assert y*y==F(z)
    # P = 2[(z,y)-O].  The support is allowed to be nonsquarefree.
    v=y+F.derivative()(z)/(2*y)*(X-z)
    u=(X-z)**2
    assert (F-v*v)%u==0
    f=v+u*(((F-v*v)//u)*(2*v).inverse_mod(u)%u)
    h=f[3]
    assert h and (f*f-F)%(u*u)==0
    w0=((f*f-F)//(u*u))/h**2
    assert w0.is_monic() and w0.is_squarefree() and w0.degree()==2
    v0=(-f)%w0
    Y=-w0[1],w0[0],v0[1],v0[0]
    check(Y)
    beta=[f(w)/(h*u(w)) for w in W]
    assert prod(beta)==nrm(Y) and all(t*t==U(Y,w) and t for w,t in zip(W,beta))
    return Y,beta

def H(i,Y,beta):
    return (Y[0]-2*W[i]+2*beta[i])*prod(beta[i]+beta[j]-W[i]+W[j] for j in range(5) if i!=j)

def proj(l,i,k,K,al):
    den,dd,factors,sc=fac[l,i]
    jlist=[j for j in range(5) if j!=i]
    R=[prodm(dd,m) for m in range(16)]
    r=K.gen()
    def lin(T,m,a,b):
        # Multiply by a+b*prod_{j in m} R_j
        return [v*a+T[t^m]*b*R[m&(t^m)] for t,v in enumerate(T)]
    one=[K.one()]+[K.zero()]*15
    kap=one[:]
    bs=[[] for _ in range(4)]
    for m,a,b,u,v in factors:
        x=a+b*r; y=u+v*r
        if not m.bit_count()%2:
            n=x*x-y*y*R[m]
            kap=lin(kap,m,x/n,-y/n)
        for j in range(4):
            if (m>>j)&1:bs[j].append((m,x,y))
    def act(T,j):
        a,b=sc[j]
        V=[t*(a+b*r)*sign(z,1<<j) for z,t in enumerate(T)]
        for m,x,y in bs[j]:
            V=lin(V,m,x,y)
        return V
    A=[prodm(al[:4],m) for m in range(16)]
    coeff=[K.zero()]*16
    seen=set()
    for M in range(16):
        t=one[:]
        m=0
        mu=K.one()
        for j,k0 in enumerate(jlist):
            if (M>>j)&1:
                t=act(t,j)
                for z in [i,k0]:
                    x=1<<z if z<4 else 15
                    mu*=A[m&x]
                    m^=x
        assert m not in seen;seen.add(m)
        assert mu**2*A[m]==prod(al[i]*al[k0] for j,k0 in enumerate(jlist) if (M>>j)&1)
        # Tr(kappa * sigma_star(P1))=Tr(kappa*P1)
        coeff[m]=sum(kap[s]*t[s]*R[s] for s in range(16))/(mu*A[m])
    assert len(seen)==16 and any(coeff)
    return coeff,den

def pair(x):
    return list(map(str,[x[0],x[1]]))

def run():
    Y,beta=basepoint()
    co=json.load(open("solution.json"))["coeff"]
    result=dict(Y=list(map(str,Y)),beta=list(map(str,beta)),charts=[])
    for l,k in enumerate([d,e]):
        K=QuadraticField(k,'r')
        al=alpha_at(l,K.gen())
        vals=[]
        for i in range(4):
            c,x,y,z,B=map(ZZ,N[4*l+i])
            lam=(x+y*K.gen())*B*ZZ(co[4*l+i])
            q,den=proj(l,i,k,K,al)
            alpha8=[H(i,Y,beta)*a*den/lam for a in q]
            assert any(alpha8)
            vals.append(alpha8)
            print(l,i,"nonzero",sum(t!=0 for t in alpha8),"max coefficient bits",max(max(a.numerator().nbits(),a.denominator().nbits()) for t in alpha8 for a in [t[0],t[1]]),flush=True)
        result["charts"].append([list(map(pair,row)) for row in vals])
    json.dump(result,open('models.json','w'))
if __name__=="__main__":run()
