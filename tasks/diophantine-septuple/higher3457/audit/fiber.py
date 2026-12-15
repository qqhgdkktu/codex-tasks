from lift import *
from sage.all import GF,prime_range,kronecker_symbol,PolynomialRing,HyperellipticCurve
data=read(D+'/models.json')
def compare(l):
    models=[[(QQ(x),QQ(y)) for x,y in a] for a in data['charts'][l]]
    assert all(x or y for row in models for x,y in row)
    b,c,h,t=map(QQ,data['Y'])
    beta=list(map(QQ,data['beta']))
    assert all(beta[i]**2==w*w-b*w+c for i,w in enumerate(W))
    assert math.prod(beta)==h*h*c+h*t*b+t*t
    X=PolynomialRing(QQ,'x').gen()
    f=math.prod(X-w for w in W)
    C=HyperellipticCurve(f)
    z=QQ(cert['curve']['P0_W'])
    J=C.jacobian()(QQ)
    P=J(C(z,f(z).sqrt()))
    Q=J([X*X-b*X+c,h*X+t])
    assert 4*P in [Q,-Q]
    js=[read(T+'/mixed3457/certificates/new%d%d.json'%(l,i)) for i in range(4)]
    primes=[];rows=[]
    for p in prime_range(100000,500000):
        if kronecker_symbol(k[l],p)!=1:continue
        if any(kronecker_symbol(w-v,p)==0 for i,w in enumerate(W) for v in W[:i]):continue

        F=GF(p);r=F(k[l]).sqrt()
        for u in [r,-r]:
            al=[F(x)+u*F(y) for x,y in [A[l][1<<j] for j in range(4)]]
            if not all(x and x.is_square() for x in al):continue
            R=[x.sqrt() for x in al]
            Fp=GF(p**2, name="g", modulus="primitive")
            primes.append((p,int(u))); print(l,'prime',primes[-1],flush=True)
            out=[0]*16
            for i,M in enumerate(models):
                c0,x0,y0,z0,b0=N[4*l+i]
                lam=(F(x0)+u*F(y0))*F(b0*coeff[4*l+i])
                jj=[j for j in range(5) if i!=j]
                dd=[W[i]-W[j] for j in jj]
                roots=[Fp(d).sqrt() for d in dd]
                factors=[]
                den=ZZ(1);kap=F(1)
                for m,xx,yy,d0 in js[i]['factors']:
                    a,s,v,w=map(QQ,xx+yy)
                    den*=math.lcm(*(int(x.denominator()) for x in [a,s,v,w]))
                    q=F((QQ(d0)/prod(dd,m)).sqrt())*prod(roots,m)
                    lst=(F(a)+u*F(s),q*(F(v)+u*F(w)))
                    factors.append((m,*lst))
                    if not m.bit_count()%2:kap/=sum(lst)
                def sign(m,n):return (-1)**((m&n).bit_count()%2)
                B=[[] for j in jj]
                for a,(x,y) in enumerate(js[i]['scale']):
                    for m in range(16):
                        B[a].append((F(QQ(x))+u*F(QQ(y)))*math.prod(xx+yy*sign(m,o) for o,xx,yy in factors if o>>a&1))
                H=F(b-2*W[i]+2*beta[i])*math.prod(F(beta[i]+beta[j]-W[i]+W[j]) for j in jj)
                model=[(F(x)+u*F(y))*prod(R,m) for m,(x,y) in enumerate(M)]
                for n in range(16):
                    rt=[x*sign(n,1<<j) for j,x in enumerate(R)]
                    rt.append(math.prod(rt))
                    mu=[rt[i]*rt[j] for j in jj]
                    w=[F(1)]
                    for a in range(4):
                        w.extend([old*mu[a]/B[a][j] for j,old in enumerate(w)])
                    val=F(den)*H*kap*w[-1]*sum(1/q for q in w)**2/16/lam
                    expected=sum(f*sign(n,m) for m,f in enumerate(model))
                    assert val==Fp(expected),(l,i,p,n,val,expected)
                    if not val:out[n]=None
                    elif out[n]!=None:out[n]|=int(not expected.is_square())<<i
            rows.extend([z for z in out if z!=None])
            if len(primes)>=2 and rank(rows)==4:
                print(l,'rational point Q = ±4P passed, 16 signs × 4 coordinates ×',len(primes),'annihilator dimension',4-rank(rows),flush=True)
                return
    raise AssertionError('No full-rank specialization')
for l in [0,1]:compare(l)
