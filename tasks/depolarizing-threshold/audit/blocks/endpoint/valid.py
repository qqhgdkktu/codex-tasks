"""Finite enclosures for the proposed point on the critical face."""
from state import *
import scipy.linalg as la
types4=list(it.combinations_with_replacement(range(3),4))
def readX():
    data=json.loads((base/'equality.json').read_text())
    assert data['den']==2**160
    return [read_raw(data[k]) for k in 'PQZD']
@lru_cache(None)
def syms():
    return [encode(u) for u in (S12@rawB,rawB@S12,S12@rawB@S12)]
def sym(x):
    l=syms();s=math.lcm(*(d for _,d in l))**4
    y=x*s
    for (G,d),w in zip(l,(2,2,4)):y+=apply(G,x)*(w*(s//d**4))
    return y,9*s
def residual(X):
    q=root()[0];b=10**54;n=int((q*b).floor().unique_fmpz())
    assert abs(q-R(n)/b)<R('2e-54')
    a,s=target4(F(n,b))
    for i,bits in enumerate([(),(2,3,4),(2,),(3,4)]):
        G,d=relation(bits);m=2**160*d**4
        term=apply(G,X[i]);g=math.gcd(m,s)
        a=a*(m//g)-term*(s//g)
        s*=m//g
    a,m=sym(a)
    tup,_,counts=tables()
    weight=np.prod((N*ds).astype(object)[tup],axis=1)*counts
    norm=(R(int((a*a)@weight)).sqrt()/(s*m))
    # on [0,.5] each entry of each 32x32 local term and derivative is bounded by 10
    # crude Lipschitz bound 16*320^4 on the full product operator
    assert norm+R('2e-54')*16*320**4<R('2e-12')
    print('raw residual norm <',norm.str(6),flush=True)
def asmat(A):return Mat(A.tolist())
def short(X):
    return np.array(X.tolist(),float)
def near(X,v):
    D=X-asmat(v)
    # upper bound on the Frobenius norm without taking the square root of an interval containing 0
    return sum(abs(t).upper()**2 for t in D.entries()).sqrt()
def pos(X):
    Z1=short(X)
    U=asmat(la.solve_triangular(np.linalg.cholesky(Z1),np.eye(len(Z1)),lower=True))
    G=U*X*U.transpose()
    assert all(2*row[i]>sum(abs(t) for t in row) for i,row in enumerate(G.tolist()))
def common(js):
    v=rows4(js);n=len(v);w=np.ones(n,dtype=int);t=1
    for k,j in enumerate(js):
        hi=np.stack(high[j]);u=v[:,k]
        w*=np.diag(hi@hi.T)[u]
        t=t*(hi@S12@hi.T)[u[:,None],u]
    inv=[R(1)/R(int(r)).sqrt() for r in w]
    A=Mat(np.eye(n,dtype=int).tolist())
    S=(A+2*Mat([[int(l)*a*b for l,b in zip(row,inv)] for a,row in zip(inv,t)]))/3
    return A,S,inv,w
def projector(js,k,inv):
    P=pencil(js,k)
    m,n=P.shape[1:]
    if n==0:return Mat(m,m),0
    # span of the whole polynomial family or independent column evaluations
    U=P.transpose(1,0,2).reshape(m,-1)
    H=P.reshape(-1,n)
    nq=Z(H.tolist()).rank()
    nr=Z(U.tolist()).rank()
    if nr<=nq or js in [(0,1,1,1),(1,1,1,1),(0,0,0,2)]:
        r=nr
        idx=la.qr(U,mode='economic',pivoting=True)[2][:r]
        F=U[:,idx]
        assert Z(F.tolist()).rank()==r
    else:
        r=nq
        q,z,*w=root()
        x=np.array([v*z**j for v in w for j in range(4)],object)
        B=np.einsum('a,abc->bc',np.array(x,float),P)
        idx=la.qr(B,mode='economic',pivoting=True)[2][:r]
        F=(x@P[:,:,idx].reshape(40,-1).astype(object)).reshape(m,r)
    G=Mat([[b*(int(l) if isinstance(l,np.integer) else l) for l in row] for b,row in zip(inv,F)])
    # Inversion must succeed in ball arithmetic, proving independence
    Y=G*(G.transpose()*G).inv()*G.transpose()
    assert abs(Y.trace()-r)<R('1e-26')
    return Y,r
def validate(X):
    setup()
    Loss=[R(0) for _ in X];Fs=[{} for _ in X]
    for js in types4:
        A,S,inv,w=common(js)
        ids=layout(js)[0]
        dm=math.prod(2*j+2 for j in js)
        m=24//math.prod(math.factorial(js.count(j)) for j in set(js))
        vs=[R(int(v)).sqrt() for v in w]
        d=R(dm).sqrt()*60**4/(2**160)
        dims=[]
        for k,x in enumerate(X):
            H=Mat([[a*b*d*int(c) for b,c in zip(vs,row)] for a,row in zip(vs,x[ids])])
            R0,r=projector(js,k,inv)
            # P and Q live on S. Add I-S on the orthogonal complement inside E.
            if k<2:H=H+(A-S)
            T=R0*H
            Loss[k]+=m*sum(abs(t).upper()**2 for t in T.entries())
            pos(H+R0-A/R(500000))
            f=short(A-R0)
            assert near(A-R0,f)<R('1e-12')
            Fs[k][js]=f;dims.append(r)
        print(''.join(map(str,js)),dims,'PD PASS',flush=True)
    # Compress H by both sides of I-R0. The I-S term disappears in the adjoint.
    err=sum(2*t.sqrt() for t in Loss)
    print('face loss <',err.str(8),flush=True)
    assert err<R('2e-12')
    return Fs
