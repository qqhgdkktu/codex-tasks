"""Verification of spin blocks with integer and rational arithmetic.
Real elimination proposes columns and a Cholesky inverse proposes an integer witness.
Acceptance is by explicit exact identities, rank and strict dominance.
"""
from local import *
from flint import fmpz_mat as Z
import json,time,sys
if not __debug__:raise RuntimeError('Assertions required')
def code(i,n=42):
    a=0
    for k in i:a=a*n+int(k)
    return a
def forbidden(i):
    j,r,c=zip(*(labels[a] for a in i))
    return any(all(scalar[u][v] for u,v in zip(j,b)) or sum(odd[u][v] for u,v in zip(j,b))%2 for b in (r,c))
@lru_cache(None)
def tables():
    cols=[];ix=np.full(42**4,-1,dtype=int);wt=[]
    for i in it.combinations_with_replacement(range(42),4):
        t=tuple(sorted(map(int,tr[list(i)])))
        if t<i or forbidden(i):continue
        vs=set(it.permutations(i))|set(it.permutations(t))
        for v in vs:ix[code(v)]=len(cols)
        cols.append(i);wt.append(len(vs))
    assert len(cols)==19493
    return np.array(cols),ix,np.array(wt,dtype=object)
def read_raw(x):
    assert len(x)==len(tables()[0]) and all(type(t)==int for t in x)
    return np.array(x,object)
def encode(ms):
    A=rawB.reshape(42,-1).astype(object)
    m=np.asarray(ms,dtype=object).reshape(-1,1024)
    d=math.lcm(*map(int,N*ds))
    F0=(m@A.T)*(d//(N*ds)).astype(object)
    assert np.array_equal(F0@A,m*d)
    g=math.gcd(d,*map(int,F0.ravel()))
    return (F0//g).T,d//g
def apply(H,x,ix=None):
    """Output representatives only. Omitted input coordinates are zero."""
    cols,lut,_=tables()
    if ix is None:ix=lut
    r=H.shape[1]
    row=[[(k,int(c)) for k,c in enumerate(w) if c] for w in H]
    @lru_cache(None)
    def mul(i,p):
        if not i:
            a=ix[code(p,r)]
            return 0 if a<0 else x[a]
        return sum(d*mul(i[1:],tuple(sorted(p+(j,)))) for j,d in row[i[0]])
    M=np.array([mul(tuple(t),()) for t in cols],object)
    mul.cache_clear()
    return M
def test_basis():
    assert np.array_equal(rawB.reshape(42,-1)@rawB.reshape(42,-1).T,np.diag(ds*N))
    assert np.array_equal(sum(rawB[i]*(10800//math.isqrt(int(N[i]))) for i,(j,a,b) in enumerate(labels) if a==b),10800*np.eye(32,dtype=int))
    for k,(j,a,b) in enumerate(labels):
        assert np.array_equal(rawB[k].T,rawB[tr[k]])
        assert np.array_equal(S23@rawB[k],(-1)**odd[j][a]*rawB[k])
        assert np.array_equal(swap(0,1)@rawB[k],(-1)**scalar[j][a]*rawB[k])
        for h,(r,c,d) in enumerate(labels):
            m=rawB[k]@rawB[h]
            if j==r and b==c:assert np.array_equal(m,math.isqrt(int(N[labels.index((j,b,b))]))*rawB[labels.index((j,a,d))])
            else:assert not np.any(m)
        # action of 12 is the same at every magnetic index
        V=np.stack(high[j]);w=(V*V).sum(axis=1)
        t=(V@S12@V[a])
        assert np.array_equal(2*S12@rawB[k],sum(int(2*t[r]//w[r])*rawB[labels.index((j,r,b))] for r in range(len(V))))
def pd(A):
    if not len(A):return
    assert np.array_equal(A,A.T)
    z=np.asarray(A,float)
    z/=abs(z).max()
    L=np.linalg.inv(np.linalg.cholesky(z))
    U=Z([[round(float(x)*2**90) for x in row] for row in L])
    G=U*Z(A.tolist())*U.transpose()
    assert all(2*r[i]>sum(map(abs,r)) for i,r in enumerate(G.tolist()))
@lru_cache(None)
def layout(js):
    vs=np.array([a for a in it.product(*(range(sizes[j]) for j in js)) if not all(scalar[j][k] for j,k in zip(js,a)) and sum(odd[j][k] for j,k in zip(js,a))%2==0])
    h=0
    for l,j in enumerate(js):
        h=h*42+labels.index((j,0,0))+vs[:,l,None]*sizes[j]+vs[None,:,l]
    ids=tables()[1][h]
    assert ids.min()>=0 and np.array_equal(ids.T,ids)
    # C = 3 times Gram matrix of columns projected onto global Sym^3.
    t=1;w=1
    for l,j in enumerate(js):
        V=np.stack(high[j])
        w=w*(V*V).sum(axis=1)[vs[:,l]]
        t=t*(V@S12@V.T)[vs[:,l,None],vs[None,:,l]]
    C=np.diag(w)+2*t
    r=sum(F(int(a),3*int(b)) for a,b in zip(np.diag(C),w))
    assert r.denominator==1
    # In each connected set of equal input types, choose pivot columns.
    A=C/np.sqrt(w[:,None]*w[None,:].astype(float))
    chosen=[]
    for _ in range(int(r)):
        i=np.argmax(A.diagonal())
        assert A[i,i]>.001
        chosen.append(int(i))
        A-=np.outer(A[:,i],A[i,:])/A[i,i]
    return ids,C[:,chosen]
def check(x,sym,label):
    st=time.time();count=0;dims=[]
    for js in it.combinations_with_replacement(range(3),4):
        ids,C=layout(js)
        a=x[ids]
        if sym:
            R=Z(C.tolist())
            a=np.array((R.transpose()*Z(a.tolist())*R).tolist(),object)
            a=np.array([[int(t) for t in row] for row in a],object)
        pd(a);count+=1;dims.append(len(a))
    print(label,'PASS blocks',count,'max',max(dims),'sec',round(time.time()-st,2),flush=True)
def nonext():
    # Build the two-copy basis independently of the numerical optimizer.
    h=[[{5:1,6:-1,9:-1,10:1},{3:2,5:-1,6:-1,9:-1,10:-1,12:2}],[{4:1,8:-1},{1:1,2:-1},{1:1,2:1,4:-1,8:-1}],[{0:1}]]
    def low(v,m):return [sum(c for a,c in v.items() if not (a&~b) and (a^b).bit_count()==m) for b in range(16)]
    l=[(j,a,b) for j,g in enumerate(h) for a,b in it.product(range(len(g)),repeat=2)]
    matrices=np.stack([sum(12//math.comb(2*j,k)*np.outer(low(h[j][a],k),low(h[j][b],k)) for k in range(2*j+1)) for j,a,b in l])
    t=[l.index((j,b,a)) for j,a,b in l]
    def key(v):return min(tuple(sorted(v)),tuple(sorted(t[i] for i in v)))
    lookup={i:k for k,i in enumerate(sorted(set(key(v) for v in it.combinations_with_replacement(range(14),4))))}
    ix=np.array([lookup[key(i)] for i in it.product(range(14),repeat=4)])
    old=json.loads((base/'old-dual4.json').read_text())['Y']
    h2=json.loads((base/'separator.json').read_text())
    for z in [old,h2]:assert len(z)==len(lookup) and all(type(c) is int for c in z)
    grams=np.sum(matrices**2,axis=(1,2)).astype(object)
    assert np.array_equal(np.diag(grams),matrices.reshape(14,-1)@matrices.reshape(14,-1).T)
    scalar=sum(np.array(old,object)[ix]*np.array(h2,object)[ix]*kron(*[grams]*4))
    print('Tr(Y2 H) unscaled',scalar)
    assert scalar<0
    U=np.stack([np.kron(I,X) for X in matrices]).reshape(14,*([2]*10)).transpose(0,2,3,1,4,5,7,8,6,9,10).reshape(14,32,32)
    T,d=encode(U);assert d>0
    check(apply(T,np.array(h2,object),ix),True,'H tensor I on Sym^3')
def localK(q):
    assert isinstance(q,F) and 0<=q<F(3,4)
    h=q*2/3;p=h.numerator;d=h.denominator
    T=lambda X:(d-2*p)*X.astype(object)+p*int(np.trace(X))*I.astype(object)
    matrices=np.zeros((3,8,8),object)
    for a,b,c,f in it.product(range(2),repeat=4):
        i=2*(2*a+b);j=2*(2*c+f)
        matrices[:,i:i+2,j:j+2]=[(a==c)*d*T(E[2*b+f]),(b==f)*d*T(E[2*c+a]),T(E[2*b+a])@T(E[2*c+f])]
    U=kron(I,J,I,I,I).astype(object)
    A,m=encode(U@np.kron(matrices,np.eye(4,dtype=int))@U.T)
    return A.T,m*d*d
def target4(q):
    (a,b,c),d=localK(q)
    M=tables()[0]
    return np.prod(a[M],axis=1)+np.prod(b[M],axis=1)-2*np.prod(c[M],axis=1),d**4
@lru_cache(None)
def relation(bits):
    G,d=encode(spin(rawB,bits));assert d>0
    return G,d
def primal(file):
    dct=json.loads(Path(file).read_text());q=F(dct['q']);m=dct['den']
    assert isinstance(m,int) and m>0
    print('primal q',q,flush=True)
    A,scale=target4(q)
    for k,bits in [('Q',(2,3,4)),('Z',(2,)),('D',(3,4))]:
        X=read_raw(dct[k]);check(X,k=='Q',k)
        G,d=relation(bits)
        term=apply(G,X);den=m*d**4
        g=math.gcd(den,scale)
        A=A*(den//g)-term*(scale//g)
        scale*=den//g
    check(A,True,'residual P')
    return q
