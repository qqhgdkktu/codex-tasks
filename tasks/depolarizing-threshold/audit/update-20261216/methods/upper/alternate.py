"""Independent exact contraction of all 175590 coefficients. No C++ kernel.
Use the same spin basis, evaluate on sorted multisets with memoization.
Also test the physical channel by signed Pauli conjugations.
"""
from verify import *
import verify
import hashlib
def local_paulis(q):
    ux=[I,E[1]+E[2],J,E[0]-E[3]]
    units=[np.outer(a,b) for a,b in it.product(I,repeat=2)]
    n=q.numerator;r=q.denominator
    def phi(L):
        return 3*(r-n)*L+n*sum(A@L@A.T for A in ux[1:])
    def block(i,j):
        A=units[i];B=units[j]
        return [(3*r)*phi(A.T@B),(3*r)*phi(B@A.T),phi(A).T@phi(B)]
    H=np.array([[block(i,j) for j in range(4)] for i in range(4)]).transpose(2,0,3,1,4).reshape(3,8,8)
    m,d=localK(q)
    U=kron(I,J,I,I,I).astype(object)
    for x,y in zip(m,H,strict=True):
        M=(x@rawB.reshape(42,-1).astype(object)).reshape(32,32)
        assert np.array_equal((3*r)**2*M,d*U@np.kron(y,np.eye(4,dtype=int))@U.T)
    print('Local Pauli reconstruction PASS',flush=True)
@lru_cache(None)
def alternate_table():
    h=[]
    lookup={}
    transpose=tuple(map(int,tr))
    for w in it.combinations_with_replacement(range(42),5):
        if forbidden(w) or w in lookup:continue
        v=tuple(sorted(transpose[x] for x in w))
        h.append(min((v,w),key=lambda u:u[::-1]))
        lookup[w]=lookup[v]=-1
    h.sort()
    for i,w in enumerate(h):
        v=tuple(sorted(transpose[x] for x in w))
        lookup[w]=lookup[v]=i
    assert np.array_equal(np.array(h),tables()[0])
    return h,lookup
def alt(G,x):
    h,lookup=alternate_table()
    terms=[tuple((k,u) for k,u in enumerate(row) if u) for row in G]
    @lru_cache(360000)
    def f(t,r):
        a=t[-1]
        if len(t)==1:
            y=0
            for k,v in terms[a]:
                j=lookup.get(tuple(sorted(r+(k,))))
                if j is not None:y+=v*x[j]
            return y
        y=0
        for k,v in terms[a]:y+=v*f(t[:-1],tuple(sorted(r+(k,))))
        return y
    out=np.array([f(t,()) for t in h],object)
    f.cache_clear()
    return out
def audited(G,x):
    z=apply(G,x)
    y=alt(G,x)
    assert np.array_equal(y,z)
    log('integer tensor power, two orderings PASS',len(z),round(time.time()-start,1))
    return z
def swap_test(line,sector):
    assert sector==4 and len(line)==6
    U=np.array(alternate_table()[0])
    S,T=swap(2,3),swap(3,4)
    V,d=localK(q)
    M=(V@rawB.reshape(42,-1).astype(object)).reshape(3,32,32)
    G,l=encode(np.concatenate([M,M@S,S@M,M@T,T@M]))
    assert np.array_equal(G[:,:3].T,V*l)
    den=math.lcm(*(x.denominator for x in line))*20
    # Act on each side with the actual projector (I+swap(0,1))/2.
    J0=swap(0,1)
    sign=np.array([1 if np.array_equal(J0@b,b) else 0 for b in rawB],int)
    assert all(np.array_equal(J0@b,(2*v-1)*b) for v,b in zip(sign,rawB))
    factors=[0]+[int(w*den/2) for w in line[2:]]+[0]
    beta=den+np.take(np.array(factors,object),sign[U].sum(axis=1))+np.take(np.array(factors,object),sign[tr[U]].sum(axis=1))
    alt=0
    for i,sgn in enumerate([1,1,-2]):
        X=G[:,i][U]
        out=np.prod(X,axis=1)*beta
        for offset,par in [(3,1),(6,1),(9,-1),(12,-1)]:
            Y=G[:,i+offset][U]
            for j in (1,2):
                v=int(line[j-1]*den/(2*math.comb(5,j)))*par
                for bits in it.combinations(range(5),j):
                    Z=X.copy()
                    Z[:,bits]=Y[:,bits]
                    out+=v*np.prod(Z,axis=1)
        alt=alt+sgn*out
    a,b=joint(q,line)
    assert np.array_equal(alt*b,a*(den*(d*l)**5))
    log('direct subset sums and two Pauli projections PASS')
def mutations():
    for A in [np.array([[2,3],[3,1]],object),np.array([[1,0],[0,-1]],object)]:
        try:pd(A)
        except (AssertionError,np.linalg.LinAlgError):pass
        else:raise ArithmeticError('not positive')
    log('indefinite tests rejected')
if __name__=='__main__':
    start=time.time()
    data=json.loads(Path(sys.argv[1]).read_text())
    q=F(data['q'])
    local_paulis(q)
    mutations()
    line=tuple(map(F,data["line"]))
    sector=data.get("sector",0)
    swap_test(line,sector)
    floor=F(data.get("floor",0))
    if floor:swap_test((-floor,F(0),F(0)),0)
    verify.apply=audited
    p,d=remainder(q,[np.array(data[v],object) for v in 'QZD'],data['den'],line,sector,floor)
    log('P exact SHA256',hashlib.sha256(json.dumps(p.tolist()).encode()).hexdigest())
