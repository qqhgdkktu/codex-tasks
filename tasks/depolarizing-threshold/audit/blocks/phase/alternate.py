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
    # Evaluate the 1 + 5 + 10 swap operators individually.
    eye=np.eye(32,dtype=int)
    tau=swap(3,4)
    if sector==3:
        P=[eye-swap(0,1),eye+swap(0,1)]
        T=[eye,eye-swap(1,2),swap(0,2)]
        G,d=encode(np.stack([a@b@c for b in T for a in P for c in P]))
        U=np.array(alternate_table()[0])
        c,u,v=line
        den=math.lcm(c.denominator,u.denominator,v.denominator)
        out=np.zeros(len(U),object)
        for j,z in enumerate([c-v,16*(u+v),16*(v-u)]):
            for a,b in it.product(np.eye(5,dtype=int),repeat=2):
                out+=int(z*den)*np.prod(G[U,4*j+2*a+b],axis=1)
        v,r=adjust(line,sector)
        assert np.array_equal(v*(den*(4*d)**5),out*r)
        log("Both weight-one projections and mutual phases PASS")
        return
    if sector==2:
        G,d=encode(np.stack([eye-swap(0,1),eye-swap(0,2)-swap(1,2)]))
        U=np.array(alternate_table()[0])
        x=sum(np.prod(G[U,a],axis=1) for a in np.eye(5,dtype=int))
        v,r=adjust(line,sector)
        assert np.array_equal(v*(d**5*16*line[0].denominator),x*(r*line[0].numerator))
        print("local commutator via three transpositions PASS",flush=True)
        return
    if sector==0:
        G,d=encode(np.stack([eye,tau]))
    else:
        assert sector==1
        H=swap(0,1)
        G,d=encode(np.stack([eye-H,(eye-H)@tau,eye+H,(eye+H)@tau]))
        d*=2
    terms=[(line[0],())]+[(line[h]/math.comb(5,h),v) for h in [1,2] for v in it.combinations(range(5),h)]
    words=alternate_table()[0]
    e=math.lcm(*(x.denominator for x,b in terms))
    U=np.array(words)
    s=np.zeros(len(U),object)
    for x,b in terms:
        a=np.array([i in b for i in range(5)],int)
        if sector==0:
            s+=int(x*e)*np.prod(G[U,a],axis=1)
        else:
            for i in range(5):
                loc=a.copy()
                loc[i]+=2
                s+=int(x*e)*np.prod(G[U,loc],axis=1)
    v,r=adjust(line,sector)
    assert np.array_equal(s*r,v*(d**5*e))
    print("16 direct swap terms PASS",flush=True)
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
