from exact3 import *
def genorbits():
    d={}
    for i,j in it.product(range(8),repeat=2):
        if (i^j).bit_count()%2:
            d.setdefault((i.bit_count(),j.bit_count(),(i&j).bit_count()),np.zeros((8,8),int))[i,j]=1
    return np.stack(list(d.values()))
orbits=genorbits()
A=np.array([0,1,1,0,1,0,0,0])
Z1=np.array([0,0,0,0,0,0,0,1])
T3=kron(J,J,J)
def spinbasis(j):
    V=np.stack(high[j]);cols=[V]
    for k in range(1,2*j+2):
        cols.append(cols[-1]@lower(5).T//k)
    return np.stack(cols,axis=1)
spins=[spinbasis(j) for j in range(3)]
def rows4(js):
    return np.array([a for a in it.product(*(range(sizes[j]) for j in js)) if not all(scalar[j][k] for j,k in zip(js,a)) and sum(odd[j][k] for j,k in zip(js,a))%2==0])
def word(k):
    return [(0,0,0),(1,1,1),(1,0,0),(0,1,1)][k]
def coeffs(k):
    bs=word(k)
    x=np.zeros((40,32,32,32),int)
    for i,W in enumerate(orbits):
        for v in it.product(range(2),repeat=3):
            u=[(T3 if b else np.eye(8,dtype=int))@[A,Z1][h] for b,h in zip(bs,v)]
            x[4*i+sum(v)]+=kron((W@T3.T).ravel(),*u).reshape(*([2]*15)).transpose([i+3*j for i in range(3) for j in range(5)]).reshape(32,32,32)
    y=kron(J.ravel(),*[J[:,0] if b else I[:,0] for b in bs])
    # For every input coefficient the three contractions have at most 32^3
    # summands and each spectator contraction has at most 32.
    assert int(np.max(abs(x)))<=3 and all(np.max(abs(t))<=6 for t in spins)
    return x,[a@y for a in spins]
@lru_cache(None)
def triple(C0,js):
    x=xs[C0]
    h=[spins[j] for j in js]
    v=np.einsum('iab,jcd,kef,nbdf->nijkace',*h,x,optimize=True)
    return v.reshape(40,*[sizes[j] for j in js],-1)
def pencil(js,k,idx=None):
    if idx is None:idx=rows4(js)
    arr=[]
    for l,j in enumerate(js):
        if not np.any(ys[k][j]):continue
        X=triple(k,js[:l]+js[l+1:])
        v=X[(slice(None),*np.delete(idx,l,axis=1).T)]
        for y in ys[k][j].T:
            if not np.any(y):continue
            u=v*y[idx[:,l]][None,:,None]
            arr.append(u[:,:,np.any(u,axis=(0,1))])
    return np.concatenate(arr,axis=2) if arr else np.zeros((40,len(idx),0),int)
def setup():
    global xs,ys
    xs,ys=zip(*(coeffs(k) for k in range(4)))
