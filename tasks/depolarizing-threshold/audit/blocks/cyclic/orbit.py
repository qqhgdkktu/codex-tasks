"""Cyclic orbit search for the full input-amplitude phases."""
from search import phi, np,sys,time
from pathlib import Path
def rot(x,L):
    mask=(1<<L)-1
    return (x&~mask)|(((x<<1)|(x>>(L-1)&1))&mask)
def orbits(ids,L):
    seen=set()
    for x in ids:
        if x in seen:continue
        t=x;o=[]
        while t not in seen:
            o.append(t);seen.add(t)
            t=tuple(rot(v,L) for v in t)
        assert t==x
        yield o
    assert seen==set(ids)
def data(n,L,r,m,k,p=0):
    d=2**n
    st=[(a,) for a in range(d) if (a.bit_count()%2==0 if r==8 else a.bit_count()==r)]
    U=[[a for a, in g] for g in orbits(st,L) if len(g)*p%L==0]
    valid=[a for a in range(d) if (a.bit_count()%2==m if r==8 else a.bit_count()==r+m)]
    ids=[(a,b) for a in range(d) for b in range(d) if ((a.bit_count()-b.bit_count())%2==m if r==8 else a.bit_count()-b.bit_count()==m)]
    T=[g for g in orbits(ids,L) if len(g)*k%L==0]
    return U,valid,ids,T
def adj(x):return x.conj().swapaxes(-2,-1)
def build(n,L,r,m,k,p=0,q=.22139222):
    d=2**n
    if m>=8:m=m-10
    U,valid,ids,T=data(n,L,r,m,k,p)
    w=np.exp(2j*np.pi/L)
    t=1-4*q/3
    a,b=np.array(ids).T
    V=np.zeros((len(U),d),complex)
    O=np.zeros((len(ids),len(T)),complex)
    ix={e:i for i,e in enumerate(ids)}
    for j,g in enumerate(U):V[j,g]=w**(p*np.arange(len(g)))
    for j,g in enumerate(T):O[[ix[i] for i in g],j]=w**(k*np.arange(len(g)))
    C=np.stack([phi(np.einsum('ki,j->kij',np.eye(d)[valid],v.conj()),t)[:,a,b].T for v in V])
    def pair(i,j):
        rho=phi(np.outer(V[j],V[i].conj()),t)
        H=rho[a[:,None],a]*(b[:,None]==b)+rho[b,b[:,None]]*(a[:,None]==a)-2*C[i]@adj(C[j])
        if m==0 and i==j:H=H+np.outer(a==b,a==b)/d
        return adj(O)@H@O
    l=len(V);h=len(T)
    H=np.array([[pair(i,j) for j in range(l)] for i in range(l)])
    rng=np.random.default_rng(m+42)
    x=rng.normal(size=l)+1j*rng.normal(size=l);y=rng.normal(size=h)+1j*rng.normal(size=h)
    u=x@V;W=np.zeros((d,d),complex);W[a,b]=O@y
    f=np.vdot(u,phi(adj(W)@W+W@adj(W),t)@u)-2*np.linalg.norm(phi(W,t)@u)**2+np.vdot(x,x)*abs(np.trace(W))**2/d
    assert abs(f-np.vdot(x,(y.conj()@H@y)@x))<1e-10*max(1,abs(f))
    base=np.mean(np.array([H[i,i] for i in range(l)]),axis=0)
    X=adj(np.linalg.inv(np.linalg.cholesky(base)))
    H=adj(X)@H@X
    return H.transpose(0,2,1,3).reshape(l*h,l*h),X
def pt(X,m):
    n=len(X)//m
    return X.reshape(m,n,m,n).transpose(2,1,0,3).reshape(m*n,m*n)
def pos(X):
    e,U=np.linalg.eigh(X); c=(e<0).sum()
    return X-(U[:,:c]*e[:c])@adj(U[:,:c])
def solve(key,H,X,eps,steps):
    m=len(H)//len(X);N=len(H)
    I=np.eye(N)
    H1=H-2*eps*I
    W=.5*H1
    for i in range(steps+1):
        A=pos(W)
        B=pt(pos(pt(H1+W-2*A,m)),m)
        if i in (0,5,10,20,40,80,150,300,600,1000,steps) or np.max(abs(H1-A-B))<eps*.1:
            P=A+eps*I
            Q=pt(H-P,m)
            q=np.linalg.eigvalsh(Q)[0]
            print(key,i,len(H),np.linalg.norm(A+B-H1),q,'sec',round(time.time()-st,2),flush=True)
            if q>1e-9 and np.linalg.eigvalsh(P)[0]>1e-9:
                np.savez(key+'.npz',P=P,X=X)
                return True
        W+=1.75*(H1-A-B)
    return False
if __name__=='__main__':
    st=time.time()
    for arg in sys.argv[3:]:
        key=list(map(int,arg))
        h,x=build(*key)
        if max(abs(x.imag).max(),abs(h.imag).max())<1.e-12:x=x.real;h=h.real
        print('input',arg,x.shape,'min',np.linalg.eigvalsh(h)[0],np.linalg.eigvalsh(pt(h,len(h)//len(x)))[0],flush=True)
        print('solution',arg,solve(arg,h,x,float(sys.argv[1]),int(sys.argv[2])),flush=True)
