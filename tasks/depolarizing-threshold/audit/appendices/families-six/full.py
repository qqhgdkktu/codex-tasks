"""Reduce all complex superpositions of the two triangles' ends and their 18 crossing words."""
from rank import np,sys,time,pt,pos
from search import phi
from itertools import product
from collections import defaultdict
def local(anti):
    d=defaultdict(list)
    for i,j in product(range(8),repeat=2):
        pairs=tuple(((i>>k)&1,(j>>k)&1) for k in range(3))
        if anti:
            if pairs[0]==pairs[1]:continue
            key=tuple(sorted(pairs[:2]))+(pairs[2],)
            sign=1 if pairs[0]<pairs[1] else -1
        else:key=tuple(sorted(pairs));sign=1
        d[key].append((i,j,sign))
    return list(d.values())
def basis(a,b,r):
    U=[]
    for p,q in product(local(a),local(b)):
        C=[(i*8+k,j*8+l,s*t) for i,j,s in p for k,l,t in q]
        i,j,_=C[0]
        if i.bit_count()-j.bit_count()==r:U.append(C)
    return U
def vectors(p):
    u=np.array([int(i in (7,56)) for i in range(64)])
    v=np.array([int(i.bit_count()==3 and i not in (7,56)) for i in range(64)])
    return np.array([u+v*p,v,u*np.sign(np.arange(64)-32),v*np.sign(np.array([(i>>3).bit_count() for i in range(64)])-1.5)])
def base(V,t):
    C=phi(np.array([np.einsum('ki,j->kij',np.eye(64),v)for v in V]),t)
    rho=phi(np.einsum('ik,jl->ijkl',V,V),t)
    return C,rho
def build(key,V,model):
    a,b,k=key
    U=basis(a,b,k)
    i,j,s=np.array([pair for g in U for pair in g]).T
    O=np.zeros((len(i),len(U)))
    O[np.arange(len(i)),np.repeat(np.arange(len(U)),[len(g) for g in U])]=s
    C0,rho=model
    C=np.stack([O.T@Z[:,i,j].T for Z in C0])
    def pair(r,l):
        R=rho[l,r]
        A=R[i[:,None],i]*(j[:,None]==j)+R[j,j[:,None]]*(i[:,None]==i)
        if key==(0,0,0) and r==l:A=A+np.outer(i==j,i==j)/64
        return O.T@A@O-2*C[r]@C[l].T
    H=np.array([[pair(r,l) for l in range(4)]for r in range(4)])
    n=len(U)
    X=np.linalg.inv(np.linalg.cholesky((H[0,0]+H[1,1])/2)).T
    e,P=np.linalg.eigh(X.T@H[0,0]@X)
    X=X@P;H=X.T@H@X
    return H.transpose(0,2,1,3).reshape(4*n,4*n),X,e
def solve(key,H,X,e):
    n=len(X);N=4*n
    critical=e[0]<1.e-7
    eps=.0001
    I=np.eye(N)
    U=H.copy()
    if critical:
        U[0,:n]=U[:n,0]=0.
        U[0,n::n]=U[n::n,0]=0.
        I[0,0]=0.
    H1=U-2*eps*I
    W=.5*H1
    def proj(X):
        if critical:
            X=X.copy();X[0]=0;X[:,0]=0
        return pos(X)
    for i in range(101):
        A=proj(W)
        B=pt(proj(pt(H1+W-2*A,4)),4)
        if i in (0,5,10,20,40,80,100) or np.max(abs(H1-A-B))<eps*.1:
            P=A+eps*I
            if critical:
                P[0,:n]=H[0,:n]/2;P[:n,0]=H[:n,0]/2
                P[0,n:]=P[n:,0]=0.
                P[:n,n::n]=H[:n,n::n]
                P[n::n,:n]=H[n::n,:n]
                P[0,n::n]=P[n::n,0]=H[0,n::n]/2
            Q=pt(H-P,4)
            q=np.linalg.eigvalsh(Q)[0]
            p=np.linalg.eigvalsh(P)[0]
            if p>1e-15 and q>1e-15:
                print(key,n,'solved',i,p,q,'sec',round(time.time()-st,2),flush=True)
                np.savez('full%d%d%d.npz'%key,P=P,X=X)
                return True
        W+=1.75*(H1-A-B)
    print(key,n,'FAILED',np.linalg.norm(A+B-H1),p,q,'sec',round(time.time()-st,2),flush=True)
    return False
def keys():
    return [(a,b,r) for a,b in [(0,0),(0,1),(1,1)] for r in range(4-a-b)]
if __name__=='__main__':
    st=time.time()
    V=vectors(.5197471);model=base(V,1-4*.21962429060/3)
    for key in keys():
        H,X,e=build(key,V,model)
        print(key,X.shape,e[:3],flush=True)
        solve(key,H,X,e)
