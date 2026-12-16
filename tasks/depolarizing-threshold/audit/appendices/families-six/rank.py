"""Explore the three-dimensional span with two shape directions and complex weights."""
from search import np,phi,a,exact,T,unit,sys,time
from family_base import groups,side,charge,sign
from disk import mix
from itertools import permutations
def full_orbit(key,ids):
    ix={t:k for k,t in enumerate(ids)}
    used=set()
    cols=[]
    for i,j in ids:
        if (i,j) in used:continue
        obs={(mix(i,p),mix(j,p)) for p in permutations(range(3)) if key[0]==0 or p[0]==0}
        used.update(obs)
        col=[0]*len(ids)
        for t in obs:col[ix[t]]=1
        cols.append(col)
    assert used==set(ids)
    return np.array(cols).T
def inputs(z):
    p=np.eye(8)[0]+np.eye(8)[7];m=np.eye(8)[0]-np.eye(8)[7]
    A=np.array([0,1,1,0,1,0,0,z]);B=np.array([0,1,1,0,-2,0,0,0]);C=np.array([0,1,-1,0,0,0,0,0])
    return np.array([np.kron(A,p),np.kron(B,m),np.kron(C,m)])
def build(key,V):
    ids=groups()[key]
    valid=[v for v in range(64) if (*charge(v),1-sign(v))==key]
    O=full_orbit(key,ids)
    m=len(V)
    r,s=np.array(ids).T
    W=phi(np.einsum('ki,j->kij',np.eye(64)[valid],V[0]))
    C=np.stack([phi(np.einsum('ki,j->kij',np.eye(64)[valid],v))[:,r,s].T for v in V])
    def pair(i,j):
        rho=phi(np.outer(V[j],V[i]))
        S=rho[r[:,None],r]*(s[:,None]==s)+rho[s,s[:,None]]*(r[:,None]==r)
        H=S-2*C[i]@C[j].T
        if key==(0,0,0) and i==j:H=H+np.outer(r==s,r==s)/64
        return O.T@H@O
    H=np.array([[pair(i,j) for j in range(m)] for i in range(m)])
    n=H.shape[2]
    base=np.mean(np.array([H[i,i] for i in range(m)]),axis=0)
    # Whiten all output coordinates by one shared change of basis.
    X=np.linalg.inv(np.linalg.cholesky(base)).T
    if key==(0,0,1):
        e,P=np.linalg.eigh(X.T@H[0,0]@X)
        assert abs(e[0])<1e-10
        X=X@P
    H=X.T@H@X
    return H.transpose(0,2,1,3).reshape(m*n,m*n),X
def pt(X,m):
    n=len(X)//m
    return X.reshape(m,n,m,n).transpose(2,1,0,3).reshape(m*n,m*n)
def pos(X):
    e,U=np.linalg.eigh(X)
    n=(e<0).sum()
    return X-(U[:,:n]*e[:n])@U[:,:n].T
def solve(key,H,X,eps,steps):
    m=len(H)//len(X);n=len(X);N=len(H)
    kernel=key==(0,0,1)
    if kernel:
        H[0,:n]=H[:n,0]=0.
        H[0,::n]=H[::n,0]=0.
    I=np.eye(N)
    if kernel:I[0,0]=0.
    def proj(X):
        if kernel:
            X=X.copy();X[0]=0;X[:,0]=0
        return pos(X)
    H1=H-2*eps*I
    W=.5*H1
    for i in range(steps+1):
        A=proj(W)
        B=pt(proj(pt(H1+W-2*A,m)),m)
        if i in (0,5,10,20,40,80,150,300,600,1000,steps) or np.max(abs(H1-A-B))<eps*.1:
            P=A+eps*I
            if kernel:
                P[0,:]=P[:,0]=0.
                for j in range(1,m):
                    P[:n,n*j]=H[:n,n*j]
                    P[n*j,:n]=H[n*j,:n]
            Q=pt(H-P,m)
            off=int(kernel)
            q=np.linalg.eigvalsh(Q[off:,off:])[0]
            p=np.linalg.eigvalsh(P[off:,off:])[0]
            print(key,i,np.linalg.norm(A+B-H1),p,q,'sec',round(time.time()-st,2),flush=True)
            if p>1e-9 and q>1e-9:
                np.savez('rank%d%d.npz'%(key[0],key[2]),P=P,X=X)
                return True
        W+=1.75*(H1-A-B)
    return False
if __name__=='__main__':
    st=time.time()
    for arg in sys.argv[3:]:
        key=(int(arg[0]),0,int(arg[1]));h,x=build(key,inputs(.09639629766787))
        print('input',key,x.shape,'min',np.linalg.eigvalsh(h)[0],np.linalg.eigvalsh(pt(h,3))[0])
        print('solution',key,solve(key,h,x,float(sys.argv[1]),int(sys.argv[2])),flush=True)
