"""Normal second variation on all padded triples at q3. Real interval arithmetic."""
from state import root,orbits
import sys,time,numpy as np
from flint import arb as R, arb_mat as M, ctx
from itertools import product
if not __debug__:raise SystemExit('Assertions required')
start=time.time()
q,z,*w=root()
ctx.prec=144
h=2*q/3
def T(X):return X.transpose()
def arr(A):return np.array(A.tolist(),dtype=object)
def mat(A):return M(np.asarray(A).tolist())
def kron(A,B):return mat(np.kron(arr(A),arr(B)))
def col(A):return M(A.nrows()*A.ncols(),1,A.entries())
def eye(n):return mat(np.eye(n,dtype=int))
def phi(A):
    Y=arr(A); n=len(Y)
    for k in range(n.bit_length()-1):
        m=1<<k
        J=np.arange(n)^m
        mask=((J[:,None]^J[None,:])&m)==0
        Y=Y*(1-2*h)+(Y+Y[J[:,None],J[None,:]])*mask*h
    return mat(Y)
def stack(u):
    # Column k is vec Phi(|k><u|) for real u.
    f={(n,m):(1-2*h)**n*h**m*(1-h)**(5-n-m) for n in range(6) for m in range(6-n)}
    D=M(1024,32)
    for i,j,k in product(range(32),repeat=3):
        m=i^j;p=i^k
        if not (p&m):D[32*i+j,k]=u[m^k,0]*f[m.bit_count(),p.bit_count()]
    return D
def check(X):assert all(v.contains(0) for v in X.entries())
a=M(8,1,[0,1,1,0,1,0,0,z])
L=sum((mat(orb)*x for orb,x in zip(orbits,w,strict=True)),M(8,8))
W=kron(L,eye(4));F=phi(W)
K=phi(T(W)*W+W*T(W))
D=K-2*T(F)*F
check(D*kron(a,eye(4)))
def charge(i):return (i&1)-((i>>1)&1)
def par(i):return (i>>2).bit_count()%2
def tag(i,j):return (par(i)^par(j),abs(charge(i)-charge(j)))
sects=list(product(range(2),range(3)))
groups={k:[(i,j) for i,j in product(range(32),repeat=2) if tag(i,j)==k] for k in sects}
assert sum(map(len,groups.values()))==1024
def normals(t):
    basis=[M(8,1,row) for row in eye(8).tolist()]
    for i in [0,2,3,4,5,6,7]:
        x=basis[i]-basis[1]*a[i,0]
        for j,y in enumerate(([0,1,0,0],[0,0,1,0],[-t,0,0,1])):
            yield (i.bit_count()%2,int(j!=2)),kron(x,M(4,1,y))
def variation(U,x,s):
    # z = x or i*x. For i*x divide the new W column by i.
    R0=phi(x*T(U)); R1=R0+s*T(R0)
    return R1*W+W*R1-2*phi((F*U)*T(x)*s+(F*x)*T(U))
def slice5(t,sign):
    yield from normals(t)
    v=M(8,1,[2*sign-z,0,0,1,0,1,1,0])
    d=M(4,1,[1,0,0,t])
    yield (0,0),kron(v,d)
    if sign==1:
        basis=[M(8,1,row) for row in eye(8).tolist()]
        for i in [2,4,7]:yield (1,0),kron(basis[i]-basis[1]*a[i,0],d)
def blocks(t,mx=0,mz=0,ma=0):
    u=kron(a,M(4,1,[1,0,0,t]))
    C=stack(u);rho=phi(u*T(u))
    check(C*u-col(rho))
    check(rho*W+W*rho-2*phi((F*u)*T(u)))

    for s in (1,-1):
        xs=list(slice5(t,s))
        assert len(xs)==(25 if s==1 else 22)
        Y={key:[] for key in groups}
        for key,x in xs:
            check(T(x)*u)
            G=variation(u,x,s)
            for i,j in product(range(32),repeat=2):
                if tag(i,j)!=key:assert G[i,j].contains(0)
            check(T(col(W))*col(G));check(T(col(eye(32)))*col(G))
            Y[key].append((x,G))
        for key,pairs in groups.items():
            n=len(pairs)
            if not Y[key] and s==-1:continue
            R0=M([[(rho[i,k] if j==l else 0)+(rho[l,j] if i==k else 0) for k,l in pairs] for i,j in pairs])
            V=M([[C[32*i+j,k] for k in range(32)] for i,j in pairs])
            A=R0-2*V*T(V)
            for G in [eye(32),W]:
                g=M(n,1,[G[i,j] for i,j in pairs])
                check(A*g)
                A+=g*T(g)/32
            A-=eye(n)*(R(mx)*(1+t*t))+R0*R(ma)
            if Y[key]:
                X=mat(np.hstack([arr(x) for x,g in Y[key]]))
                B=M([[g[i,j] for x,g in Y[key]] for i,j in pairs])
                H=mat(np.block([[arr(A),arr(B)],[arr(T(B)),arr(T(X)*(D-K*R(mz))*X)]]))
            else:H=A
            yield (*key,s),H
def positive(A):
    a=np.array(A.tolist(),float)
    assert np.max(abs(a-a.T))<1e-10
    try:B=mat(np.linalg.inv(np.linalg.cholesky((a+a.T)/2)))
    except np.linalg.LinAlgError:return False
    H=(B*A*T(B)).tolist()
    return all(row[i]>sum(abs(x) for j,x in enumerate(row) if i!=j) for i,row in enumerate(H))
def cover(key,X,Y,Z):
    A=X;B=(Y-Z)/2;C=(Y+Z)/2-X
    valid=set()
    def test(x,y):
        if (x,y) in valid:return True
        H=A+B*((R(x)+R(y))/2)+C*(R(x)*R(y))
        if not positive(H):return False
        valid.add((x,y));return True
    def branch(a,b,lv):
        if lv>16:raise ArithmeticError((key,a,b))
        if test(a,b):
            assert test(a,a) and test(b,b)
            return [(a,b)]
        c=(a+b)/2
        return branch(a,c,lv+1)+branch(c,b,lv+1)
    parts=branch(0,1,0)
    assert len(valid)==2*len(parts)+1
    print(key,A.nrows(),len(valid),'controls',parts,'sec',round(time.time()-start,2),flush=True)
    return len(valid)
if __name__=='__main__':
    mx,mz,ma=sys.argv[1:]
    print('claim',mx,mz,ma,flush=True)
    assert positive(eye(8)*R('1.81')**2-T(L)*L)
    assert 3+z*z<R('3.01') and (1-h)**5<R('.451')
    total=dims=n=0
    for (key,X),(k,Y),(j,Z) in zip(*(blocks(t,mx,mz,ma) for t in (0,1,-1)),strict=True):
        assert key==k==j
        total+=cover(key,X,Y,Z)
        dims+=X.nrows()*(1+(key[1]==2))
        n+=1
    assert dims==2095 and n==10
    print('ALL NORMAL BLOCKS PASS',n,total,dims)
