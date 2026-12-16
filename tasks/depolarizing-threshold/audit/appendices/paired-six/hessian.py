"""Interval test for all entangled normal perturbations of two critical triples.
The only numerical proposals used by the verifier are congruence matrices.
"""
from state import root,orbits
import sys,time,numpy as np
from flint import arb as R, arb_mat as M, acb_mat as CM, acb as C, ctx
from itertools import product
if not __debug__:raise SystemExit("Assertions required")
clock=time.time()
def log(*a):print(*a,'sec',round(time.time()-clock,3),flush=True)
def matrix(A):return M(np.asarray(A).tolist())
def arr(A):return np.array(A.tolist(),dtype=object)
def eye(d):return matrix(np.eye(d,dtype=int))
def T(A):return A.transpose()
def kron(A,B):return matrix(np.kron(arr(A),arr(B)))
def col(A):return M(A.nrows()*A.ncols(),1,A.entries())
def cat(A):return matrix(np.hstack([arr(a) for a in A]))
def dot(A,B):return (T(A)*B)[0,0]
def norm(A):return dot(A,A).sqrt()
def prod(A,B):return A*B+B*A
def phi(A):
    Y=arr(A)
    for k in (1,2,4):
        J=np.arange(8)^k
        mask=((J[:,None]^J[None,:])&k)==0
        Y=Y*(1-2*h)+(Y+Y[J[:,None],J[None,:]])*mask*h
    return matrix(Y)
def audit(A):
    assert all(v.contains(0) for v in A.entries())
def spectral(rho):
    E=eye(8).tolist()
    e=[M(8,1,v) for v in E]
    P=[];lam=[]
    for i,j,k,l in [(0,3,5,6),(7,1,2,4)]:
        a,b,c,d=rho[i,i],rho[i,j],rho[j,j],rho[j,k]
        x,y=a,c+2*d
        delta=((x-y)**2+12*b*b).sqrt()
        for s in (-1,1):
            t=(x+y+s*delta)/2
            g=e[i]*(3*b)+(e[j]+e[k]+e[l])*(t-x)
            P.append(g/norm(g));lam.append(t)
        P.extend([(e[j]-e[k])/R(2).sqrt(),(e[j]+e[k]-2*e[l])/R(6).sqrt()])
        lam.extend([c-d,c-d])
    P=cat(P)
    audit(T(P)*P-eye(8));audit(T(P)*rho*P-matrix(np.diag(lam)))
    assert min(lam)>0
    return P,lam
def pd(A,bound,tag):
    n=A.nrows()
    x=np.array(A.tolist(),complex)
    assert np.max(abs(x-x.conj().T))<1.e-10
    print(tag,'smallest eigenvalue estimate',np.linalg.eigvalsh(x)[0],flush=True)
    x=x-np.eye(n)*float(bound)
    x=(x+x.conj().T)/2
    B=np.linalg.inv(np.linalg.cholesky(x))
    if type(A)==M:
        B=matrix(B.real)
        V=B*(A-bound*eye(n))*T(B)
    else:
        B=CM(B.tolist())
        V=B*(A-bound*CM(eye(n)))*T(B).conjugate()
    L=V.tolist()
    margin=min(L[i][i].real-sum(abs(v) for j,v in enumerate(row) if i!=j) for i,row in enumerate(L))
    log(tag,'certified margin after congruence',margin.str(7),'for bound',bound.str(7))
    assert margin>0
q,z,*w=root()
ctx.prec=144
h=2*q/3
e=[M(8,1,row) for row in eye(8).tolist()]
a=e[1]+e[2]+e[4]+e[7]*z
a=a/norm(a)
L=sum((matrix(orb)*x for orb,x in zip(orbits,w)),M(8,8))
b=2*phi(L)*a
L=L/norm(b); b=b/norm(b)
rho=phi(a*T(a))
audit(prod(rho,L)-phi(b*T(a)));audit(2*phi(L)*a-b)
P,lam=spectral(rho)
def sp(X):return T(P)*X*P
N=[e[i]-e[1]*(a[i,0]/a[1,0]) for i in [0,2,3,4,5,6,7]]
N=cat(N)
# Basis for a perpendicular cross a perpendicular.
Z=kron(N,N)
assert N.ncols()==7 and Z.ncols()==49
u=kron(a,a); V=cat([kron(b,a),kron(a,b)])
def transform(i):return M(8,1,[N[j,i] for j in range(8)])
def spectral_data():
    # Flatten in the order (i,j) from block 1 then (k,l) from block 2.
    H=[sp(phi(x*T(a))) for x in e]
    X=[transform(i) for i in range(7)]
    A=[phi(x*T(a)) for x in X]
    B=[sp(phi(b*T(x))-prod(T(y),L)) for x,y in zip(X,A)]
    C0=[-sp(prod(y,L)) for y in A]
    A=[sp(y) for y in A]
    H=cat(list(map(col,H)))
    A=cat(list(map(col,A)))
    B=cat(list(map(col,B)))
    C0=cat(list(map(col,C0)))
    C6=kron(H,H)
    blocks=[]
    for side in range(2):
        op=lambda x,y:kron(x,y) if side==0 else kron(y,x)
        D=op(C0,A)
        E=op(B,cat([col(T(sp(phi(x*T(a))))) for x in X]))
        blocks.extend([D+E,D-E])
    G=cat([C6]+blocks)
    log('built',G.nrows(),G.ncols())
    U=G.tolist()
    for row,(i,j,k,l) in zip(U,product(range(8),repeat=4)):
        v=1/(lam[i]*lam[k]+lam[j]*lam[l])
        for r,y in enumerate(row):row[r]=v*y
    J=M(U)
    del U
    log('weighted')
    return T(G)*J
D=spectral_data()
log('Gram')
def sub(M0,i,j):
    n=[0,64,113,162,211,260]
    return M([[M0[a,b] for b in range(n[j],n[j+1])] for a in range(n[i],n[i+1])])
F=sub(D,0,0)
H=(eye(64)+u*T(u))/2-F
audit(H*V)
S=H+V*T(V)
pd(S,R('0.005'),'lifted base')
Y=S.inv()
B=phi(L)
W=[kron(B,eye(8)),kron(eye(8),B)]
RHS=[W[i//2]*Z+sub(D,0,i+1) for i in range(4)]
for X in RHS:audit(T(V)*X)
def response(i,j):
    if i==j:
        op=phi(prod(T(L),L))
        return kron(op,eye(8)) if i==0 else kron(eye(8),op)
    return 2*T(W[i])*W[j]
blocks=[]
for i in range(4):
    row=[]
    for j in range(4):
        B0=T(Z)*response(i//2,j//2)*Z
        U=B0-sub(D,i+1,j+1)-T(RHS[i])*Y*RHS[j]
        row.append(arr(U)*C((1j)**((j%2)-(i%2))))
    blocks.append(row)
# Real perturbation coefficients allow symmetrization by transpose on each block.
C0=np.block(blocks).reshape(2,98,2,98)
C0=(C0+C0.transpose(0,3,2,1))/2
C0=CM(C0.reshape(196,196).tolist())
pd(C0,R('.005'),'normal mode matrix')
print('BOTH MATRIX CHECKS PASS')
if '--export' in sys.argv:
    np.savez('audit.npz',G=np.array(C0.tolist(),complex),Z=np.array(Z.tolist(),float),S=np.array(S.tolist(),float),u=np.array(u.tolist(),float),V=np.array(V.tolist(),float))
