"""Five spin-1/2 legs: W_row, W_col, current input, auxiliary 2, auxiliary 3."""
import itertools as it, math, numpy as np
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
base=Path(__file__).resolve().parent
I=np.eye(2,dtype=int);J=np.array([[0,1],[-1,0]])
E=np.eye(4,dtype=int).reshape(4,2,2)
def kron(*args):
 z=1
 for x in args:z=np.kron(z,x)
 return z
def lower(n):
 return sum(kron(*([I]*k+[E[2]]+[I]*(n-k-1))) for k in range(n))
def raw():
 # unnormalized highest weights, W singlet and triplet, then input spin 1/2 doublet and 3/2
 s=J.ravel();p=E[0].ravel();z=(E[1]+E[2]).ravel();m=E[3].ravel()
 a,b=I
 h=kron(a,p);u=kron(a,z)-2*kron(b,p);v=kron(a,s)
 D=lower(3);h1=D@h;h2=D@h1//2
 def mid(f):return 2*kron(p,D@f)-kron(z,f)
 high=[[kron(s,u),kron(s,v),mid(u),mid(v),kron(p,h2)-kron(z,h1)+3*kron(m,h)],
       [kron(s,h),kron(p,u),kron(p,v),2*kron(p,h1)-3*kron(z,h)],
       [kron(p,h)]]
 # for close-to-lowest j in 1x3/2: raising h2=2h1, z=2p, h1=3h, m=z.
 R=lower(5)
 mats=[];norms=[];dims=[];lab=[];vv=[]
 for j,g in enumerate(high):
    t=2*j+1
    V=np.stack(g);w=(V*V).sum(axis=1)
    assert not (V@R).any()
    cols=[V]
    for k in range(1,t+1):
        H=cols[-1]@R.T
        assert not (H%k).any()
        cols.append(H//k)
    for k,X in enumerate(cols):
        assert np.array_equal(X@X.T,np.diag(w*math.comb(t,k)))
        vv.extend(X)
    for a,b in it.product(range(len(g)),repeat=2):
        mats.append(sum((60//math.comb(t,k))*np.outer(X[a],X[b]) for k,X in enumerate(cols)))
        norms.append(3600*w[a]*w[b]);dims.append(t+1);lab.append((j,a,b))
 vv=np.stack(vv)
 assert np.array_equal(vv@vv.T,np.diag((vv*vv).sum(axis=1)))
 return high,np.stack(mats),np.array(norms),np.array(dims),lab
high,rawB,N,ds,labels=raw()
sizes=[len(g) for g in high]
B=rawB/np.sqrt((N*ds)[:,None,None])
tr=np.array([labels.index((j,b,a)) for j,a,b in labels])
scalar=[[True,True,False,False,False],[True,False,False,False],[False]]
odd=[[False,True,False,True,False],[False,False,True,False],[False]]
def swap(x,y):
 return np.eye(32,dtype=int).reshape(2,2,2,2,2,32).swapaxes(x,y).reshape(32,32)
S12=swap(2,3);S23=swap(3,4)
for j,g in enumerate(high):
 for a,v in enumerate(g):
    assert np.array_equal(S23@v,(-1)**odd[j][a]*v)
    assert np.array_equal(swap(0,1)@v,(-1)**scalar[j][a]*v)
def spin(A,which):
 p=np.arange(10)
 for i in which:p[i],p[5+i]=p[5+i],p[i]
 R=A.reshape(-1,*([2]*10)).transpose([0]+[1+k for k in p]).reshape(-1,32,32)
 U=kron(*[J if i in which else I for i in range(5)])
 return U@R@U.T
def flip(bits):
 X=spin(B,bits).reshape(42,-1)
 G=B.reshape(42,-1)@X.T
 assert np.max(abs(G.T@B.reshape(42,-1)-X))<1e-12
 return np.where(abs(G)>1e-12,G,0.)
def target(q):
 t=1-4*q/3
 T=lambda X:t*X+(1-t)*np.trace(X)*I/2
 M=np.zeros((3,8,8))
 for a,b,c,d in it.product(range(2),repeat=4):
    i=4*a+2*b;j=4*c+2*d
    M[:,i:i+2,j:j+2]=[(a==c)*T(E[2*b+d]),(b==d)*T(E[2*c+a]),T(E[2*b+a])@T(E[2*c+d])]
 U=kron(I,J,I,I,I)
 V=(U@np.kron(M,np.eye(4))@U.T).reshape(3,-1)
 x=V@B.reshape(42,-1).T
 assert np.max(abs(x@B.reshape(42,-1)-V))<1e-12
 return x
def trans(j):
 H=np.stack(high[j]);H=H/np.linalg.norm(H,axis=1)[:,None]
 T=H@S12@H.T
 return np.where(abs(T)>1e-12,T,0.)
if __name__=='__main__':
 for j in range(3):print(trans(j))
 for bits in [(2,),(3,4),(2,3,4)]:
    G=flip(bits);print(bits,np.count_nonzero(G),np.count_nonzero(G,axis=1))
 print(target(.22).shape)
