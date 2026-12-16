import os
import numpy as np
from functools import reduce
from itertools import product
q=.22139222157712458061741315580171
l=1-4*q/3
p=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])],complex)
def ph(x):
    y=x.copy().astype(complex);d=x.shape[-1]
    for j in range(d.bit_length()-1):
        m=2**j;k=d//(2*m)
        z=y.reshape(-1,k,2,m,k,2,m)
        avg=(1-l)/2*(z[:,:,0,:,:,0,:]+z[:,:,1,:,:,1,:])
        y*=l
        z[:,:,0,:,:,0,:]+=avg
        z[:,:,1,:,:,1,:]+=avg
    return y
def kron(*x):return reduce(np.kron,x)
def D(x,y):return ph(x.conj().T@y+y@x.conj().T)-2*ph(x).conj().T@ph(y)
def nm(x):return np.vdot(x,x).real
def normalize(x):return x/np.sqrt(nm(x))
def avg(v,A):return np.vdot(v,A@v).real
def sr(x):return np.sqrt(np.linalg.eigvalsh(x).clip(min=0)).sum()**2
def calc(u,W,j):
    n=u.size.bit_length()-1
    idx=np.arange(len(u)).reshape((2,)*n).swapaxes(0,j).ravel()
    v=u[idx];U=W[np.ix_(idx,idx)].reshape(2,2**(n-1),2,-1)
    w=np.einsum('iab,bxay->ixy',p,U)/2
    P=[sum(np.vdot(x,ph(s).conj().T@ph(t)@x) for x in v.reshape(2,-1)).real for s in w[1:] for t in w[1:]]
    P=np.array(P).reshape(3,3)
    G=np.array([[avg(v,np.kron(p[0],D(s,t))) for s in w[1:]] for t in w[1:]])
    B=np.array([[avg(v,np.kron(a,D(w[0],t))) for t in w[1:]] for a in p[1:]])
    M=G+2*P
    N=l*M+(1-l)*G
    U0=np.kron(p[0],w[0]);Q=W[np.ix_(idx,idx)]-U0
    a=avg(v,D(U0,U0));c=avg(v,D(Q,Q));f=avg(u,D(W,W))
    assert abs(a+2*l*np.trace(B)+c-f)<1e-8*nm(W)
    assert np.linalg.eigvalsh(a*G-B.T@B)[0]>-1e-8*nm(W)**2
    assert np.linalg.eigvalsh(G)[0]>-1e-10*nm(W)
    lb1=(1+l)*(np.trace(M)-l*sr(M))
    lb2=np.trace(M)+l*np.trace(G)-l*sr(N)-l*l*sr(G)
    lb3=c-l*l*sr(G)
    assert min(f-lb3,lb3-lb2,lb2-lb1)>-1e-8*nm(W)
    return dict(a=a,c=c,f=f,old=lb3,strong=lb2,weak=lb1,r=sr(M)/np.trace(M) if np.trace(M)>0 else 0,Btrace=np.trace(B))
def check4(u,W):
    n=len(u).bit_length()-1
    d=2**n
    basis=np.array([kron(*[p[a if i==j else 0] for i in range(n)]) for j in range(n) for a in (1,2,3)])
    z=basis.reshape(len(basis),-1).conj()@W.ravel()/np.sqrt(d)
    R=(basis@u).T
    V=R.conj().T@R
    b=avg(z,1j*V.imag)
    c=avg(z,V.real-np.eye(len(z)))
    return np.array([15*nm(W)-1200*b,120*nm(z)-310*b-240*c,176*nm(z)-230*b-314*c])
def example(h=.2,eta=.1):
    u=normalize(np.array([1 if i==0 else h if i.bit_count()==2 else 0 for i in range(32)],complex))
    W=sum(kron(*([a]*5)) for a in p[1:])
    W+=eta*sum(kron(*[p[1]-1j*p[2] if i==j else p[0] for i in range(5)]) for j in range(5))
    return u,W
if __name__=='__main__':
    for h in (.2,.25,.3,.4):
        for eta in (.1,.2,.3,.5):
            u,W=example(h,eta)
            v=calc(u,W,0)
            print(h,eta,np.round(check4(u,W),3),[round(v[k],4) for k in ('a','Btrace','c','old','strong','r','f')])
