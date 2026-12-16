from classes import C,pattern,critical
import numpy as np
from itertools import combinations_with_replacement
from collections import defaultdict
from pathlib import Path
import time,sys
h=.22139222*2/3
Words=np.arange(32)
A,B=np.arange(1024)//32,np.arange(1024)%32
bits=Words[:,None]>>np.arange(5)&1
codes=bits@(7**np.arange(5))
pop=np.array([i.bit_count() for i in Words])
a,b,i=np.mgrid[:32,:32,:32]
m=a^b
f=b^i
T=np.where(m&f,0.,(1-2*h)**pop[m]*h**pop[f]*(1-h)**(5-pop[m]-pop[f]))
def layout(C):
    ix=np.argsort(C,kind='stable')
    b=np.r_[0,np.flatnonzero(np.diff(C[ix]))+1,len(ix)]
    # same block order as creating dict in canonical order, sort by size then first index
    bsort=np.lexsort((ix[b[:-1]],np.diff(b)))
    L=[];R=[];U=[]
    cur=0
    for n,z in zip(*np.unique(np.diff(b),return_counts=True)):
        start=b[bsort[cur:cur+z]]; cur+=z
        g=ix[start[:,None]+np.arange(n)]
        R.append(np.repeat(g,n,axis=1).ravel())
        U.append(np.tile(g,n).ravel())
        L.append((int(z),int(n)))
    return np.concatenate(R),np.concatenate(U),L
def build(states,active=None):
    s=np.array(states)
    if active is not None:
        pairs=np.array([(i,j)for i,j in combinations_with_replacement(s,2) if i in active or j in active])
        cs=codes[pairs].sum(axis=1)
    else:cs=codes[s]
    n=len(cs);d=n*1023
    c=(codes[A]-codes[B])[1:,None]
    x,y,L=layout((c+cs).ravel())
    u,v,M=layout((c-cs).ravel())
    K=x*d+y
    Q=(u//n*n+v%n)*d+v//n*n+u%n
    R=np.argsort(K)[np.argsort(np.argsort(Q))]
    assert np.array_equal(K[R],Q)
    inv=np.argsort(R)
    w=x//n+1;z=y//n+1
    a,b,c,g=A[w],B[w],A[z],B[z]
    def target(i,j):
        return (a==c)*T[b,g,j]+(b==g)*T[c,a,j]-2*T[a,b,i]*T[c,g,j]
    if active is None:
        H=target(s[x%n],s[y%n])
        norm=1.
    else:
        F=np.zeros(32,dtype=int); F[np.array(active)]=1
        H=np.zeros(len(K))
        for t in (0,1):
            for r in (0,1):
                i,j=pairs[x%n,t],pairs[y%n,r]
                k,l=pairs[x%n,1-t],pairs[y%n,1-r]
                H+=target(i,j)*(k==l)*F[k]*((t==0)|(i!=k))*((r==0)|(j!=l))
        cnt=np.where(pairs[:,0]==pairs[:,1],1,F[pairs].sum(axis=1))
        norm=np.sqrt(cnt[x%n]*cnt[y%n])
        H=H/norm
    assert np.all(H[x==y]>0)
    # normalized Hessian
    av=np.zeros((1024,1024))
    ok=x%n==y%n
    np.add.at(av,(w[ok],z[ok]),H[ok]/n)
    U=av.copy();D=av.copy()
    p,q,N=layout((codes[A]-codes[B])[1:])
    j0=0
    for nt,size in N:
        j1=j0+nt*size*size
        ix=p[j0:j1].reshape(nt,size,size)[:,:,0]+1
        r,t=ix[:,:,None],ix[:,None,:]
        e,V=np.linalg.eigh(av[r,t])
        U[r,t]=(V/np.sqrt(e[:,None,:]))@V.transpose(0,2,1)
        D[r,t]=(V*np.sqrt(e[:,None,:]))@V.transpose(0,2,1)
        j0=j1
    def trans(Z,back=False):
        V=(D if back else U)[w,z]*ok
        res=np.empty_like(Z)
        p0=0
        for ns,size in L:
            p1=p0+ns*size*size
            X=V[p0:p1].reshape(ns,size,size)
            res[p0:p1]=(X@Z[p0:p1].reshape(ns,size,size)@X).ravel()
            p0=p1
        return res
    G=trans(H)
    assert abs(trans(G,True)-H).max()<1.e-10
    return G,R,inv,L,M,x==y,lambda P:trans(P,True)*norm
def psd(A,L,spectral=False):
    a=0;out=np.empty_like(A);m=100
    for z,l in L:
        b=a+z*l*l
        B=A[a:b].reshape(z,l,l)
        if spectral:m=min(m,np.linalg.eigvalsh(B).min())
        else:
            e,v=np.linalg.eigh(B)
            if np.min(e)>=0:out[a:b]=A[a:b]
            else:out[a:b]=((v*np.maximum(e,0)[:,None,:])@v.transpose(0,2,1)).ravel()
        a=b
    return m if spectral else out
def solve(i,active=None,steps=200,eps=1.e-5,verbose=False,relax=1.85):
    st=time.time()
    H,R,S,L,M,D,back=build(C[i],active)
    U=H-eps*D;X=U*.5
    for j in range(steps+1):
        a=psd(X,L)
        b=psd((U+X-2*a)[R],M)[S]
        err=a+b-U;X-=relax*err
        if j in (20,40,65,90,120,160,210,280,360,450,600,800,1100,1500,steps) or j%10==0 and np.linalg.norm(err)<eps*.9:
            val=psd((H-a)[R],M,True)
            if verbose:print('step',i,j,round(time.time()-st,2),np.linalg.norm(err),val,flush=True)
            if val>1.e-9:
                P=back(a+.5*val*D)
                np.savez_compressed('trial/c%i.npz'%i,active=[] if active is None else active,P=np.rint(P*2**50).astype(np.int64))
                print('pass',i,active,j,round(time.time()-st,2),val,flush=True);return True
    print('fail',i,active,steps,round(time.time()-st,2),np.linalg.norm(err),val,flush=True)

if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('python3 -B search.py CASE')
    i=int(sys.argv[1])
    if not Path('sol/c%i.npz'%i).is_file():raise SystemExit('Choose a listed certificate')
    active=np.load('sol/c%i.npz'%i)['active'].tolist() or None
    Path('trial').mkdir(exist_ok=True)
    if i in (15,36):opts=(300,1.e-4,1.95)
    elif i in (41,52,61,62,69,72,76,92):opts=(540,1.e-6,1.85)
    elif i in (26,30,34,35,38,40,46,67,80,84,85,86,94,98):opts=(800,1.e-5,1.85)
    elif i in (83,19,25,32):opts=(385,2.e-5,1.85)
    elif active:opts=(410,3.e-5,1.85)
    else:opts=(400,1.e-5,1.85)
    steps,eps,relax=opts
    if not solve(i,active,steps,eps,True,relax):raise SystemExit('No strict proposal in this run')
