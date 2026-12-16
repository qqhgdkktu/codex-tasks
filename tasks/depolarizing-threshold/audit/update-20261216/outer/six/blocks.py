"""Outer transitions for superpositions of 2**k graph labels. Six sites."""
from search import *
from functools import lru_cache
from itertools import combinations
if not __debug__:raise SystemExit('enable assertions')
GIDS=[0,1,3,7,15,31,36,37,44,45,60,61,106,120,121,122,246,656,657,659,684,691,692,700,1880,7071]
Z=np.arange(64);weight=np.array([i.bit_count() for i in range(64)])
S=1.-2*(weight[Z[None,:]&Z[:,None]]%2)
@lru_cache(maxsize=128)
def graph(g,q=Q):
    ket=np.ones(64)/8;gx=Z*0
    for k,(i,j) in enumerate(combinations(range(6),2)):
        if (g>>k)&1:
            ket*=1.-2*((Z>>i)&(Z>>j)&1)
            gx^=((Z>>i)&1)<<j;gx^=((Z>>j)&1)<<i
    h=((1-4*q/3)**weight[Z|(gx^Z[:,None])])@S/64
    return ket[:,None]*S,h
def generate(A):
    V=np.array([0])
    for s in A:
        V=np.r_[V,V^s]
    return np.unique(V)
def span(A):
    J=generate(A)
    assert len(J)==2**len(A)
    R=Z[np.min(J[None,:]^Z[:,None],axis=1)==Z]
    assert len(J)*len(R)==64 and np.all(np.isin(R[:,None]^R,R))
    return J,R
def physical(g,A,u):
    J,R=span(A)
    return graph(g)[0][:,J]@u
def blocks(g,A,h,u,q=Q):
    """For one external h, F restricted to h+B and its largest eigenvector."""
    B=Block(g,A,h,q)
    d=len(u)
    rho=B.map(np.outer(u,u.conj()),False)
    l,V=np.linalg.eigh(rho);P=V.conj().transpose(0,2,1)
    I=B.perm
    X=np.stack([B.map(np.outer(v,u.conj()),True) for v in np.eye(d)])
    Y=(P[I]@X@V)/np.sqrt(l[I,:,None]+l[:,None,:])
    L=Y.reshape(d,-1)
    F=L.conj()@L.T
    if h==0:F-=np.outer(u,u.conj())*.5
    e,U=np.linalg.eigh(F)
    return .5-e[-1],U[:,-1],F
class Block:
    def __init__(self,g,A,h,q=Q):
        self.J,self.R=J,R=span(A)
        assert h in R
        self.perm=np.searchsorted(R,R^h)
        self.G=graph(g)[0][:,J]
        H=graph(g,q)[1]
        d=len(J);x=np.arange(d)
        i,j=np.indices((d,d))
        self.ix=((i[None]^x[:,None,None])*d+(j[None]^x[:,None,None]))
        self.c=[]
        for t in (0,h):
            Q0=H[(t^J[i]^J[j])[None,None],(R[:,None]^J)[:,:,None,None]]
            self.c.append(Q0)
    def map(self,M,ext):
        return np.einsum('reij,eij->rij',self.c[ext],M.ravel()[self.ix])
    def rev(self,Z,ext):
        return np.einsum('reij,reij->ij',self.c[ext],Z.reshape(len(self.R),-1)[:,self.ix])
    def loss(self,x,floor=0.,scale=0.):
        d=len(self.J)
        y=x.view(complex).reshape(2,d)
        norms=np.linalg.norm(y,axis=1)[:,None]
        u,v=y/norms;I=self.perm
        rho=self.map(np.outer(u,u.conj()),0)
        l,V=np.linalg.eigh(rho);P=V.conj().transpose(0,2,1)
        C=self.map(np.outer(v,u.conj()),1)
        Y=V[I]@((P[I]@C@V)/(l[I,:,None]+l[:,None,:]))@P
        E=.5-np.vdot(C,Y).real
        T=Y.conj().transpose(0,2,1)
        b=self.rev(Y,1)
        Z=self.rev(T@Y+(Y@T)[I],0)
        g=np.array([2*(Z@u-b.conj().T@v),-2*b@u])
        if floor:
            h,dh=ent(self.G@u)
            pen=(floor-h).clip(0)
            E+=scale*(pen@pen)
            g[0]-=2*scale*self.G.T@(pen@dh)
        g-=np.array([u,v])*np.sum(np.array([u,v]).conj()*g,axis=1).real[:,None]
        return E,(g/norms).ravel().view(float)
def controls():
    r=np.random.default_rng(535)
    for k in (1,2,3):
        A=[3,5,24][:k];J,R=span(A);d=len(J)
        y=r.normal(size=4*d);w=unit(r.normal(size=4*d))
        for g in [0,37,7071]:
            B=Block(g,A,R[1])
            v=unit(y.view(complex)[:d]);z=unit(y.view(complex)[d:])
            G=graph(g)[0]
            uu=G[:,J]@v;vv=G[:,J^R[1]]@z
            assert abs(B.loss(y)[0]-objective(np.stack([uu,vv]).ravel().view(float))[0])<2e-13
            dt=1.e-6
            for floor in [0.,.48]:
                fn=lambda x:B.loss(x,floor,.03)
                assert abs((fn(y+dt*w)[0]-fn(y-dt*w)[0])/(2*dt)-fn(y)[1]@w)<2e-8
            f=max([.5-blocks(g,A,h,v)[0] for h in R])
            assert abs(.5-f-exact(uu)[0])<1e-12
    a0=unit(np.array([2,1+1j]));v0=unit(np.array([2,1-1j]))
    _,_,M=blocks(3,[3],1,a0,.22)
    print('padded q=.22',np.vdot(v0,M@v0),np.vdot(v0.conj(),M@v0.conj()))
    assert np.vdot(v0,M@v0).real>.500012 and np.vdot(v0.conj(),M@v0.conj()).real<.5
    v=unit(np.array([1.,1.,1.,.09639629766787056]))
    assert abs(blocks(0,[3,5],1,v)[0])<1e-12
    assert blocks(0,[3,5],1,v,.2214)[0]>0
    print('controls PASS')
if __name__=='__main__':controls()
