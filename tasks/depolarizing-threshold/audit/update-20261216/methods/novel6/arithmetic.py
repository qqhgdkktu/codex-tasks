"""Verification with Python integers in Z[w], w^2 + w + 1=0, Im(w)>0.

The arrays are pairs (real basis coefficient, w coefficient). This script reads
the witness matrices in weights.npz, but does not use a numerical eigensolver.
Running 'python -B arithmetic.py build' regenerates candidate matrices first.
"""
import numpy as np
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys
if not __debug__: raise SystemExit('enable assertions')
# key -> (six-site data, lower q, exact desired floor)
data={
    'forest_pos': (1,'.21605183948','0.39'),
    'forest_neg': (-1,'.21651174722','0.39'),
    'small_pos': ((4,1,1,-2,1),'.22037893313','.25'),
    'small_neg': ((4,1,1,-2,-1),'.22024664040','.25'),
    'twin_pos': ((35,4,8,-16,2),'.22073700437','.20'),
    'twin_neg': ((35,4,8,-16,-2),'.22069143886','.20'),
    'compact': ((12,1,3,-5,1),'.22074530111','.20'),
    'dom': ((52,6,14,-20,3),'.22075526904','.20'),
    'large': ((209,26,56,-81,12),'.22075548704','.20')
}
def state(I):
    a=np.zeros((64,1),object)
    b=a.copy()
    if type(I) is int:
        for i in [0,3,12,48]:a[i,0]=1
        a[63,0]=I
        return a,b
    m,z,t,c,d=I
    for p,q in enumerate([1,2,4]):
        a[8*7+q,0]=z
        for r in [1,2,4]:a[8*q+r,0]=m
        for r in [0,3,5,6,7]:
            k=(c if not r else d if r==7 else t)
            e=(-p if r in [0,7] else p)%3
            a[8*q+r,0]=[k,0,-k][e]
            b[8*q+r,0]=[0,k,-k][e]
    return a,b
def add(X,Y):return X[0]+Y[0],X[1]+Y[1]
def adj(X):return (X[0]-X[1]).T,-X[1].T
def mul(X,Y):
    x,y=X;a,b=Y
    return x@a-y@b,x@b+y@(a-b)
def norm(X):
    x,y=X
    return sum((x*x-x*y+y*y).ravel())
def channel(X,q):
    # Multiply Phi by (3 den(q))^6.
    p=q.numerator;d=3*q.denominator
    Z=[]
    for A in X:
        M=A.copy();I=np.arange(64)
        for k in [1,2,4,8,16,32]:
            flipped=M[I^k,:][:,I^k]
            mixed=(d-2*p)*M+2*p*flipped
            M=np.where((I[None,:]^I[:,None])&k,(d-4*p)*M,mixed)
        Z.append(M)
    return tuple(Z)
def signed(X,W,q):
    # Compute D(q) directly in integers. No use of an adjoint channel here.
    A=add(mul(adj(W),W),mul(W,adj(W)))
    p,r=mul(mul(adj(X),channel(A,q)),X)
    assert r.item()==0
    n0=p.item()*(3*q.denominator)**6
    n1=2*norm(mul(channel(W,q),X))
    assert type(n0) is int and type(n1) is int
    return n0-n1
def cuts(X):
    N=norm(X);h={};traces={}
    for s in range(1,32):
        order=tuple(j for j in range(6) if (s>>j)&1)+tuple(j for j in range(6) if not (s>>j)&1)
        if s.bit_count()>3:order=order[s.bit_count():]+order[:s.bit_count()]
        d=1<<min(s.bit_count(),6-s.bit_count())
        M=tuple(y.reshape((2,)*6).transpose(order).reshape(d,-1) for y in X)
        R=mul(M,adj(M))
        h[s]=1-Fraction(norm(R),N*N)
        T=R;tt=[]
        for _ in range(d):
            assert T[1].trace()==0
            tt.append(T[0].trace())
            T=mul(T,R)
        traces[s]=tuple(tt)
    assert len(h)==31
    return h,traces
def build():
    # OPTIONAL. Search for W. Integer verification does not call this routine.
    from search import unit,exact,phi
    w=np.exp(2j*np.pi/3);out={}
    for name,(I,left,_) in data.items():
        a,b=state(I);x=unit((a+w*b).ravel().astype(complex))
        t=1-4*float(left)/3
        v=exact(x,t)[1]
        l,P=np.linalg.eigh(phi(np.outer(x,x.conj()),t));Q=P.conj().T
        W=P@((Q@phi(np.outer(v,x.conj()),t)@P)/(l[:,None]+l[None,:]))@Q
        y=W.imag/w.imag;z=W.real-y*w.real
        out[name]=np.rint(np.stack([z,y])*2**40).astype(np.int64)
    np.savez_compressed('weights.npz',**out)
def verify():
    a=np.load('weights.npz',allow_pickle=False)
    assert sorted(a.files)==sorted(data)
    stats={}
    for key,(I,left,level) in data.items():
        x=state(I)
        assert a[key].shape==(2,64,64) and a[key].dtype.kind=='i'
        W=tuple(a[key].astype(object))
        val=signed(x,W,Fraction(left))
        h,tr=cuts(x)
        assert val<0 and min(h.values())>Fraction(level)
        print(key,'N',norm(x),'h_min',min(h.values()),'q',left,'integer numerator',val,flush=True)
        stats[key]=(norm(x),h,tr)
    for k in ['forest','small','twin']:
        N,h,tr=stats[k+'_pos'];M,g,t2=stats[k+'_neg']
        assert N==M and h==g
        if k=='forest':assert tr==t2 and min(h.values())==Fraction(2,5)
        else:
            assert all(tr[s]==t2[s] for s in tr if len(tr[s])<=4)
            assert any(tr[s]!=t2[s] for s in tr)
        print(k,'identical labeled purities',len(h),'equal spectra',sum(tr[s]==t2[s] for s in tr))
    print('EXACT CHECKS PASS')
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='build':build()
    verify()
