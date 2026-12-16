"""Numerical audit, without relying on signs of approximate eigenvalues for the cover."""
from pathlib import Path
import numpy as np
from tempfile import TemporaryDirectory
import subprocess as sp
from itertools import product
import sys
base=Path(__file__).resolve().parent
def compiled():
    with TemporaryDirectory() as d:
        d=Path(d)
        src=(base/'matrix.h').read_text()
        assert src.count('return A.pd();')==1
        src=src.replace('return A.pd();','return true;')
        main=r"""
#include <cstdio>
int main(){
    Work w;Frame f;P a,b;Node r;int mode;
    while(scanf("%d",&mode)==1){
        for(auto& d:a)require(scanf("%lf",&d)==1,"a");
        for(auto& d:b)require(scanf("%lf",&d)==1,"b");
        for(auto& d:r)require(scanf("%lf",&d)==1,"r");
        const auto m=gr.input(a,b,r);
        gr.set(f,gr.rho(gr.input(a,a,r)),mode);
        require(w.test(f,m,mode),"test failed");
        fwrite(f.z,sizeof(Z),4096,stdout);
        fwrite(w.A.r,sizeof(double),16384,stdout);
        fwrite(w.A.i,sizeof(double),16384,stdout);
    }
}
"""
        (d/'check.cpp').write_text(src+main)
        sp.run(['clang++','-Wno-deprecated-declarations','-O3','-ffp-contract=off','-std=c++17','-framework','Accelerate','check.cpp','-o','probe'],cwd=d,check=True)
        rng=np.random.default_rng(20261216)
        items=[]
        for i in range(12):
            a=np.array([1.,.4,.22,.11])+rng.normal(0,.04,4)
            b=a if i%2==0 else a+rng.normal(0,.03,4)
            r=np.array([.32,.93,.12])+rng.normal(0,.12,3);r/=np.linalg.norm(r)
            if i%2:r*=1.00001
            for mode in [0,1]:items.append((mode,a,b,r))
        data=''.join(' '.join([str(m),*map(str,a),*map(str,b),*map(str,r)])+'\n' for m,a,b,r in items)
        out=sp.check_output([str(d/'probe')],input=data.encode())
        return items,np.frombuffer(out,dtype=np.float64).reshape(len(items),-1)
def words():
    q=.2213922215771245806174
    X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1.])
    t=[np.eye(2),X,1j*X@Z,Z];p=[1-q,q/3,q/3,q/3]
    for i,j,k in product(range(4),repeat=3):
        yield p[i]*p[j]*p[k],np.kron(np.kron(t[i],t[j]),t[k])
P=list(words())
def channel(X):return sum(t*(p@X@p.conj().T) for t,p in P)
def embed(a):
    w=np.zeros(8);w[[1,2,4,7]]=a
    return np.column_stack((w,w[::-1]))
def verify():
    I=np.eye(8);one=I.ravel()
    B=channel(np.eye(64).reshape(64,8,8)).reshape(8,8,64).transpose(2,0,1)
    items,out=compiled()
    dif=[];sc=[];bad=[]
    for n,((mode,a,b,r),row) in enumerate(zip(items,out)):
        z=row[:8192].view(np.complex128).reshape(64,64)
        U=np.triu((row[8192:8192+16384]+1j*row[8192+16384:]).reshape(128,128))
        obs=U+np.triu(U,1).conj().T
        x,y,h=r; J=np.array([[1+h,x-1j*y],[x+1j*y,1-h]])/2
        A=embed(a)@J@embed(b).T
        A=(A+A.conj().T)/2
        rho=channel(A)
        L=np.kron(rho,I);R=np.kron(I,rho.T);d=L-R
        CCT=np.einsum('iab,cb,jac->ij',B,A,B.conj(),optimize=True)
        beta=.5 if mode else 1.;m=1+1/beta;k=2*m
        V=R@z+z.conj().T@R-z.conj().T@(L+m*R)@z
        top=L+(k-1)*R-k*CCT+np.outer(one,one)/8
        M=np.block([[top,d],[d,L+(beta-m)*R+(1+beta-(beta-m)*m)*V]])
        dif.append(np.max(abs(obs-M)))
        bad.append(np.max(abs(top-obs[:64,:64].conj())))
        if np.array_equal(a,b):
            S=L+R
            H=(1+beta)/2*R@S@S@np.linalg.inv(L@L+beta*L@R+(1+beta)*R@R)
            sc.append(np.max(abs(top-d@np.linalg.solve(M[64:,64:],d)-np.outer(one,one)/8-k*(H-CCT))))
    print('Pauli expansion on',len(items),'polarized matrices, max error',max(dif))
    print('Rational operator at contact on',len(sc),'directions, max error',max(sc))
    print('Conjugation sign mutation, max discrepancy',max(bad))
    assert max(dif)<1e-11 and max(sc)<1e-10 and max(bad)>.01
if __name__=='__main__':verify()
