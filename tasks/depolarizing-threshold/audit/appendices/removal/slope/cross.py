"""Numerical cross-check of the tangent on pure inputs against a full spectral calculation."""
from pathlib import Path
import subprocess as sp
import tempfile
import numpy as np
rng=np.random.default_rng(16)
t=1-4*.2213922215771245806174/3
q=.2213922215771245806174
# Independent real Pauli masks, acting by conjugation on matrices.
def phi(M):
    Y=np.zeros_like(M)
    for x in range(8):
        for z in range(8):
            w=(x|z).bit_count()
            P=np.array([[(-1)**((j&z).bit_count()) if j^k==x else 0 for j in range(8)] for k in range(8)])
            Y+=(q/3)**w*(1-q)**(3-w)*(P@M@P.T)
    return Y
def ref(u,beta):
    r,P=np.linalg.eigh(phi(np.outer(u,u.conj())))
    C=P.T.conj()@phi(np.einsum('ki,j->kij',np.eye(8),u.conj()))@P
    i,j=r[:,None],r[None,:]
    K=np.einsum('aij,bij,ij->ab',C.conj(),C,2/(i+j)+4*beta*i/(i+j)**2-(1+beta)/j)
    return K+np.outer(u,u.conj())
if not __debug__:raise RuntimeError('No -O')
with tempfile.TemporaryDirectory() as work:
    src=Path('chamber.cpp').read_text().split('int main(')[0]
    src=src.replace('    // Cholesky is a proposal.', '''    rep(i)rep(j)printf("%.17g %.17g ",B[i][j].real(),B[i][j].imag());puts("");\n    // Cholesky is a proposal.''')
    src=src.replace('eta=1e-8','eta=0.')
    words=[np.array([0,1,0,0,0,0,.095,0],complex)]
    for i in range(11):
        u=rng.normal(size=8)+1j*rng.normal(size=8)
        words.append(u/np.linalg.norm(u))
    src+='''
int main(){
    V u;while(true){
        for(auto& c:u){double x,y;if(scanf("%lf %lf",&x,&y)!=2)return 0;c=z(x,y);}
        Trial t;center(u,t);accept(u,u,t);
    }
}
'''
    for beta in (.8,.93):
        exe=Path(work)/'check'
        cpp=Path(work)/'cross.cpp';cpp.write_text(src.replace('alpha=.8,','alpha='+str(beta)+','))
        sp.run(['clang++','-std=c++17','-O3','-ffp-contract=off',str(cpp),'-framework','Accelerate','-o',str(exe)],check=True)
        a=sp.run([str(exe)],input=' '.join(map(str,np.stack(words).view(float).ravel())),text=True,check=True,capture_output=True)
        actual=np.fromstring(a.stdout,sep=' ').view(complex).reshape(len(words),8,8)
        correct=np.stack([ref(u,beta) for u in words])
        error=abs(actual-correct).max()
        print('alpha',beta,'largest absolute error',error,'control eigenvalue',np.linalg.eigvalsh(correct[0])[0])
        assert error<1e-10
        assert (np.linalg.eigvalsh(correct[0])[0]>0)==(beta==.8)
