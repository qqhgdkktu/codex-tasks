from build5 import *
from ctypes import CDLL,c_int,c_void_p
import subprocess as sub
def gamma(x,h,wt,lut):
    lib=CDLL('./g.so')
    fun=lib.build
    fun.restype=c_int
    fun.argtypes=[c_void_p,c_void_p,c_int]+[c_void_p]*6+[c_int]
    n=len(h);t0=time.time()
    for nn in (15000000,40000000):
        a,b,c=np.empty(n+1,np.int32),np.empty(nn,np.int32),np.empty(nn)
        f=lambda t:c_void_p(t.ctypes.data)
        p=fun(f(x),f(h),n,f(lut),f(wt),f(rows),f(a),f(b),f(c),nn)
        if p>=0:break
    assert p>0
    Y=sp.csr_matrix((c[:p].copy(),b[:p].copy(),a),shape=(n,n))
    k=np.random.default_rng(116).normal(size=n)
    log('built',p,'norm',np.linalg.norm(Y@(Y@k)-k),'sec',time.time()-t0)
    assert np.linalg.norm(Y@(Y@k)-k)<1e-8
    return Y
def main():
    sub.run([os.getenv('CXX','c++'),'-std=c++17','-O3','-ffp-contract=off','-fPIC','-shared','gamma.cpp','-o','g.so'],check=True)
    b=np.load('basis.npz')
    h=b['tup'].astype(np.int32);wt=b['weights'];lut=b['lut']
    A=sp.load_npz('M.npz')
    G=gamma(flip((2,3,4)),h,wt,lut)
    Y=tidy(A.T@G@A)
    v=np.random.default_rng(17).normal(size=21131)
    log('all',Y.nnz,np.linalg.norm(Y@(Y@v)-v))
    assert np.linalg.norm(Y@(Y@v)-v)<1e-8
    sp.save_npz('R.npz',Y,compressed=False)
    sp.save_npz('G.npz',G,compressed=False)
    Q=flip((2,))
    _,t=sp.csgraph.connected_components(sp.csr_matrix(Q),directed=False)
    mask=np.array([min(j,t[tr[i]]) for i,j in enumerate(t)])
    for i,grp in enumerate(([10],[2,11],[])):
        select=np.isin(mask,grp) if i<2 else ~np.isin(mask,[10,2,11])
        z=np.where(select[:,None],Q,np.eye(42))
        assert np.allclose(z,z.T)
        T=gamma(z,h,wt,lut)
        sp.save_npz(f'Z{i}.npz',T,compressed=False)
if __name__=='__main__':main()
