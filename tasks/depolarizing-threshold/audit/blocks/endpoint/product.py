from pathlib import Path
import numpy as np
import ctypes, tempfile, subprocess, os
from functools import lru_cache
@lru_cache(None)
def prepare():
    with tempfile.TemporaryDirectory() as tmp:
        name=Path(tmp)/'dot.so'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-pthread','-shared','-fPIC',str(Path(__file__).with_name('dot.cpp')),'-o',str(name)],check=True)
        lib=ctypes.CDLL(str(name))
        fun=lib.product
        fun.argtypes=[ctypes.c_int]*3+[ctypes.c_void_p]*3
        fun.restype=None
        return fun
def mm(A,B):
    if os.environ.get('C11_INTEGER')!='1':return A@B
    m,k=A.shape;k2,n=B.shape
    assert k==k2 and max(m*k,m*n,k*n)<2**30
    X=np.ascontiguousarray(A,np.int32)
    Y=np.ascontiguousarray(B,np.int32)
    assert np.array_equal(X,A) and np.array_equal(Y,B)
    R=np.empty((m,n),np.int64)
    prepare()(m,n,k,X.ctypes.data,Y.ctypes.data,R.ctypes.data)
    assert np.max(abs(R))<2**53
    return R.astype(np.float64)
