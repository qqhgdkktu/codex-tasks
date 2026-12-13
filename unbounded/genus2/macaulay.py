"""Degree-six linear check that F, E and q share no curve, avoiding Groebner bases."""
from geometry import *
def monoms(n):
 return [(i,j,n-i-j) for i in range(n+1) for j in range(n-i+1)]
BASE=monoms(6)
def cols(f,d,p,r):
 D={tuple(k):c for k,c in f.dict().items()}
 out=[]
 for m in monoms(6-d):
    vec=[]
    for a in BASE:
        target=list(i-j for i,j in zip(a,m))
        target.insert(r,0)
        vec.append(D.get(tuple(target),0))
    out.append(vec)
 return out
def nonglobal(F,V,p):
 L=GF(p)
 for u in range(1,20):
    D=R.change_ring(L)
    x,y,z,t=D.gens()
    def restrict(f):return D(f)(x,y,z,x+u*y+u*u*z)
    T=cols(restrict(F),4,p,3)
    if all(matrix(L,T+cols(restrict(f),2,p,3)+cols(restrict(q),2,p,3)).rank()==28 for f,v,k,q,a in V.values()):
        return u
 return None
def check(filename,five=False):
 crt,c,b,roots,W,f6=setup(filename,five)
 F,N,V=build(b)
 for p in prime_range(101,503):
    if p in b['support']:continue
    r=nonglobal(F,V,p)
    if r is not None:return p,r
 raise ArithmeticError('no witness')
if __name__=='__main__':
 for name in sys.argv[1:]:
    print('MACAULAY',Path(name).name,*check(name),flush=True)
