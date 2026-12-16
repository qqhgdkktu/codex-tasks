"""One-excitation determinant of the three active sites."""
from flint import fmpz_poly as Poly,fmpz_mat as Z
from w_basis import *
from math import factorial
def at(t):
    # Work with the locally scaled channel T multiplied by two.
    T=np.zeros((8,8,8,8),object)
    for i in range(8):
        for j in range(8):
            m=i^j
            for k in range(8):
                d=i^k
                if m&d:continue
                T[i,j,k,j^d]=(2*t)**m.bit_count()*(1-t)**d.bit_count()*(1+t)**(3-m.bit_count()-d.bit_count())
    ids=[(i,j) for i in range(8) for j in range(8) if i.bit_count()-j.bit_count()==1]
    a,b=np.array(ids).T
    f=sum(T[a,b,:,i] for i in (1,2,4))
    rho=sum(T[i,j] for i in (1,2,4) for j in (1,2,4))
    D=(a[:,None]==a[None,:])*rho[np.ix_(b,b)]+(b[:,None]==b[None,:])*rho[np.ix_(a,a)]
    assert len(ids)==15
    return Z((8*D-2*f@f.T).tolist()).det()
def prove():
    n=15*6
    values=[at(t) for t in range(n+1)]
    polynomial=Poly([]);base=Poly([1]);X=Poly([0,1])
    for i in range(n+1):
        a,b=divmod(int(values[0]),factorial(i))
        assert not b
        polynomial+=base*a
        base*=X-i
        values=[y-x for x,y in zip(values,values[1:])]
    assert polynomial!=0 and polynomial(-1)==at(-1)
    g=320*X**5+776*X**4+752*X**3+195*X**2-234*X-81
    Q=g(X**2)
    assert polynomial%Q==0
    print('PASS degree',polynomial.degree(),'divisor',Q)
    for q,sign in [(rootlo,1),(roothi,-1)]:
        x=(1-4*q/3)**2
        y=sum(int(g[i])*x**i for i in range(6))
        assert sign*y>0
        print('sign at',q,sign)
if __name__=='__main__':prove()
