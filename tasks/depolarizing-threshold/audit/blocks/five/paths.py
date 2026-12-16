"""Interval obstruction to comparison by absolute values. All inequalities are strict."""
from itertools import product
from flint import arb as R,arb_mat as M,ctx
if not __debug__:raise SystemExit('No -O')
ctx.prec=170
bits=int.bit_count
q=R('0.22139222157712458061741315580171','1.1e-32')
h=q*2/3
t=1-2*h
wt={(j,k):t**j*h**k*(1-h)**(5-j-k) for j in range(6) for k in range(6-j)}
def phi(i,j,a,b):
    if i^a!=j^b or (i^a)&(i^j):return 0
    return wt[bits(i^j),bits(i^a)]
pairs=[(i,j) for i,j in product(range(32),repeat=2) if bits(i)==bits(j)+1]
assert len(pairs)==210
E=M([[int(i^j==1<<k) for k in range(5)] for i,j in pairs])
assert all(x.is_zero() for x in (E.transpose()*E-M([[16*int(i==j) for j in range(5)] for i in range(5)])).entries())
def example(words,asymmetric,hi):
    assert all(bits(i)==2 for i in words)
    norm=sum(v*v for v in words.values())
    assert all(2*sum(v*v for i,v in words.items() if i>>j&1)<norm for j in range(5))
    def rho(i,j):return sum(u*v*phi(i,j,k,l) for k,u in words.items() for l,v in words.items())
    D=M([[rho(i,j) for j in range(32)] for i in range(32)])
    C=M([[sum(v*phi(i,j,k,l) for l,v in words.items()) for k in range(32) if bits(k)==3] for i,j in pairs])
    A=M([[(D[i,k] if j==l else 0)+(D[l,j] if i==k else 0) for k,l in pairs] for i,j in pairs])
    H=A-2*C*C.transpose()
    J=(E.transpose()*H.solve(E)).inv()*16/norm
    I=M([[int(i==j) for j in range(5)] for i in range(5)])
    A=M([[I[i,j]-J[i,j]/(J[i,i]*J[j,j]).sqrt() for j in range(5)] for i in range(5)])
    for i in range(1,6):assert M([[J[a,b] for a in range(i)] for b in range(i)]).det()>0
    def absolute(Y):return M([[abs(Y[a,b]) for a in range(5)] for b in range(5)])
    def positive(Y):return all(M([[Y[a,b] for a in range(i)] for b in range(i)]).det()>0 for i in range(1,6))
    def radius(Y,lower,upper):
        B=absolute(Y)
        assert positive(I*R(upper)-B)
        assert (I*R(lower)-B).det()<0
        print('Perron',lower,upper,flush=True)
    if not asymmetric:radius(A,'1.01','1.03')
    else:radius(A*A,'1.09','1.10')
    V=(I+4*A)/5
    radius(V*V,*hi)
    print('positive J',list(words.values()),flush=True)
if __name__=='__main__':
    for a,b,hi in [(1,0,('.8485','.8487')),(9,1,('.9057','.9059'))]:
        example({2**i+2**((i+k)%5):v for i in range(5) for k,v in [(1,a),(2,b)] if v},False,hi)
    example(dict(zip([3,5,6,9,10,12,17,18,20,24],[2,0,-3,1,-3,3,3,0,-2,1])),True,('.6916','.6919'))
