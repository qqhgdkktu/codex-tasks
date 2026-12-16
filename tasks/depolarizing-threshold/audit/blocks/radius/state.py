"""Small interval existence proof for a critical three-site vector."""
from spans import *
from flint import arb as R, arb_mat as Mat, ctx
def poly():
    # M(h,z) for h=2q/3. Each tensor leg is identity+h*(trace I - 2 identity).
    # Computational orbit sums give the basis for the ten free entries of W.
    def T(X,h):
        X=X.copy()
        for bit in (1,2,4):
            i=np.arange(8);j=i^bit
            X=(1-2*h)*X+h*((i[:,None]^i[None,:])&bit==0)*(X+X[...,j[:,None],j[None,:]])
        return X
    def coeff(h,z):
        a=A+z*Z1
        b=T(np.outer(a,a),h)
        U=T(orbits,h)@a
        op=orbits.reshape(10,-1)
        return op@((orbits@b+b@orbits).reshape(10,-1)).T-2*U@U.T
    result=[]
    for h in range(-3,4):
        L,V,H=[coeff(h,i) for i in (-1,0,1)]
        assert not ((L+H)%2).any()
        result.append([V,(H-L)//2,(H+L)//2-V])
    data=Z(np.array(result).reshape(7,-1).tolist())
    W=Z([[h**k for k in range(7)] for h in range(-3,4)])
    from flint import fmpq_mat
    M=fmpq_mat(W).solve(fmpq_mat(data))
    coeffs=Z([[int(x) for x in row] for row in M.tolist()])
    assert W*coeffs==data
    return [[Mat([row[100*l:100*l+100][10*i:10*i+10] for i in range(10)]) for l in range(3)] for row in coeffs.tolist()]
def evalsys(x,C):
    h,z=x[0],x[1]
    w=Mat([[t] for t in x[2:]+[R(1)]])
    def at(a,b):
        Y=Mat(10,10)
        for k in range(a,7):
            for l in range(b,3):
                Y+=C[k][l]*(math.perm(k,a)*math.perm(l,b)*h**(k-a)*z**(l-b))
        return Y
    M=at(0,0);H=at(1,0);L=at(0,1)
    assert M.nrows()==10
    def f(X):return (w.transpose()*X*w)[0,0]
    v=M*w;u=H*w;p=L*w
    y=Mat([[v[i,0]] for i in range(10)]+[[f(L)]])
    B=Mat([[u[i,0],p[i,0]]+[M[i,j] for j in range(9)] for i in range(10)]+[[f(at(1,1)),f(at(0,2))]+[2*p[i,0] for i in range(9)]])
    return y,B,f(H)
@lru_cache(None)
def root():
    ctx.prec=448
    c=poly()
    w=[-.0216126419,-.00152984424,.098482568,-.00659383,-.01284563,.405921356,-.06250133,.04151804,-.05464787]
    x=list(map(R,[.221392221577*2/3,.09639629766787]+[a/.418922786 for a in w]))
    for _ in range(6):
        y,B,_=evalsys(x,c)
        v=B.solve(y)
        x=[(t-v[i,0]).mid() for i,t in enumerate(x)]
    y,B,_=evalsys(x,c)
    D=B.inv()
    def norm(M):
        return max(sum(abs(u) for u in row).upper() for row in M.tolist())
    rho=R('1e-80')
    ball=[t+R(0,rho) for t in x]
    _,G,slope=evalsys(ball,c)
    contraction=norm(Mat(np.eye(11,dtype=int).tolist())-D*G)
    assert norm(D*y)<rho/4 and contraction<R('0.5') and slope>1
    q=ball[0]*3/2
    assert q>R('0.22139222157712458061741315580171') and q<R('0.22139222157712458061741315580172')
    print('critical q',q.str(48),'slope h',slope.str(8),'contraction <',contraction.str(4),flush=True)
    return [q]+ball[1:]+[R(1)]
if __name__=='__main__':print([float(t) for t in root()])
