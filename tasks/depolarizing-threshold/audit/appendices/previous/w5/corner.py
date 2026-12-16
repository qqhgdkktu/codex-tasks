"""The exact W-class transition. Bracket by the three-site determinant and polynomial interpolation.
Prove positivity in the singular corner by lifting four displacement variables.
"""
import sys,time
from pathlib import Path
from flint import fmpz_mat as Z,arb as R,arb_mat as M,ctx
from w_basis import *
from itertools import combinations_with_replacement
Mclass=M
def positive(M, label, verbose=True):
    """Certify SPD of a mathematically symmetric real matrix via congruence."""
    n = M.nrows()
    mid = np.array([float(x.mid()) for x in M.entries()]).reshape(n,n)
    # P = approximate inverse of a lower triangular Cholesky factor.
    P = np.linalg.inv(np.linalg.cholesky((mid+mid.T)/2))
    denom = 2**40
    X = Mclass(n,n,[int(round(x*denom)) for x in P.ravel()])/denom
    G = X*M*X.transpose()
    # Strict diagonal dominance of the congruence implies invertibility
    # of X and positive definiteness of M, without trusting the proposal.
    bound = max(sum(abs(G[i,j]-int(i==j)).abs_upper() for j in range(n))
                for i in range(n))
    assert bound<R(1)/100,label
    if verbose:
        print(f'{label} ({n}): max row sum |I-X M X^T| < 0.01; observed {bound.str(6)}',flush=True)


directions=((2,-1,-1,0,0),(1,1,-2,0,0),(0,0,0,1,0),(0,0,0,0,1))
def corner(bits=144):
    ctx.prec=bits
    ids,parts,s=pieces(rootlo,1)
    assert parts.shape==(15,210,210) and np.array_equal(parts,parts.transpose(0,2,1))
    # A matrix-unit channel entry is zero or a product of five factors in
    # [0,1], with |derivative| <= 20/3. Each raw entry uses at most two
    # such terms and 32 products, each product with prefactor -2.
    # Derivative <= 2*(20/3)+64*(40/3)<867, or 1734 after adding transpose.
    assert roothi-rootlo==F(1,10**26)
    err=R(0,R(2000)/10**26)
    mats=[M(210,210,[R(z)/(s*s)+err for z in p.ravel()]) for p in parts]
    def H(x,y):
        return sum((c*m for c,m in zip(weights5(x,y),mats,strict=True) if c),M(210,210))/2
    k=ids.index((7,5))
    keep=[j for j in range(210) if j!=k]
    def minor(A):
        t=A.tolist()
        return M([[t[i][j] for j in keep] for i in keep])
    H0=H(o5,o5)
    A=minor(H0)
    positive(A,'deleted pivot')
    rest=A.solve(M(209,1,[-H0[i,k] for i in keep])).entries()
    rest.insert(k,R(1))
    e=M(210,1,rest)
    assert all(w.contains(0) for w in (H0*e).entries())
    # At the root, H_0 e=0 by the three-site determinant, embedding and invertibility of A.
    T=[[m*e for m in mats]]
    def act(x,y):
        return sum((c*m for c,m in zip(weights5(x,y),T[0],strict=True) if c),M(210,1))/2
    et=e.transpose()
    assert all((et*act(o5,v))[0,0].contains(0) for v in directions)
    D=M([[(et*act(v,z))[0,0] for v in directions] for z in directions])
    def block(x,y):
        # a = sum(first three components of x) / 3. Use a and b exactly.
        a,b=sum(x[:3]),sum(y[:3])
        # cross = 2 a' b' H(o,v) + 1/2 H(a' dy + b' dx, v)
        #       = a' b' H(o,v) + 1/2 H(a' y + b' x,v), a'=a/3.
        xy=[a*t+b*r for t,r in zip(y,x)]
        B=[(a*b*act(o5,v)/9+act(xy,v)/6).entries() for v in directions]
        X=M([[col[i] for col in B] for i in keep])
        rows1=minor(H(x,y)).tolist()+X.transpose().tolist()
        rows2=X.tolist()+(D*(a*b)/9).tolist()
        return M([r+d for r,d in zip(rows1,rows2,strict=True)])
    vs=[o5]+cut5(10)
    for i,j in combinations_with_replacement(range(len(vs)),2):
        B=block(vs[i],vs[j])
        assert B.overlaps(B.transpose())
        positive(B,f'corner {i} {j}')
    print('PASS 15 lifted polarizations, bits',bits)
if __name__=='__main__':
    import root;root.prove();corner(int(sys.argv[1]) if len(sys.argv)>1 else 144)
