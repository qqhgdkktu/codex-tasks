"""Direct witnesses over Gaussian integers, with no graph-channel reduction."""
from blocks import *
from fractions import Fraction
def mul(A,B):
    x,y=A;a,b=B
    return x@a-y@b,x@b+y@a
def adj(A):return A[0].T,-A[1].T
def add(A,B):return A[0]+B[0],A[1]+B[1]
def norm(A):return sum((A[0]**2+A[1]**2).ravel())
def apply(M,p,d):
    out=[]
    for A in M:
        for i in range(6):
            j=1<<i
            diag=(d-2*p)*A+2*p*A[Z^j,:][:,Z^j]
            A=np.where((Z[:,None]^Z[None,:])&j,(d-4*p)*A,diag)
        out.append(A)
    return tuple(out)
def inp(g,J,x):
    val=[]
    for k in range(64):
        e=sum((g>>r&1)*(k>>i&1)*(k>>j&1) for r,(i,j) in enumerate(combinations(range(6),2)))
        val.append(sum(((-1)**(e+(k&int(s)).bit_count()))*int(a) for a,s in zip(x,J)))
    return np.array(val,object)[:,None]
def test(g,J,a,b,q):
    u=(inp(g,J,a),inp(g,J,b))
    N=norm(u);res=[]
    for perm in perms:
        A=tuple(r.ravel()[perm] for r in u)
        res.append(1-Fraction(norm(mul(A,adj(A))),N*N))
    assert min(res)>0 and len(res)==31
    # Odd cardinality of largest amplitudes rules out nonzero Pauli translations.
    score=np.array(a)**2+np.array(b)**2
    assert np.sum(score==score.max())%2
    x=unit((u[0]+1j*u[1]).astype(complex).ravel())
    t=1-4*float(q)/3
    gap,v,e=exact(x,t)
    R=phi(np.outer(x,x.conj()),t)
    l,P=np.linalg.eigh(R);Pt=P.conj().T
    Y=phi(np.outer(v,x.conj()),t)
    W=P@((Pt@Y@P)/(l[:,None]+l[None,:]))@Pt
    M=tuple(A.astype(np.int64).astype(object) for A in np.rint(np.stack([W.real,W.imag])*2**40))
    p=Fraction(q);d=p.denominator*3;p=p.numerator
    A=add(mul(adj(M),M),mul(M,adj(M)))
    lhs=mul(mul(adj(u),apply(A,p,d)),u)
    val=lhs[0].item()*d**6-2*norm(mul(apply(M,p,d),u))
    assert type(val)==int and lhs[1].item()==0 and val<0
    print('graph',g,'hmin',min(res),'q',q,'integer defect numerator',val)
if __name__=='__main__':
    test(15,[0,26,36,62],[3,2,0,0],[0,1,1,1],'.21976825815')
    test(12288,[0,3,5,6,8,11,13,14],[20,20,20,2,1,1,-2,1],[0]*8,'.22128308380')
    print('DIRECT PASS')
