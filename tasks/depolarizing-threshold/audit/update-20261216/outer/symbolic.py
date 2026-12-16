"""Check the transfer coefficients by a formal 4x4 adjugate over the integers.

Write the two Bloch vectors as (r1, i*r2, r3), (b1, i*b2, b3). This invertible
change of variables removes i from the polynomial computation. No samples.
"""
from flint import fmpz_mpoly_ctx
from transfer import polynomial,MON
if not __debug__: raise SystemExit('enable assertions')
ring=fmpz_mpoly_ctx.get(tuple('r s u b c f a x1 x2 x3 y1 y2 y3 d0 d1 d2 d3'.split()))
r,s,u,b,c,f,a,*p=ring.gens()
x,y,d=p[:3],p[3:6],p[6:]
def mat(v,w,z):return [[z,v+w],[v-w,-z]]
def tr(M):return list(zip(*M))
def prod(A,B):return [[sum(x*y for x,y in zip(row,col)) for col in tr(B)] for row in A]
def kron(A,B):return [[x*y for x in row for y in line] for row in A for line in B]
def eye(i,j):return int(i==j)
def minor(A,i,j):
    return [row[:j]+row[j+1:] for l,row in enumerate(A) if l!=i]
def det(A):
    if len(A)==1:return A[0][0]
    return sum((-1)**i*v*det(minor(A,0,i)) for i,v in enumerate(A[0]) if v)
def density2(r,s,u):
    M=mat(r,s,u)
    M[0][0]+=1
    M[1][1]+=1
    return M
def run():
    U=density2(r,s,u)
    V=density2(b,c,f)
    X=mat(r*x[0],s*x[1],u*x[2])
    Y=mat(r*y[0],s*y[1],u*y[2])
    R=range(4)
    A=[[a*eye(i,j)+X[i//2][j//2]*eye(i%2,j%2)+Y[j%2][i%2]*eye(i//2,j//2) for j in R] for i in R]
    adj=[[(-1)**(i+j)*det(minor(A,j,i)) for j in R] for i in R]
    D0=det(A)
    assert prod(A,adj)==[[D0*eye(i,j) for j in R] for i in R]
    # Twice the Pauli-diagonal transition map in the row-major matrix basis.
    i,j,k,l=d
    T=[[i+l,0,0,i-l],[0,j+k,j-k,0],[0,j-k,j+k,0],[i-l,0,0,i+l]]
    B=prod(prod(prod(T,adj),T),kron(V,tr(U)))
    N0=sum(B[i][i] for i in R)
    m=(r*r,-s*s,u*u)
    def quadratic(t):return sum(val*m[i]*m[j] for (i,j),val in zip(MON,t))
    D,S,W=polynomial(a,x,y,d)
    expected=quadratic(S)+sum(t*sum(m[k]*W[i*3+k] for k in range(3)) for i,t in enumerate((r*b,-s*c,u*f)))
    relation=sum(m)-1
    assert (D0-quadratic(D))%relation==0
    assert (N0-4*expected)%relation==0
    assert (N0-4*expected+r*b)%relation!=0
    print('Exact adjugate, denominator and complete numerator PASS',len(D0.coeffs()),len(N0.coeffs()))
if __name__=='__main__':run()
