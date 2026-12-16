"""Fresh interval construction for the four-parameter half-filling shell."""
from rank_check import M,R,ctx,np,channels,trans,positive,product
import rank_check as rc
from collections import defaultdict
from itertools import permutations
assert __debug__
ctx.prec=128
q=R('.22139')
h=q*2/3
rc.weights={(d,r):(1-2*h)**d*h**r*(1-h)**(6-d-r) for d in range(7) for r in range(7-d)}
V=[M(64,1,[R(int(k.bit_count()==3 and (k//8).bit_count()==j))/(3 if j in (1,2) else 1) for k in range(64)]) for j in range(4)]
F=[channels(x) for x in V]
def local(s):
    def act(i,p):return sum(((i>>p[k])&1)<<k for k in range(3))
    group=list(permutations(range(3))) if not s else [(0,1,2),(1,0,2)]
    used=set()
    obs=[]
    for i,j in product(range(8),repeat=2):
        if (i,j) in used:continue
        d={(act(i,p),act(j,p)):(-1 if s and p[0]==1 else 1) for p in group}
        used.update(d)
        if s and len(d)==1:continue
        # The saved coordinates use the lexicographic orientation of the two bit pairs.
        sig=-1 if s and (i&1,j&1)>(i>>1&1,j>>1&1) else 1
        obs.append([(b,l,sig*u) for (b,l),u in d.items()])
    assert used==set(product(range(8),repeat=2))
    return obs
def basis(a,b,r):
    U=[]
    for x,y in product(local(a),local(b)):
        C=[(i*8+p,j*8+q,s*t) for (i,j,s),(p,q,t) in product(x,y)]
        if C[0][0].bit_count()-C[0][1].bit_count()==r:U.append(C)
    return U
def check(key):
    a,b,r=key
    obs=basis(*key);n=len(obs)
    keep=[k for k in range(64) if k.bit_count()==3+r]
    C=[M([[sum(y[i*64+j,k]*s for i,j,s in g) for k in keep] for g in obs]) for y in F]
    I=M([[sum(int(i==j)*s for i,j,s in g)] for g in obs])
    H={}
    for i,j in [(i,j) for i in range(4) for j in range(i,4)]:
        rho=M(64,64,(F[i]*V[j]).entries())
        B=M([[sum(s*t*((rho[b,p] if d==r0 else 0)+(rho[r0,d] if b==p else 0))
                   for b,d,s in G for p,r0,t in S if d==r0 or b==p) for S in obs] for G in obs])
        B-=2*C[i]*trans(C[j])
        if i==j and key==(0,0,0):B+=I*trans(I)/64
        H[i,j]=B
        H[j,i]=trans(B)
    A=np.load('wide%d%d%d.npz'%key,allow_pickle=False)
    assert A['X'].shape==(n,n) and A['P'].shape==(4*n,4*n)
    X=M(A['X'].tolist())
    G=np.block([[np.array((trans(X)*H[i,j]*X).tolist(),object) for j in range(4)] for i in range(4)])
    P=A['P'];P=np.array(M(((P+P.T)/2).tolist()).tolist(),object)
    Q=(G-P).reshape(4,n,4,n).transpose(2,1,0,3).reshape(n*4,n*4)
    positive(P,0,'P')
    positive(Q,0,'Q')
if __name__=='__main__':
    for a,b in [(0,0),(0,1),(1,1)]:
        for r in range(4-a-b):
            key=a,b,r
            print('key',key,flush=True)
            check(key)
    print('WEIGHT THREE FULL COMPLEX SPACE PASS')
