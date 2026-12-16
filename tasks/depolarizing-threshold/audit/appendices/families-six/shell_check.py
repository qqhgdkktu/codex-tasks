"""Fresh interval construction for the two-parameter half-filling shell."""
from rank_check import M,R,ctx,np,channels,trans,positive,product
import rank_check as rc
from collections import defaultdict
from itertools import permutations
assert __debug__
ctx.prec=128
q=R('.21962429060')
h=q*2/3
rc.weights={(d,r):(1-2*h)**d*h**r*(1-h)**(6-d-r) for d in range(7) for r in range(7-d)}
V=[M(64,1,[1 if k in (7,56) else R(5197471)/10000000 if k.bit_count()==3 else 0 for k in range(64)]),
   M(64,1,[int(k.bit_count()==3 and k not in (7,56)) for k in range(64)])]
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
    for i,j in [(0,0),(0,1),(1,1)]:
        rho=M(64,64,(F[i]*V[j]).entries())
        B=M([[sum(s*t*((rho[b,p] if d==r0 else 0)+(rho[r0,d] if b==p else 0))
                   for b,d,s in G for p,r0,t in S if d==r0 or b==p) for S in obs] for G in obs])
        B-=2*C[i]*trans(C[j])
        if i==j and key==(0,0,0):B+=I*trans(I)/64
        H[i,j]=B
        H[j,i]=trans(B)
    A=np.load('shell%d%d%d.npz'%key,allow_pickle=False)
    assert A['X'].shape==(n,n) and A['P'].shape==(2*n,2*n)
    X=M(A['X'].tolist())
    G=np.block([[np.array((trans(X)*H[i,j]*X).tolist(),object) for j in range(2)] for i in range(2)])
    P=A['P'];P=np.array(M(((P+P.T)/2).tolist()).tolist(),object)
    Q=(G-P).reshape(2,n,2,n).transpose(2,1,0,3).reshape(n*2,n*2)
    positive(P,0,'P')
    positive(Q,0,'Q')
def entropy():
    # Entirely integer check of all 31 cuts, including equality at the six singletons.
    v=np.array([10000000 if k in (7,56) else 5197471 if k.bit_count()==3 else 0 for k in range(64)],object)
    norm2=(v@v)**2
    count=0
    for s in range(1,32):
        p=tuple(i for i in range(6) if s>>i&1)+tuple(i for i in range(6) if not s>>i&1)
        M=v.reshape([2]*6).transpose(p).reshape(1<<s.bit_count(),-1)
        G=M@M.T
        d=norm2-2*(G*G).sum()
        if s.bit_count() in (1,5):assert d==0
        else:assert d>0
        count+=1
    print('31 entropy checks, h_min = 1/2',count)
if __name__=='__main__':
    entropy()
    for a,b in [(0,0),(0,1),(1,1)]:
        for r in range(4-a-b):
            key=a,b,r
            print('key',key,flush=True)
            check(key)
    print('SHELL FULL COMPLEX LINE PASS')
