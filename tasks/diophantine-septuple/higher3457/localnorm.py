"""Local necessary conditions for product-of-norm formulas from degree-32 fields."""
from sage.all import ZZ,QQ,Qp,kronecker_symbol,prod,hilbert_symbol,GF,matrix,RealIntervalField
from localpoints import d,e,W,alpha_at,crt,dual,basis,source
from functions import prodm
from pairing import small
from itertools import product
import json
def analyze(p):
    p=ZZ(p)
    if not p:
        F=RealIntervalField(500)
        T=[1,-1]
        def bits(x):return int(x<0)
    elif p==2:
        F=Qp(p,150)
        T=[1,-1,5,-5,2,-2,10,-10]
        def bits(x):
            v,b=QQ(x).val_unit(p)
            a=int(b%8)
            return int(v%2)*4+int(a in [3,7])+2*int(a in [3,5])
    else:
        F=Qp(p,90)
        z=next(i for i in range(2,500) if kronecker_symbol(i,p)<0)
        T=[1,z,p,z*p]
        def bits(x):
            v,b=QQ(x).val_unit(p)
            return int(v%2)*2+int(kronecker_symbol(b.numerator()*b.denominator(),p)<0)
    assert all(bits(t)==j for j,t in enumerate(T))
    G=[[bits(QQ(q)) for q in t['coords'][:4]] for t in basis]
    R=[bits(o[2]) for o in source["witnesses"][:4]]
    def delta(m,t):
        r=0
        for j in range(4):
            if (m>>j)&1:r^=t[j]
        return r
    tables=[[delta(m,t) for m in range(16)] for t in G]
    def twist(M):
        r=[0]*16
        for i,v in enumerate(tables):
            if (M>>i)&1:r=[j^z for j,z in zip(r,v)]
        return r
    obs={}
    vectors={}
    for l,k in enumerate([d,e]):
        if not p:r=F(k).sqrt(); K=F
        else:K,r=dual(p,F,k)
        w=[]
        for a in [r,-r] if K==F else [r]:
            al=alpha_at(l,a)
            L=[prodm(al,m) if m else K(1) for m in range(16)]
            H=[]
            for x in L:
                if not p:
                    assert not x.contains_zero()
                    H.append([int(x<0)])
                else:
                    assert x.precision_relative()>10
                    H.append([i for i,t in enumerate(T) if (x*t).is_square()])
            w.append(H)
        for M in range(128):
            s=twist(M)
            vec=set(range(len(T)))
            for H in w:vec &= {j^s[m] for m,u in enumerate(H) for j in u}
            vectors[l,M]=vec
    def hs(x,y):
        return int(hilbert_symbol(T[x],T[y],p if p else -1)==-1)
    D={}
    for n in (1,32,128):
        V=set.intersection(*(t for (l,M),t in vectors.items() if M<n))
        fail=[j for j,v in enumerate(R) if any(hs(x,v) for x in V)]
        obstruction=[[hs(x,v) for v in t] for x in V for t in G]
        if fail:
            D[n]=[list(V),fail]
    return D,vectors,G,R,T,hs
if __name__=="__main__":
    O={1:[],32:[],128:[]}
    for p in [0]+small:
        D,V,G,R,T,hs=analyze(p)
        if D:print(p,D,flush=True)
        for n in O:
            H=set.intersection(*(t for (l,M),t in V.items() if M<n))
            for x in H:
                for i in range(4):
                    O[n].append([hs(x,t[i]) for t in G])
    for n,rows in O.items():
        A=matrix(GF(2),rows)
        print(n,A.rank(),A.right_kernel(),flush=True)
