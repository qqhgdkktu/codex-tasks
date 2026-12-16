"""Cyclic families. All acceptance tests use 144-bit balls and strict inequalities."""
import sys,time,numpy as np
from flint import ctx,arb,acb,arb_mat,acb_mat
from itertools import product
from functools import lru_cache
ctx.prec=144
if not __debug__:raise SystemExit('enable assertions')
def sets(n,L,r,m,k,p):
    d=1<<n
    def cycle(i):
        b=[(i>>j)&1 for j in range(n)]
        return sum(a<<s for s,a in enumerate([b[L-1]]+b[:L-1]+b[L:]))
    def allorbs(words,power):
        out=[]; seen=set()
        for pair in words:
            if pair in seen:continue
            y=pair;o=[]
            while y not in o:
                assert y in words and y not in seen
                seen.add(y);o.append(y)
                y=tuple(cycle(j) for j in y)
            assert y==pair and L%len(o)==0
            if len(o)*power%L==0:out.append(o)
        assert sorted(seen)==words
        return out
    u=allorbs([(i,) for i in range(d) if (i.bit_count()%2==0 if r==8 else i.bit_count()==r)],p)
    w=allorbs([(i,j) for i in range(d) for j in range(d) if ((i.bit_count()-j.bit_count())%2==m if r==8 else i.bit_count()-j.bit_count()==m)],k)
    return [[i for i, in g] for g in u],w
def check(name):
    n,L,r,m,k,*P=map(int,name);p=P[0] if P else 0
    if m>=8:m=m-10
    U,G=sets(n,L,r,m,k,p)
    d=1<<n;l=len(U);h=len(G)
    a=np.load(name+'.npz',allow_pickle=False)
    if 'triangle' in a:
        assert a['triangle'].shape==(l*h*(l*h+1)//2,2)
        top=np.zeros((l*h,l*h),complex)
        tri=a['triangle'].astype(float)*2.**-40
        top[np.triu_indices(l*h)]=tri[:,0]+1j*tri[:,1]
        a={'P':top+np.triu(top,1).conj().T,'X':a['X']}
    assert a['P'].shape==(l*h,l*h) and a['X'].shape==(h,h)
    real=(2*k)%L==(2*p)%L==0
    M=arb_mat if real else acb_mat
    cast=arb if real else acb
    def val(x):
        if real:
            assert x.imag==0
            return arb(float(x.real))
        return acb(float(x.real),float(x.imag))
    def mat(B):return M(*B.shape,[val(x) for x in B.flat])
    def ad(B):return B.transpose() if real else B.transpose().conjugate()
    def cc(t):return t if real else t.conjugate()
    def power(i):
        if i%L==0:return cast(1)
        if i*2%L==0:return cast(-1)
        assert not real
        return acb(0,arb.pi()*2*(i%L)/L).exp()
    h0=arb(11069611)/75000000
    t=1-2*h0
    wt={(a,b):t**a*h0**b*(1-h0)**(n-a-b) for a in range(n+1) for b in range(n+1-a)}
    # Apply the channel to a matrix unit by summing common bit flips.
    def terms(i,j):
        mask=(d-1)^(i^j);b=mask
        while True:
            yield i^b,j^b,wt[(i^j).bit_count(),b.bit_count()]
            if b==0:break
            b=(b-1)&mask
    vec=[{a:power(p*i) for i,a in enumerate(g)} for g in U]
    V=[{pair:power(k*i) for i,pair in enumerate(g)} for g in G]
    ix={e:(b,cc(s)) for b,g in enumerate(V) for e,s in g.items()}
    def C(u):
        z=M(h,d)
        for i in range(d):
            for j,s in u.items():
                for a,b,y in terms(i,j):
                    if (a,b) in ix:
                        e,f=ix[a,b]
                        z[e,i]+=y*f*cc(s)
        return z
    A=list(map(C,vec))
    X=mat(a['X'])
    def test(Y):
        Z=np.array(Y.tolist(),float if real else complex)
        B=mat(np.linalg.inv(np.linalg.cholesky((Z+Z.conj().T)/2)))
        W=B*Y*ad(B)
        margin=min(W[i,i].real-sum(abs(W[i,j]) for j in range(len(Z)) if i!=j) for i in range(len(Z)))
        assert margin>0
        return margin.str(5)
    test(X*ad(X))
    def block(i,j):
        rho=M(d,d)
        for x,s in vec[j].items():
            for y,v in vec[i].items():
                for a,b,z in terms(x,y):rho[a,b]+=s*cc(v)*z
        B=M(h,h)
        # Fill the two Kronecker terms by row and column matching.
        for b,g in enumerate(V):
            for (x,y),s in g.items():
                for a in range(d):
                    if (a,y) in ix:
                        c,v=ix[a,y]
                        B[c,b]+=v*s*rho[a,x]
                    if (x,a) in ix:
                        c,v=ix[x,a]
                        B[c,b]+=v*s*rho[y,a]
        if i==j and m==k==0:
            tr=M(h,1,[sum(x==y for x,y in g) for g in G])
            B+=tr*ad(tr)/d
        return ad(X)*(B-2*A[i]*ad(A[j]))*X
    raw=mat(a['P'])
    W=(raw+ad(raw))/2
    Z=M(h*l,h*l)
    for i,j in product(range(l),repeat=2):
        H=block(i,j)
        for x,y in product(range(h),repeat=2):
            Z[j*h+x,i*h+y]=H[x,y]-W[i*h+x,j*h+y]
    print('PASS',name,'dimensions',l,h,'P Q margins',test(W),test(Z),'sec',round(time.time()-start,1),flush=True)
if __name__=='__main__':
    start=time.time()
    from coverage import cover,names
    cover()
    for name in sys.argv[1:] or names():check(name)
