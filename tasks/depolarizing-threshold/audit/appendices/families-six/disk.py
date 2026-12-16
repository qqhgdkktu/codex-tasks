"""Exact interval test for a full complex span, with a radial pole removed at the critical product."""
from family_base import groups,build,vector,critical_vector,adj,ch,M,C,R,ctx,root
import numpy as np,sys,time
from itertools import permutations
from fractions import Fraction as F
if not __debug__:raise SystemExit('enable assertions')
def flip(x):return (x&~24) | ((x&8)<<1) | ((x&16)>>1)
def mix(x,p):return (x&~7)|sum(((x>>k)&1)<<p[k] for k in range(3))
def basis(key,ids,s):
    inds={x:i for i,x in enumerate(ids)}
    used=set()
    columns=[]
    for i,j in ids:
        if (i,j) in used:continue
        pos={(mix(i,p),mix(j,p)) for p in permutations(range(3)) if key[0]==0 or p[0]==0}
        neg={(flip(k),flip(l)) for k,l in pos}
        used.update(pos|neg)
        if pos==neg and s==-1:continue
        assert pos==neg or pos.isdisjoint(neg)
        column=[0]*len(ids)
        for t in pos:column[inds[t]]=1
        for t in neg:column[inds[t]]=s
        columns.append(column)
    assert used==set(ids)
    return M(columns).transpose()
def rational(x):return R(x.numerator)/x.denominator
def data(G,z,w):
    u=vector(z)
    v=(vector(z,1)-u)*C(0,-1)
    H0=build(G,u);H2=build(G,v)
    HR=build(G,u+v);HI=build(G,u+v*C(0,1))
    for (key,ids),A,B,X,Y in zip(G.items(),H0,H2,HR,HI):
        X=X-A-B;Y=Y-A-B
        L=M(len(ids),len(ids))
        P,Q,D=L,L,L
        if key==(0,0,0):
            e=M(len(ids),1,[int(i==j) for i,j in ids])
            J=e*adj(e)/64
            A+=J;B+=J
        if key==(0,0,1):
            e=critical_vector(w,ids)
            d=(adj(e)*e)[0,0].real
            assert d>0 and all(x.contains(0) for x in (A*e).entries())
            def p(X):
                f=X*e
                assert (adj(e)*f)[0,0].contains(0)
                V=f*adj(e)/d
                return V+adj(V)
            P,Q=p(X),p(Y)
            g=B*e;J=g*adj(e)/d
            D=J+adj(J)
            A+=e*adj(e)*((adj(e)*g)[0,0].real/(d*d))
        for s in [1,-1]:
            O=basis(key,ids,s)
            proj=lambda H:adj(O)*H*O
            yield key,s,[proj(H) for H in [A,P,Q,D,X,Y,B]]
def pd(A,real):
    a=np.asarray(A.tolist(),complex)
    assert np.max(abs(a-a.conj().T))<1e-10
    try:B=np.linalg.inv(np.linalg.cholesky((a+a.conj().T)/2))
    except np.linalg.LinAlgError:return False
    if real:
        B=M(B.tolist())
        L=(B*A*adj(B)).tolist()
        assert all(row[i].real>sum(abs(v) for j,v in enumerate(row) if i!=j) for i,row in enumerate(L))
    return True
def angular(key,s,M0,verify):
    A,P,Q,D,X,Y,B=M0
    stats=[0,0,0]
    def arc(x,y,level):
        if level>11:raise ArithmeticError('incomplete angular coverage')
        p=rational((1-x*y)/(1+x*y))
        q=rational((x+y)/(1+x*y))
        A0=A+P*p+Q*q
        D0=D+X*p+Y*q
        # Failing any midpoint prompts a finer angular cover.
        if not all(pd(A0*(1-l)**2+D0*l*(1-l)+B*l*l,False) for l in [0,.5,.25,.125,.375,.625,.75,.875]):
            stats[2]+=1
            arc(x,(x+y)/2,level+1)
            arc((x+y)/2,y,level+1)
            return
        ok=set()
        def attempt(a,b):
            if (a,b) in ok:return True
            a1=rational(a);b1=rational(b)
            H=A0*((1-a1)*(1-b1))+D0*((a1+b1)/2-a1*b1)+B*a1*b1
            if not pd(H,verify):return False
            ok.add((a,b));return True
        def walk(a,b,lv):
            if lv>11:return False
            if attempt(a,b):
                return attempt(a,a) and attempt(b,b)
            c=(a+b)/2
            return walk(a,c,lv+1) and walk(c,b,lv+1)
        if not walk(F(0),F(1),0):
            stats[2]+=1
            arc(x,(x+y)/2,level+1)
            arc((x+y)/2,y,level+1)
            return
        stats[0]+=1;stats[1]+=len(ok)
        print('arc',key,s,str(x),str(y),len(ok),flush=True)
    arc(F(0),F(1),0)
    assert stats[0]==stats[2]+1
    print('block',key,s,A.nrows(),stats,'sec',round(time.time()-clock,2),flush=True)
    return stats
if __name__=='__main__':
    clock=time.time()
    q,z,*w=root();ctx.prec=128;ch.q=q
    G=groups()
    real='--probe' not in sys.argv
    stats=[]
    for key,s,M0 in data(G,z,w):
        stats.append(angular(key,s,M0,real))
    assert len(stats)==8
    print('DISK PASS' if real else 'PROBE ONLY',np.sum(stats,axis=0),flush=True)
