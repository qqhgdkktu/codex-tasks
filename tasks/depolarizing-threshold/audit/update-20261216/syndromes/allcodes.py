"""Exact graph-state test and all orientations within a stabilizer codespace.
For the second test, the second vector lies in the same logical qubit as the first.
"""
from graph import coefficients, sign, pieces, orbits
from extend import seven
from flint import arb as R,ctx
from direct_cosets import direct
if not __debug__: raise SystemExit('enable assertions')
ctx.prec=128
def sq(x,y):return x*x+2*y*y,2*x*y
def exactly(terms,D):
    # Compare sum of (a+b sqrt(2))/(c+d sqrt(2)) with D.
    u,v,m=0,0,1
    for (c,d),(a,b) in terms.items():
        r=c*c-2*d*d
        assert r
        u,v,m=u*r+m*(a*c-2*b*d),v*r+m*(b*c-a*d),m*r
    if m<0:u,v,m=-u,-v,-m
    return sign(u-m*D,v)
def subdivide(s,A,B,D):
    # Strict fallback. On each closed subtriangle a linear-fractional function
    # takes its minimum at a vertex. The minimum of the three LOWER bounds
    # is also a lower bound when the comparisons of two intervals overlap.
    root=R(2).sqrt()
    p=[(x+root*y)/D for x,y in zip(A[0],B[0])]
    h=[(x+root*y)/D for x,y in zip(A[s],B[s])]
    values=[]
    base=R(0)
    for j in range(len(p)):
        k=j^s
        if k<j: continue
        P=p[j]+p[k]
        d=[(v/P)*(v/P) for v in (h[j]+h[k],h[j]-h[k],p[j]-p[k])]
        assert P>0 and all(1-x>0 for x in d),(s,j,k,P,d,p[j],p[k],h[j],h[k])
        l=[1-x for x in d]
        values.append(([P*x*y for x,y in zip(d,l)],l))
        base+=P*sum(d)
    def val(v):
        a,b,c=v
        return [(a*x+b*y+c*z)/(a*u+b*v0+c*w) for (x,y,z),(u,v0,w) in values]
    V=[(1,0,0),(0,1,0),(0,0,1)]
    def cut(r,vs,level):
        bound=base-sum(min(a.lower(),b.lower(),c.lower()) for a,b,c in zip(*vs))
        if bound<1:return 1,level
        assert level<20
        def add(a,b):return tuple(x+y for x,y in zip(a,b))
        # Same coordinate sum at all three vertices of a triangle.
        m=[add(r[i-1],r[(i+1)%3]) for i in range(3)]
        ms=list(map(val,m))
        calls=[cut(m,ms,level+1)]
        for i in range(3):
            idx=[(i+1)%3,(i+2)%3]
            calls.append(cut([add(r[i],r[i]),m[idx[0]],m[idx[1]]],[vs[i],ms[idx[0]],ms[idx[1]]],level+1))
        return sum(a for a,b in calls),max(b for a,b in calls)
    return cut(V,list(map(val,V)),0)
def verify(n,g):
    A,B,D=coefficients(n,g)
    direct(n,g,A,B,D)
    p,q=A[0],B[0]
    assert all(sign(x,y)>0 for x,y in zip(p,q))
    N=0;bad=0;leaves=0;depth=0
    for s in range(1,len(p)):
        X,Y=A[s],B[s]
        lower,upper={},{}
        for j in range(len(p)):
            k=j^s
            if j>k:continue
            w=(p[j]+p[k],q[j]+q[k])
            a,b=sq(X[j]+X[k],Y[j]+Y[k])
            c,d=sq(X[j]-X[k],Y[j]-Y[k])
            e,f=sq(p[j]-p[k],q[j]-q[k])
            # Axis pair X,Y gives exactly twice F_s. The best two
            # squared logical multipliers may depend on the syndrome.
            x,y=lower.get(w,(0,0));lower[w]=(x+a+c,y+b+d)
            lo,hi=(a,b) if sign(a-c,b-d)<=0 else (c,d)
            if sign(e-lo,f-hi)<0:lo,hi=e,f
            x,y=upper.get(w,(0,0));upper[w]=(x+a+c+e-lo,y+b+d+f-hi)
        axis=exactly(lower,D)
        best=exactly(upper,D)
        assert axis<=0 and best>=axis
        if (n,g,s)==(4,7,2):
            # The invalid relaxation that lets each syndrome choose its own
            # preferred pair of axes gives a strict false alarm.
            assert best==1 and axis==-1
            assert exactly({w:(a*448,b*448) for w,(a,b) in upper.items()},451*D)==0
        if axis==0:N+=1
        if best>0:
            bad+=1
            r,h=subdivide(s,A,B,D)
            leaves+=r;depth=max(depth,h)
    cc=pieces(n,g)
    assert N==cc.count(1)+3*cc.count(2)+cc.count(3),(n,g,cc,N)
    return N,bad,leaves,depth
def check(todo):
    stats={}
    for n,g,k in todo:
        N,bad,leaves,depth=verify(n,g)
        state=stats.setdefault(n,[0]*7)
        for i,v in enumerate((1,k,(1<<n)-1,N,bad,leaves)):state[i]+=v
        state[6]=max(state[6],depth)
        print('n',n,'graph',g,'mass',k,'equality',N,'fallback',bad,'leaves',leaves,'depth',depth,flush=True)
    for n,v in stats.items():
        if n<=7:assert v[1]==1<<(n*(n-1)//2)
        else: assert v[1]==128*stats[7][0]
        print('TOTAL',n,*v,flush=True)
def everything():
    for n in range(1,7):
        for g,k in orbits(n):yield n,g,k
    yield from seven()
if __name__=='__main__':
    check(everything())
    print('GRAPH AND LOGICAL PASS')

