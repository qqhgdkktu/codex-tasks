from math import prod,isqrt
from fractions import Fraction as Q
from itertools import combinations

def check(ok,msg):
    if not ok: raise ArithmeticError(msg)

def red(a,m):return a.numerator*pow(a.denominator,-1,m)%m
def trim(a):
    while len(a)>1 and a[-1]==0:a.pop()
    return a
def add(a,b,m,z=1):
    r=a+[0]*max(0,len(b)-len(a))
    for k,c in enumerate(b):r[k]=(r[k]+z*c)%m
    return trim(r)
def mul(a,b,m):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):r[i+j]+=x*y
    return trim([z%m for z in r])
def divrem(a,b,m):
    a=a[:];q=[0]*max(1,len(a)-len(b)+1)
    inv=pow(b[-1],-1,m)
    while len(a)>=len(b) and a!=[0]:
        k=len(a)-len(b)
        w=q[k]=a[-1]*inv%m
        for i,x in enumerate(b):a[k+i]=(a[k+i]-w*x)%m
        trim(a)
    return trim(q),a
def poly(T,m):
    f=[1]
    for a in T[:-1]:f=mul(f,[1,red(a-T[-1],m)],m)
    return f

def square(t):
    if t<0:return False
    v=t.numerator*t.denominator
    return isqrt(v)**2==v
def forcing(T,p):
    check(len(T)==len(set(T))==6 and 0 not in T and all(square(1+x*y) for x,y in combinations(T,2)),'sextuple')
    check(p>2 and all(p%d for d in range(2,isqrt(p)+1)),'odd prime')
    c=[red(a,p) for a in T]
    sq={t*t%p for t in range(p)}
    check(len(set(c))==6 and {x in sq for x in c if x}=={True,False},'good and mixed')
    check(not any(all((1+x*t)%p in sq for x in c) for t in range(1,p)),'other residue')
def series(f,p,n):
    # Newton lifting for 1/sqrt(f). Only the first n coefficients are needed.
    r=[1];d=1
    while d<n:
        d=min(n,2*d)
        s=mul(f,mul(r,r,p)[:d],p)[:d]
        r=mul(r,add([3],s,p,-1),p)[:d]
        r=[x*pow(2,-1,p)%p for x in r]
    return (r+[0]*n)[:n]

def check_jet(T,p,n,A,B):
    forcing(T,p)
    return norm_check(poly(T,p*p),p,n,A,B)

def norm_check(f,p,n,A,B):
    check(n>=5 and 2*(len(A)-1)<=n and 2*(len(B)-1)+5<=n and B[0]%p!=0 and (A[0]+B[0])%p==0,'degree and branch')
    m=p*p
    N=add(mul(A,A,m),mul(f,mul(B,B,m),m),m,-1)
    check(len(N)==n+1 and N[n]%p!=0 and all(t%p==0 for t in N[:n]),'norm')
    g=series(f,p,n-1)
    check(trim(mul(mul(g,g,p),f,p)[:n-1])==[1],'inverse square root')
    val=sum((N[j]//p)*g[n-2-j] for j in range(n-1))%p
    return N[n]%p,val
def order(f,p):
    U,V=[1],[0]
    for n in range(1,(isqrt(p)+2)**4+1):
        if U[0]==0 and V[0]==p-1:
            U=U[1:]
            V=divrem(V,U,p)[1]
            if U==[1]:return n
            continue
        if U[0]:
            c=(1-V[0])*pow(U[0],-1,p)%p
        else:
            r=next(i for i,t in enumerate(U) if t)
            tmp=add(f,mul(V,V,p),p,-1)
            c=tmp[r]*pow(2*U[r],-1,p)%p
        W=add(V,U,p,c)
        if len(U)<3:
            U,V=[0]+U,W
        else:
            a,b=divrem(add(f,mul(W,W,p),p,-1),[0]+U,p)
            check(b==[0],'exact quotient')
            U=mul(a,[pow(a[-1],-1,p)],p)
            V=divrem([(-t)%p for t in W],U,p)[1]
    raise ArithmeticError('order')
def witness(T,p):
    f=poly(T,p)
    n=order(f,p)
    y=mul(f,series(f,p,n),p)[:n]
    a,b,u,v=[0]*n+[1],trim(y),[0],[1]
    while len(b)-1>n//2:
        q,r=divrem(a,b,p)
        a,b,u,v=b,r,v,add(u,mul(q,v,p),p,-1)
    A=mul(b,[-pow(v[0],-1,p)%p],p)
    B=mul(v,[pow(v[0],-1,p)],p)
    c,e=check_jet(T,p,n,A,B)
    return {'p':p,'n':n,'c':c,'e':e,'A':A,'B':B}
