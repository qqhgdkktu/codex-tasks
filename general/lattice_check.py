"""Verify the transcript of both sieve implementations, then test the points."""
from factors import values,core,b,Q,Path,require,root,sys,prod,primes
from math import gcd,isqrt
from collections import Counter
from data import edges

D=38081
B,r,s=Q(184,65),Q(8099,4370),Q(3040,667)
a=B*r*s
F=[Q(1),r,s,r*s,a*B]
PS=[31,83,103,107,109,127,131,137,139,157,179,191,193,199,227,269,283,359,379,439,449,457,461,557,601,631]
MAIN={4:[157,83,179,103,139,137,199],5:[31,157,139,359,137,131,601,557]}
def rep(z):
    x,y,u,v=z
    return (x,y,u,v) if (u,v)>(0,0) else (x,y,-u,-v)
def pair(z):
    x,y,u,v=z
    return abs(x*(u*u-v*v)-2*y*u*v),abs(y*(u*u-v*v)+2*x*u*v)
def checkmod(z,c,p):
    m,n=pair(z)
    return all(pow(D*((m*f.denominator)**2+(n*f.numerator)**2),(p-1)//2,p)!=p-1 for f in F[:c])
def value(z,c):
    x,y,u,v=z
    M,N=pair(z)
    require(M*N and gcd(u,v)==1 and (u+v)%2,'parameter')
    require(M*M+N*N==D*(u*u+v*v)**2,'norm')
    require(all(checkmod(z,c,p) for p in PS),'failed auxiliary')
    m=Q(M,N)
    y=(a*a-m*m)/(a*(1+m*m))
    require(not edges(values[:c+1]+(y,)),'physical edge')
    return y
def direct(L,c,charts):
    # Independent exhaustive enumeration of a small disk.
    found=set()
    for u in range(isqrt(L-1)+1):
        for v in range(-isqrt(L-1-u*u),isqrt(L-1-u*u)+1):
            if (u==0 and v<=0) or gcd(u,v)!=1 or not (u+v)%2:continue
            for x,y in charts:
                z=(x,y,u,v)
                if all(checkmod(z,c,p) for p in PS):found.add(z)
    return found
def audit(folder,c,d,prefix):
    ps=MAIN[c][:d]
    L=prod(ps)
    charts={(x,y) for x in range(1,196) for y in range(1,196) if x*x+y*y==D}
    require(len(charts)==4 and prod((113,337))==D and set([113,337,409]+PS)<=set(primes(650)),'primes')
    found=set()
    counts={}
    for line in (folder/(prefix+'run'+str(c)+'.txt')).read_text().splitlines():
        kind,*fields=line.split()
        if kind=='chart':
            x,y,l=map(int,fields[:3])
            require(l==L and (x,y) in charts-counts.keys(),'chart')
            rows=[]
            for p in ps:
                n=sum(checkmod((x,y,t,1),c,p) for t in range(p))+checkmod((x,y,1,0),c,p)
                rows.append(n)
            require(fields[3:]==[str(p)+':'+str(n) for p,n in zip(ps,rows)],'projective conditions')
        elif kind=='point':
            xyuv=rep(tuple(map(int,fields)))
            require(xyuv[:2]==(x,y) and sum(k*k for k in xyuv[2:])<L and xyuv not in found,'point')
            found.add(xyuv)
        elif kind=='counts':
            total,small,other,keep=map(int,fields)
            require(total==prod(rows) and keep==sum(t[:2]==(x,y) for t in found) and total>=small>=other>=keep,'counts')
            counts[x,y]=(L,total,small,keep)
        else:raise ValueError(line)
    require(counts.keys()==charts,'incomplete')
    alt=set()
    unseen=set(charts)
    for line in (folder/(prefix+'cf'+str(c)+'.txt')).read_text().splitlines():
        kind,*fields=line.split()
        z=tuple(map(int,fields))
        if kind=='result':
            require(counts[z[:2]]==z[2:],'continued fraction counts')
            unseen.remove(z[:2])
        else:
            require(kind=='w' and z not in alt,'alternate')
            alt.add(z)
    require(alt==found and not unseen,'continued fractions')
    if d==2:require(direct(L,c,charts)==found,'brute force')
    vals=Counter(value(t,c) for t in found)
    if d==len(MAIN[c]):
        require(set(vals)==({0,b} if c==4 else {0}),'survivors')
        h=(L+408)//409
        h+=(1-h)%4
        require(a.numerator**2+a.denominator**2==D*409**2 and 409%4==1,'denominator')
        print('Q >=',h*h,'h >=',h)
    print(c,d,L,sum(t[1] for t in counts.values()),'candidates',len(found),
          sorted((str(t),n) for t,n in vals.items()))
if __name__=='__main__':
    folder=Path(sys.argv[1])
    require(a==core[0] and core[1]==-1/a,'core')
    require(all(root(1+x*x) is None for x in core),'strong element')
    require(a-1/a==b+core[-1] and root(r*s) is None,'companion')
    for c in (4,5):
        for d,pref in [(2,'disk'),(c,'tiny'),(len(MAIN[c]),'')]:
            audit(folder,c,d,pref)
