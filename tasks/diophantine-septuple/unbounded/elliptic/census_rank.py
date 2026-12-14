"""Finite lower rank tests for the order-three census."""
from census_orbits import *
def root(q):
    assert square(q)
    return Q(isqrt(q.numerator),isqrt(q.denominator))

def local_rows(T,z,primes):
    a,b,c=T
    k=a*b*c
    d=(a*b,b*c,a*c)
    W=((Q(0),k),(k*z,k*prod(root(1+x*z) for x in T)))
    for p,sq in primes:
        def red(q):return q.numerator*pow(q.denominator,-1,p)%p
        try:
            u,v,w=map(red,d)
            P,R=[tuple(map(red,A))for A in W]
        except ValueError:continue
        if len({u,v,w})<3:continue
        card=1+sum(sq[(x+u)*(x+v)*(x+w)%p]for x in range(p))
        A=(u+v+w)%p
        B=(u*v+v*w+w*u)%p
        def add(L,M):
            if L is None:return M
            if M is None:return L
            x,y=L;s,t=M
            if x==s:
                if (y+t)%p==0:return None
                lam=(3*x*x+2*A*x+B)*pow(2*y,-1,p)%p
            else:lam=(t-y)*pow(s-x,-1,p)%p
            X=(lam*lam-A-x-s)%p
            return X,(lam*(x-X)-y)%p
        def mul(i,L):
            Y=None
            while i:
                if i%2:Y=add(Y,L)
                L=add(L,L)
                i//=2
            return Y
        for ell in (5,7,11,13):
            if ell==p:continue
            if card%ell:
                yield p,ell,'no-torsion'
            elif card%(ell**2):
                U,V=mul(card//ell,P),mul(card//ell,R)
                if U is None and V is None:continue
                if U is None:yield p,ell,'vertical'
                else:yield p,ell,next(i for i in range(ell) if mul(i,U)==V)

def certify(T,z,primes):
    no_torsion={}
    forms=defaultdict(dict)
    for p,ell,b in local_rows(T,z,primes):
        if b=='no-torsion':no_torsion[ell]=p
        else:forms[ell][b]=p
        if ell in no_torsion and len(forms[ell])>=2:
            return ell,no_torsion[ell],*list(forms[ell].values())[:2]
    return None

def rank(path,cap):
    source=census(path)
    primes=[]
    for p in range(5,cap+1):
        if all(p%i for i in range(2,isqrt(p)+1)):
            sq=[0]*p
            for i in range(p):sq[i*i%p]+=1
            primes.append((p,sq))
    pending=[]
    with open('rank-rows.csv','w') as f:
        print('source,ell,no_torsion,p1,p2',file=f)
        for T,rows in source.items():
            for label,orbit in rows:
                witness=certify(T,orbit[0],primes)
                if witness:break
            if witness:print(label,*witness,file=f,sep=',')
            else:pending.append([r[0]for r in rows])
    print('primes up to',cap,'rigorously rank >=2',len(source)-len(pending),'unresolved',len(pending),'records',sum(map(len,pending)))
    print('unresolved records',pending)
if __name__=='__main__':rank(sys.argv[1],int(sys.argv[2]))
