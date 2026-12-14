"""Independent check of every geometric-ratio certificate. Requires Sage/PARI."""
from sage.all import QQ,ZZ,pari,prime_range,EllipticCurve
import sys,json
from pathlib import Path
from math import gcd
from collections import Counter
pari.allocatemem(128*1024**2,silent=True)
pari.setrand(901784)
def check(test,tag):
    if not test:raise ValueError(tag)
def load(name):return json.loads(Path(name).read_text())
def good(e,p):
    return all(x.denominator()%p!=0 for x in e) and len({int(x%p) for x in e})==3
def reduce(q,p):
    return int(q.numerator())*pow(int(q.denominator()),-1,p)%p
def local(q,D,p):
    # Exclude v_p(B)<0 by testing the leading coefficient at n=0.
    check(p>2 and ZZ(p).is_prime() and q.denominator()%p and q.numerator()%p and D%p,'prime')
    residues={x**2%p for x in range(p)}
    check(D%p not in residues,'large B')
    powers=[pow(reduce(q,p),i,p) for i in range(-5,6)]
    return all(any(D*(1+t*c)%p not in residues for c in powers) for t in residues)
def test(q,e,ns,h,triple):
    global largest
    check(ns and len(set(e))==3,'empty shift or repeated root')
    a,b,c=e
    # Build rational model with Sage before using a separately chosen minimal model.
    E=EllipticCurve(QQ,[0,-(a+b+c),0,a*b+b*c+c*a,-a*b*c])
    f=E.minimal_model()
    report=pari.ellinit(list(f.a_invariants())).ellrank(0)
    check(int(report[0])==int(report[1])==0,('nonzero rank interval',q,e,str(report)[:55]))
    g=0
    need=4*(1+2*len(ns)) if triple else 4+2*len(ns)
    for p in P:
        if q.numerator()%p==0 or q.denominator()%p==0 or any(z.denominator()%p==0 for z in e):continue
        ee=[reduce(z,p) for z in e]
        if len(set(ee))<3:continue
        n=1
        for t in range(p):
            x=(t-ee[0])*(t-ee[1])*(t-ee[2])%p
            n+=int(x==0)+2*(pow(x,(p-1)//2,p)==1)
        g=gcd(g,n)
        largest=max(largest,p)
        if g<need:return 'order'
        if not triple:
            power=[pow(reduce(q,p),i,p) for i in range(-5,6)]
            possible=False
            for b0 in range(1,(p+1)//2):
                chi=[pow((1+b0*b0*j)%p,(p-1)//2,p) for j in power]
                if len(set(chi)-{0})>1:continue
                if all(chi[n+5] and chi[n+h+5] for n in ns):
                    possible=True
                    break
            if not possible:return 'residue'
    raise ValueError(('torsion test',q,e,ns))
def certify(q,D,kind,par):
    if kind=='local':
        check(local(q,D,par[0]),'missing local obstruction')
        tally[kind]+=1
        return
    triple=kind.startswith('triple')
    i=par[0]
    h=par[2 if triple else 1]
    check(0<=i<=1 and 1<=h<=10,'offsets')
    ns=[n for n in range(-5,6) if n+h<=5 and (n-i)%2==0]
    if triple:
        j=par[1]
        check(0<j<h and D>0,'triple')
        e=[-D*q**l for l in (i,i+j,i+h)]
    else:
        e=[QQ(0),-q**i,-q**(i+h)]
    reason=test(q,e,ns,h,triple)
    tally[kind+'-'+reason]+=1

H=int(sys.argv[1])
a,b,c=[load(s) for s in sys.argv[2:]]
P=list(map(int,prime_range(3,131)))
largest=0
tally=Counter()
allq={str(QQ(i)/j) for i in range(-H,H+1) for j in range(1,abs(i)) if gcd(i,j)==1}
check(set(a)==allq,'ratio range')
check(set(b)=={s for s in a if a[s] is None},'missing ratio')
for k,s in enumerate(a):
    q=QQ(s)
    if a[s]:
        certify(q,None,'pair',a[s])
    else:
        ds={int(d) for d in abs(q.numerator()-q.denominator()).divisors()
            if d.is_squarefree() and not any(p%4==3 for p in d.prime_divisors())}
        check(ds==set(map(int,b[s])),'D list')
        for d,row in b[s].items():
            if row:certify(q,int(d),'triple',row)
            else:
                kind,*par=c[s][d]
                certify(q,int(d),kind,par)
    if (k+1)%500==0:print(k+1,flush=True)
print('covered',len(a),'height',H,'largest torsion-test prime',largest)
print(dict(tally))
print('zero-rank checks',sum(v for k,v in tally.items() if k!='local'))
