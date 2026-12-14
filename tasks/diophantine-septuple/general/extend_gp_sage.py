"""Continue the three-part certificate beyond the elementary scan using PARI."""
from finish_gp import *
from math import gcd
from collections import Counter

def find_pair(q):
    for h in range(1,11):
        for i in [0,1]:
            if i==0 and h==10:continue
            if ellrank((Q(0),-q**i,-q**(i+h)))!=(0,0):continue
            why=test(q,i,h)
            if why:return [i,h,*why]

def find_triple(q,D):
    p=local_obstruction(q,D)
    if p:return ['local',p]
    for h in range(2,11):
        for j in range(1,h):
            for i in [0,1]:
                k=sum((n-i)%2==0 for n in range(-5,6-h))
                if not k:continue
                e=tuple(-D*q**l for l in [i,i+j,i+h])
                if ellrank(e)!=(0,0):continue
                p=narrow(e,k)
                if p:return ['triple-pari',i,j,h,p]

def run(folder,m0,m1):
    pari.setrand(62137)
    pari.allocatemem(128*1024**2,silent=True)
    names=['gp','twist','rest']
    a,b,c=[json.loads((folder/(s+str(m0)+'.json')).read_text()) for s in names]
    pending=[]
    for m in range(m0+1,m1+1):
        for n in range(1,m):
            if gcd(m,n)!=1:continue
            for sign in (-1,1):
                q=Q(sign*m,n)
                key=str(q)
                a[key]=find_pair(q)
                if a[key]:continue
                b[key]={}
                c[key]={}
                for D in Ds(q):
                    v=find_triple(q,D)
                    if not v:
                        pending.append([key,D])
                        print('pending',key,D,flush=True)
                    b[key][str(D)]=None
                    c[key][str(D)]=v
        if m%10==0 or m==m1:
            print(m,len(a),len(b),len(pending),flush=True)
            for name,data in zip(names,[a,b,c]):
                (folder/(name+str(m1)+'.json')).write_text(json.dumps(data,indent=2)+'\n')
    print('pending',pending,flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
