from solve import *
from precompute import dat
from functions import evaluate
from pairing import places
sol=json.load(open("solution.json"))
c=encode(sol["coeff"])
data,_,_=load()
extras=json.load(open("extra.json"))
def check(rows):
    for p,r in rows.items():
        H,s=local(ZZ(p),r)
        assert H*c==s,p
print("additional split places")
check(extras)
print(len(extras),"OK")
for j,p in enumerate([0]+small):
    r=[]
    for pt in places(p,True):
        l,*_=pt
        row=[]
        for i in range(4):
            t,b=dat(pt,evaluate(pt,i,real=not p),p)
            row.append(b)
        r.append([l,t,row])
    check({str(p):r})
print("second points all",j+1,"OK")
