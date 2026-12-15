import os,json
from sage.all import ZZ,QQ,kronecker_symbol,prod
from pairing import places,small,auxiliary,reciprocity,d,e
from functions import evaluate

def dat(pt,x,p):
    l,r,*_=pt
    if not p:
        assert not x.contains_zero()
        return int(1 if r>0 else -1),int(1 if x>0 else -1)
    assert x.precision_relative()>12
    if x.parent().degree()==1:
        return int(r.residue(1)),[int(x.valuation()%2),int(x.unit_part().residue(1))]
    a=x.unit_part()
    if p==2:
        u=a.polynomial()
        return 0,[int(x.valuation()%2),int(u[0].residue(10)),int(u[1].residue(10))]
    return 0,[int(x.valuation()%2),int(not a.is_square())]
def one(p):
    norms=[1]*8
    out=[]
    for pt in places(p):
        l,r,*_=pt
        row=[]
        for i in range(4):
            x=evaluate(pt,i,real=not p)
            t,b=dat(pt,x,p)
            row.append(b)
            if not p:
                norms[4*l+i]*=b
            else:
                norms[4*l+i]*=x if x.parent().degree()==1 else x.norm()
        out.append([l,t,row])
    if p:
        norms=[[int(x.valuation()%2),int(x.unit_part().residue(3 if p==2 else 1))] for x in norms]
    return out,norms
if __name__=='__main__':
    data={}
    ns={}
    for p in [0]+small:
        print(p,flush=True)
        a,b=one(p)
        data[str(p)]=a
        ns[str(p)]=b
    json.dump(dict(places=data,norms=ns),open("local.json","w"))
    aux=auxiliary()
    reciprocity(ns,aux)
    json.dump(aux,open("aux.json","w"))
