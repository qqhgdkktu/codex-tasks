from models import *
from sage.all import Qp
from functions import evaluate
from direct import direct
def checkmodels():
    dat=json.load(open("models.json"))
    Y,beta=basepoint()
    co=json.load(open("solution.json"))["coeff"]
    assert dat['Y']==list(map(str,Y)) and dat['beta']==list(map(str,beta))
    for l,k in enumerate([d,e]):
        A=[[(QQ(t[0]),QQ(t[1])) for t in row] for row in dat['charts'][l]]
        res=[]
        for p in prime_range(10007,40000):
            if kronecker_symbol(k,p)!=1: continue
            F=Qp(p,50)
            a=F(k).sqrt()
            for r in [a,-a]:
                al=alpha_at(l,r)
                if not all(t.is_square() and t.valuation()==0 for t in al):continue
                rt=[t.sqrt() for t in al[:4]]
                rt.append(prod(rt))
                z=[t/q for t,q in zip(beta,rt)]
                test(Y,z,al)
                pt=(l,r,tuple(map(F,Y)),z)
                row=[]
                for i,C in enumerate(A):
                    alpha8=sum((x+y*r)*prodm(rt,m) for m,(x,y) in enumerate(C))
                    c,x,y,h,B=map(ZZ,N[4*l+i])
                    lam=(x+y*r)*B*ZZ(co[4*l+i])
                    g=evaluate(pt,i)
                    v=direct(pt,i)
                    assert alpha8!=0 and min(a.precision_relative() for a in [alpha8,g,lam,v])>10
                    assert (g/(alpha8*lam)).is_square() and (v/(alpha8*lam)).is_square()
                    row.append(int(not alpha8.is_square()))
                res.append(row)
                print(l,p,int(r.residue(1)),row,flush=True)
            if matrix(GF(2),res).rank()==4:break
        assert matrix(GF(2),res).rank()==4
        print("rank 4",l)
if __name__=="__main__":checkmodels()
