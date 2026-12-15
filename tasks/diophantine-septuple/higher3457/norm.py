import os,json
from sage.all import ZZ,QQ,kronecker_symbol,prod,pari,matrix,diagonal_matrix,gcd,Qp
from pairing import d,e,small
from localpoints import dual
def load():
    a=json.load(open("local.json"))
    y=json.load(open("aux.json"))
    return a["places"],a["norms"],y
def solve(i,N,Y):
    k=(d,e)[i//4]
    pset=set(ZZ(p) for p,r in N.items() if p!='0' and r[i][0])
    pset.update(ZZ(p) for p,b in Y[i].items() if sum(c[0] for c in b)%2 and kronecker_symbol(k,ZZ(p))!=-1)
    c=ZZ(N['0'][i])*prod(pset)
    f=set(k.prime_divisors())
    fac=matrix(ZZ,[[p,int(p in f)+int(p in pset)] for p in sorted(f|pset)])
    assert abs(c*k)==prod(p**a for p,a in fac)
    x,y,z=map(ZZ,pari.qfsolve([diagonal_matrix(ZZ,[1,-k,-c]),fac]))
    assert x*x-k*y*y==c*z*z
    print(i,c.nbits(),[t.nbits() for t in (x,y,z)],z.factor(),flush=True)
    # Force parity off the 76 bad places by adjusting the rational factor B.
    B=ZZ(1)
    for p in (set(map(ZZ,Y[i]))|pset|f|set(z.prime_divisors()))-set(small):
        _,a=dual(p,Qp(p,30),k)
        typ=kronecker_symbol(k,p)
        roots=[a,-a] if typ==1 else [a]
        vv=Y[i].get(str(p),[[0]]*len(roots))
        t=[int((x+y*b).valuation()%2)^int(val[0]) for b,val in zip(roots,vv)]
        if not typ:
            assert t==[0],(i,p,t)
            continue
        assert len(set(t))==1,(i,p,t,vv)
        if t[0]:
            B*=p
    print("B",B.nbits(),flush=True)
    return list(map(int,(c,x,y,z,B)))
if __name__=='__main__':
    data,N,Y=load()
    pari.allocatemem(128000000)
    out=[solve(i,N,Y) for i in range(8)]
    json.dump(out,open('norm.json','w'))
