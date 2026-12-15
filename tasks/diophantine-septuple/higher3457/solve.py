import os,json
from sage.all import ZZ,QQ,kronecker_symbol,prod,pari,matrix,diagonal_matrix,gcd,Qp,GF,vector,block_diagonal_matrix
from pairing import d,e,small
from localpoints import dual,bits,pointmask,W,reps,basis
from norm import load

T=GF(2)
N=json.load(open("norm.json"))
def local(p,rows):
    if p:
        F=Qp(p,60)
        if p==2:
            repsq=[ZZ(t) for t in (1,-1,5,-5,2,-2,10,-10)]
        else:
            q=next(t for t in range(2,1000) if kronecker_symbol(t,p)==-1)
            repsq=[ZZ(t) for t in (1,q,p,p*q)]
        def v(x):
            return bits(F,x)
        if p in small:
            LI=matrix(T,[sum([v(z) for z in pointmask(p,i,x)[:4]],[]) for i,x in enumerate(reps(p,F))]).row_space().basis_matrix()
            assert LI.nrows()==(6 if p==2 else 4),(p,LI.nrows())
        else:
            LI=matrix(T,[[int(j==2*i+1) for j in range(8)] for i in range(4)])
    else:
        def v(x):
            return [int(x<0)]
        LI=matrix(T,[[int(QQ(z)<0) for z in row['coords'][:4]] for row in basis[:4]]).row_space().basis_matrix()
        assert LI.nrows()==2
    m=len(v(1))
    vals={}
    for l,t,row in rows:
        k=(d,e)[l]
        if p:
            K,r=dual(p,F,k)
            if t:
                assert K==F
                if int(r.residue(1))!=t:r=-r
                assert int(r.residue(1))==t
        vv=[]
        for i,b in enumerate(row):
            c,x,y,z,B=map(ZZ,N[4*l+i])
            if p==0:
                s=1 if (x>0 and y*t>=0 or ((x>0)!=(y*t>0) and ((c>0 and x>0) or (c<0 and y*t>0)))) else -1
                vv+=v(s*b)
                continue
            lam=(x+y*r)*B
            assert lam and lam.precision_relative()>12
            if t:
                g=F(b[1])*p**b[0]
                vv+=v(g/lam)
            elif p==2:
                g=(K(b[1])+K.gen()*b[2])*K.uniformizer()**b[0]
                u=[x0 for x0 in repsq if (g/lam/x0).is_square()]
                assert len(u)==2,(p,l,i,u)
                vv+=v(u[0])
            else:
                def ok(x0):
                    w=lam*x0
                    return w.valuation()%2==b[0] and int(not w.unit_part().is_square())==b[1]
                u=[x0 for x0 in repsq if ok(x0)]
                assert len(u)==2,(p,l,i,u)
                vv+=v(u[0])
        if l in vals:
            assert vals[l]==vv,(p,l,vals[l],vv)
        vals[l]=vv
    localvals=vector(T,vals[0]+vals[1])
    U=LI.augment(LI)
    ker=matrix(T,[[0]*(i*m)+v((d,e)[i//4])+[0]*((7-i)*m) for i in range(8)])
    A=U.stack(ker)
    assert A.rank()==U.nrows()+ker.rank()
    H=A.right_kernel().basis_matrix()
    L=block_diagonal_matrix([matrix(T,[v(q) for q in sig[i//4]]).transpose() for i in range(8)])
    return H*L,H*localvals

sig=[list(map(ZZ,[-1]+sorted(set(small)|set(k.prime_divisors())))) for k in [d,e]]
def binv(q,l):
    q=QQ(q)
    return [int(q<0)]+[int(q.valuation(p)%2) for p in sig[l][1:]]
def encode(row):
    return vector(T,sum([binv(q,i//4) for i,q in enumerate(row)],[]))
def decode(row):
    vals=[]
    j=0
    for i in range(8):
        s=sig[i//4]
        vals.append(int(prod(t**int(a) for t,a in zip(s,row[j:j+len(s)]))))
        j+=len(s)
    return vals
def run():
    data,_,_=load()
    extra=json.load(open("extra.json"))
    lhs=[];rhs=[]
    n=sum(map(len,sig))*4
    K=matrix(T,[encode(t['coords'][:4]*2) for t in basis]+[encode([1]*i+[(d,e)[i//4]]+[1]*(7-i)) for i in range(8)])
    assert K.rank()==15
    used=[]
    for p,r in list(data.items())+list(extra.items()):
        H,s=local(ZZ(p),r)
        lhs+=H.rows()
        rhs+=list(s)
        if p in extra:used.append(int(p))
        if p in extra or p==list(data)[-1]:
            A=matrix(T,lhs); y=vector(T,rhs)
            rk=A.rank()
            print(p,len(used),n,A.nrows(),rk,A.augment(y.column()).rank(),n-rk,flush=True)
            assert A.augment(y.column()).rank()==rk and (A*K.transpose()).is_zero()
            if n-rk==15: break
    assert n-rk==15
    t=A.solve_right(y)
    assert A*t==y
    co=decode(t)
    assert encode(co)==t
    print("solution",co,flush=True)
    json.dump(dict(used=used,coeff=co,n=int(n),nr=int(A.nrows()),rank=int(rk)),open("solution.json","w"))
if __name__=="__main__":run()
