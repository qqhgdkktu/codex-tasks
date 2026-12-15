from independent import *
import math
D=T+'/higher3457'
locdata=read(D+'/local.json')['places']
extra=read(D+'/extra.json')
aux=read(D+'/aux.json')
N=[list(map(ZZ,r)) for r in read(D+'/norm.json')]
coeff=list(map(ZZ,read(D+'/solution.json')['coeff']))
sig=[[-1]+sorted(set(S+list(x.prime_divisors()))) for x in k]
W=list(map(ZZ,cert['curve']['quintic_roots']))
def gpar(l,p,x,y):
    # ramified odd p: use sqrt(k) as uniformizer; inert odd p: use p.
    d=k[l]; r=x*x-d*y*y
    if d%p:
        v=min(x.valuation(p),y.valuation(p)); u=r//p**(2*v)
        assert r.valuation(p)==2*v
    else:
        v=r.valuation(p)
        u=(x if not v%2 else y)//(d**(v//2)) if d==p else (QQ(x if not v%2 else y)/d**(v//2))%p
    return int(v%2),int(pow(int(u),int((p-1)//2),int(p))!=1)
def mask(L):
    piv={}
    def red(x):
        for j,y in sorted(piv.items(),reverse=True):
            if (x>>j)&1:x^=y
        return x
    for v in L:
        h=red(v)
        if h:piv[h.bit_length()-1]=h
    return red,len(piv)
def preimage_local(l,p,F,t,h,x,y):
    if t:
        b=F(k[l]).sqrt()
        if p:
            if int(b.residue(1))!=t:b=-b
            assert int(b.residue(1))==t
            G=F(h[1])*p**h[0]
        else:
            b*=t;G=F(h)
        return cls(G/(x+y*b),p)
    elif p==2:
        # g=(a+b*(r-m))*(r-m)^v, rationalized by multiplying by the conjugate of lambda.
        v,a,b=h;m=1-l;d=k[l]
        a-=m*b
        if v:a,b=b*d-a*m,a-b*m
        a,b=a*x-b*y*d,b*x-a*y
        pp=preimage(a,b,d,p,F)
        assert len(pp)==2
        return min(pp)^cls(F(x*x-y*y*d),p)
    else:
        v,c=gpar(l,p,x,y)
        u,w=v^h[0],c^h[1]
        if k[l]%p:
            assert not w
            return u*2
        assert not u
        return w
def check(p,rows):
    F=Qp(p,190) if p else RealIntervalField(6000)
    dim=1 if not p else 3 if p==2 else 2
    def vec(y):return sum(cls(F(x),p)<<(dim*j) for j,x in enumerate(y))
    LI=[]
    if p in S[:72]+[0]:
        for ob in cert['selmer']['local_witnesses']:
            if ob['place']!=p:continue
            w=ZZ(ob['w'])
            value=math.prod(w-t for t in W)
            if value:assert cls(F(value),p)==0
            coords=[(w-u) if w!=u else math.prod(w-t for t in W if w!=t) for u in W[:4]]
            assert coords==list(map(ZZ,ob['image']))
            LI.append(vec(coords))
    else:LI=[1<<(dim*j) for j in range(4)]
    assert rank(LI)==(2 if not p else 6 if p==2 else 4)
    V=[v^(v<<(dim*4)) for v in LI]+[cls(F(k[i//4]),p)<<(dim*i) for i in range(8)]
    red,r=mask(V);K=dim*8-r
    coeffmap=[red(cls(F(t),p)<<(i*dim)) for i in range(8) for t in sig[i//4]]
    got=[None,None]
    for l,t,col in rows:
        bit=0
        for i,h in enumerate(col):
            j=4*l+i;c,x,y,z,B=N[j]
            bit |= preimage_local(l,p,F,t,h,B*x,B*y)<<(i*dim)
        assert got[l] is None or got[l]==bit
        got[l]=bit
    solution=red(got[0]^(got[1]<<(4*dim)))
    assert solution==red(vec(coeff)),(p,solution,red(vec(coeff)))
    assert all(not red(vec(r+r)) for r in bas)
    return coeffmap,K
def checksupport():
    norms=read(D+'/local.json')['norms']
    n=0
    for j,(c,x,y,z,B) in enumerate(N):
        l=j//4;d=k[l]
        assert x*x-d*y*y==c*z*z
        cc=ZZ(norms['0'][j])*math.prod(ZZ(q) for q in S if norms[str(q)][j][0])
        b=ZZ(1)
        for q in (set(map(ZZ,aux[j]))|set(z.prime_divisors())|set(d.prime_divisors()))-set(S):
            n+=1
            F=Qp(q,80)
            if cls(F(d),q)==0:
                u=F(d).sqrt()
                vs=[(x+y*u).valuation(),(x-y*u).valuation()]
            else:vs=[(x*x-d*y*y).valuation(q) if not d%q else min(x.valuation(q),y.valuation(q))]
            values=aux[j].get(str(q),[[0]]*len(vs))
            assert len(values)==len(vs)
            if (sum(h[0] for h in values)%2) and (len(vs)==2 or not d%q):cc*=q
            es={int(v%2)^e[0] for v,e in zip(vs,values)}
            assert len(es)==1
            if es=={1}:
                assert d%q
                b*=q
        assert cc==c
        assert b==B
    print('norm equations, parity corrections confirmed',n)
def main():
    checksupport()
    cols=[0]*632
    n=r=0
    for p,rows in locdata.items():
        C,K=check(int(p),rows)
        assert len(C)==632
        cols=[x^(y<<(24*n)) for x,y in zip(cols,C)]
        n+=1;r+=K
    assert (n,r,len(cols),rank(cols),len(extra))==(77,776,632,617,100)
    print('input places, equations, columns, rank',n,r,len(cols),rank(cols))
    for p,rows in extra.items():check(int(p),rows)
    print('split controls',len(extra))
if __name__=='__main__':main()
