"""Small odd-place certificates supplementing the maximal division argument.
Uses only coherent.py and the pinned JSON packet it checks.
"""
from coherent import K,L,lifts,F,solve,pack,combine
from math import isqrt, prod
N=64*240351519614380561620221595159598561376792031676810394160
cases=[
 (561,4392571,3316286,15,67),
 (561,10122199,4480539,14,309),
 (769,4718369,2644346,17,9),
 (4096,19625959,16579029,14,599),
 (4096,99421097,97359893,13,6069),
 (4096,103805599,24396215,19,99),
]
scalar={561:{32:3904},4096:{32:132224,80:3904,112:134080},769:{}}
vs={561:F(1,4),769:F(4),4096:F(1,25)}
def test(m,p,t,h,d):
    assert d%2==1 and all(p%q for q in range(2,isqrt(p)+1))
    def red(v):
        a=F(v)
        return a.numerator*pow(a.denominator,-1,p)%p
    def ev(v):
        return sum(red(a)*pow(t,j,p)for j,a in enumerate(v))%p
    def ch(x):
        u=pow(x,(p-1)//2,p)
        assert u==1 or u==p-1
        return u==p-1
    def mul(X,n,c,e):
        # Chord-and-tangent group law, with None for infinity.
        def add(P,Q):
            if P is None:return Q
            if Q is None:return P
            x,y=P;u,v=Q
            if x==u:
                if not (y+v)%p:return None
                r=(3*x*x+2*c*x+e)*pow(2*y,-1,p)%p
            else:r=(y-v)*pow(x-u,-1,p)%p
            z=(r*r-c-x-u)%p
            return z,(r*(x-z)-y)%p
        P=None
        while n:
            if n%2:P=add(P,X)
            n//=2; X=add(X,X)
        return P
    for X in ((-27,27),(-26,52),(-18,108)):assert mul(X,N,-24,-1404) is None
    # All finite boundary controls project to the same chart as over Q.
    def add(P,Q):
        if P is None:return Q
        if Q is None:return P
        x,y=P; z,w=Q
        if x==z and y==-w:return None
        a=F(3*x*x-48*x-1404,2*y) if x==z else F(y-w,x-z)
        r=a*a+24-x-z
        return r,a*(x-r)-y
    hits=0
    for a0 in ((-1,-1,-1),(-1,-1,0),(-1,-1,1),(-1,0,0),
               (0,-1,1),(0,0,0),(0,0,1),(0,0,2)):
        S=None
        for n,(x,y) in zip(a0,((-27,27),(-26,52),(-18,108))):
            for _ in range(abs(n)):
                S=add(S,(x,-y if n<0 else y))
        if S is None:continue
        x,y=S
        num,den=5*y+24*x+936,5*y-51*x-936
        if F(num,den)**2==vs[m]:
            assert red(den)!=0 and red(num)**2%p==red(vs[m])*red(den)**2%p
            hits+=1
    assert hits==2
    g=list(map(int,K['field_coefficients']))
    assert ev(g)==0 and ev([j*a for j,a in enumerate(g) if j])
    b=ev(K['beta_coefficients'])
    v=red(vs[m])
    ge=[ev(a) for a in K['S_unit_coefficients']]+[(red(F(1,25))-b)%p]
    delta=prod(x for i,x in enumerate(ge) if m>>i&1)%p
    A=-48*(b+2)*delta%p
    B=48*(129*b*b+48*b+48)*delta*delta%p
    c=-2*A%p
    e=(A*A-4*B)%p
    assert e*B and not ch(c*c-4*e)
    a=next(j for j in lifts['records'] if j['mask']==m)
    x,y=map(ev,a['points'][0]['point'])
    assert x==48*delta*(v-b)*pow(v,-1,p)%p and (y*y-x*(x*x+A*x+B))%p==0
    q=(x+A+B*pow(x,-1,p))%p
    r=y*(1-B*pow(x,-2,p))%p
    assert q*r and (r*r-q*(q*q+c*q+e))%p==0
    assert not ch(q) and ch(3)
    # Q has exact 2-primary order 2^h. One further generator with
    # nonsquare abscissa bounds the exponent on the entire 2-primary part.
    def order(X):
        assert (X[1]**2-X[0]*(X[0]**2+c*X[0]+e))%p==0
        R=mul(X,d,c,e)
        j=0
        while R is not None and j<=h:
            R=mul(R,2,c,e)
            j+=1
        assert R is None and j<=h
        return j
    assert order((q,r))==h
    X,Y={4392571:(10,751546),10122199:(3,1360620),4718369:(6,1357996),
          19625959:(3,8350656),99421097:(7,46356308),103805599:(14,15834244)}[p]
    assert ch(X)
    k=order((X,Y))
    print(m,p,t,h,d,'Q0',q,r,'R',X,Y,k,end=" ")
    if m==769: print('Q0 class before adding torsion');return {}
    rows={}
    basis=next([pack(v) for v in x['basis']] for x in solve['records'] if x['mask']==m)
    for i,word in scalar[m].items():
        assert combine(i,basis)==word<<8
        u=prod(ev(g) for n,g in enumerate(L['correction_generators']) if word>>n&1)%p
        rows[i]=int(ch(u))
    print(rows)
    return rows
if __name__=='__main__':
    results=[test(*w) for w in cases]
    assert [list(r.values()) for r in results]==[[0],[1],[],[0,1,1],[1,1,0],[0,0,0]]
    for m in (561,4096):
        for i in scalar[m]:
            bounds=[max(h for (m1,p,t,h,d),r in zip(cases,results) if m1==m and r[i]!=a)
                    for a in range(2)]
            print(m,i,'j lower bounds for Q0 coefficient 0,1',bounds)
            assert bounds=={(561,32):[14,15],(4096,32):[13,19],
                            (4096,80):[14,19],(4096,112):[14,19]}[m,i]
    assert cases[2][3]==17
    print('PASS. Minimum depths: 561 -> 13, 769 -> 21, 4096 -> 15.')
