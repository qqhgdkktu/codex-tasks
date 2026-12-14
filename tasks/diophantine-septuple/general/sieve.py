"""A common-coordinate Mordell-Weil sieve on the 38081 core, following #152.

Compute all local supports for each global coefficient tuple independently
of every other curve. Then propagate constraints, without selecting signs.
"""
from factors import *
from descent import bound
from math import gcd

def mod(x,p):
    return x.numerator*pow(x.denominator,-1,p)%p

class Model:
    def __init__(self,name,e,pts,witnesses,rk):
        self.name=name
        self.e=e
        self.pts=pts
        self.base=pts[0]
        self.rk=rk
        # A basis over F_2 is enough. All its nonzero doubles are retained.
        initial=[(x,Q(0)) for x in e]
        B={}
        self.gens=[]
        for P in initial+witnesses+pts:
            w=bits(columns(e,P),primes(127))
            while w:
                j=w.bit_length()
                if j not in B:
                    B[j]=w
                    if P[1]:self.gens.append(P)
                    break
                w^=B[j]
        require(len(B)==rk+2 and bound(e)==rk,'insufficient rank certificate')
        q=[x for j,x in enumerate(core) if int(name)&(1<<j)]
        self.d=q.pop() if len(q)==4 else Q(0)
        self.c=prod(t-self.d for t in q)
        require(tuple(-self.c/(x-self.d) for x in q)==e,'coordinates')
    def sizes(self,level):
        return [level//2]*len(self.gens)

class Group:
    """Full group and a dictionary for E(Fp)/kE(Fp), with O encoded by None."""
    def __init__(self,e,sqrt,k):
        self.p=p=len(sqrt)
        A,B,C=e
        self.S=sum(e)%p
        self.R=((A+B)*C+A*B)%p
        pts=[None]
        for x in range(p):
            y=sqrt[(x-A)*(x-B)*(x-C)%p]
            if y>=0:
                pts.append((x,y))
                if y:pts.append((x,p-y))
        self.pts=pts
        sub=set(pts)
        require(k>1 and not (k&(k-1)),'power of two')
        for _ in range(k.bit_length()-1):
            sub={self.add(P,P) for P in sub}
        dic={}
        reps=[]
        for P in pts:
            if P in dic:continue
            for R in sub:dic[self.add(P,R)]=len(reps)
            reps.append(P)
        require(len(dic)==len(pts)==len(reps)*len(sub) and all(t in dic for t in pts),'cosets')
        self.dic,self.reps=dic,reps
        self.neg=[dic[None if P is None else (P[0],-P[1]%p)] for P in reps]
        self.absc={p if P is None else P[0]:min(i,self.neg[i]) for P,i in dic.items()}
    def add(self,P,R):
        if P is None:return R
        if R is None:return P
        p=self.p
        x,y=P;v,w=R
        if x!=v:
            m=(w-y)*pow(v-x,-1,p)%p
        elif (w+y)%p==0:return None
        else:m=(3*x*x-2*self.S*x+self.R)*pow(2*y,-1,p)%p
        t=(m*m+self.S-x-v)%p
        return t,(m*(x-t)-y)%p
    def red(self,P):
        x,y=P
        if x.denominator%self.p==0:
            require(y.denominator%self.p==0,'bad reduction')
            return None
        q=mod(x,self.p),mod(y,self.p)
        require(q in self.dic,'image')
        return q
    def masks(self,M,k):
        codes=[self.dic[self.red(M.base)]]
        for point,l in zip(M.gens,M.sizes(k)):
            G=self.red(point)
            D=self.add(G,G)
            trans=[self.dic[self.add(P,D)] for P in self.reps]
            layer=codes[:]
            for _ in range(1,l):
                layer=[trans[i] for i in layer]
                codes.extend(layer)
        by=[0]*len(self.reps)
        for j,i in enumerate(codes):by[min(i,self.neg[i])]|=1<<j
        return by

def models(file,labels):
    ref=json.loads(Path(file).read_text())
    for name,e,pts in curves():
        if not name.isdigit() or name not in labels:continue
        row=ref[name]
        witnesses=[tuple(map(Q,t)) for t in row['witnesses']]
        yield Model(name,e,pts,witnesses,row['lower'])

def data(p,curves,k):
    if p==2 or any(x.numerator*x.denominator%p==0 for x in values):return
    qs=[mod(x,p) for x in core]
    if len(set(qs))!=5:return
    sqrt=[-1]*p
    for t in range(p):sqrt[t*t%p]=t
    tau=[t for t in range(p) if all(sqrt[(1+x*t)%p]>=0 for x in qs)]
    if all(sqrt[x*qs[0]%p]>=0 for x in qs):tau.append(p)
    require(0 in tau and mod(b,p) in tau,'boundary')
    rows={t:[] for t in tau}
    for model in curves:
        c,d=mod(model.c,p),mod(model.d,p)
        e=tuple(mod(x,p) for x in model.e)
        require(len(set(e))==3 and c,'singular')
        g=Group(e,sqrt,k)
        masks=g.masks(model,k)
        for t in tau:
            n,h=(t,1) if t<p else (1,0)
            den=(h+d*n)%p
            x=c*n*pow(den,-1,p)%p if den else p
            require(x in g.absc,('missing root',t,model.name,p))
            rows[t].append(masks[g.absc[x]])
    return rows

def propagate(pool,choices,forced=None):
    state=choices[:]
    left={p:list(rows) for p,rows in pool.items()}
    if forced:
        p,z=forced
        left[p]=[z]
    while True:
        before=state[:]
        for p,rows in pool.items():
            allowed=[0]*len(state)
            live=[]
            for t in left[p]:
                masks=rows[t]
                if all(m&bit for m,bit in zip(masks,state)):
                    live.append(t)
                    for j,w in enumerate(masks):allowed[j]|=w
            if not live:return None,None
            state=[a&s for a,s in zip(allowed,state)]
            left[p]=live
        if before==state:return state,left

def run(path,labels,level,cap,pathout):
    ms=list(models(path,labels))
    print('masks',[m.name for m in ms],'generators',[len(m.gens) for m in ms],flush=True)
    require(ms and set(m.name for m in ms)==set(labels),'models')
    whole=[(1<<prod(m.sizes(level)))-1 for m in ms]
    pool={}
    for p in primes(cap+1):
        block=data(p,ms,level)
        if block:pool[p]=block
    state,left=propagate(pool,whole)
    require(state and all(0 in ts and mod(b,p) in ts for p,ts in left.items()),'required boundary')
    pivots=[p for p,ts in left.items() if len(ts)==2]
    print('primes',len(pool),'first pass',[n.bit_count() for n in state],'pivots',len(pivots),flush=True)
    out={'masks':[m.name for m in ms],'level':level,'cap':cap,'initial_classes':[n.bit_count() for n in whole],
         'state':[n.bit_count() for n in state],'primes':list(pool),'pivots':pivots,'branches':[]}
    prime=107
    require(prime in pivots,'prime 107 does not separate both cases')
    for z in [Q(0),b]:
        chosen,sets=propagate(pool,state,(prime,mod(z,prime)))
        require(chosen and all(mod(z,p) in ts for p,ts in sets.items()),'lost required branch')
        good=[p for p,ts in sets.items() if len(ts)==1]
        L=prod(good)
        out['branches'].append({'z':str(z),'pivot':prime,'forced':good,'modulus':str(L),
          'counts':[n.bit_count() for n in chosen]})
        print(z,'pivot',prime,'forced',len(good),'digits',len(str(L)),'classes',[n.bit_count() for n in chosen],flush=True)
    Path(pathout).write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
    run(sys.argv[1],sys.argv[2].split(','),int(sys.argv[3]),int(sys.argv[4]),sys.argv[5])
