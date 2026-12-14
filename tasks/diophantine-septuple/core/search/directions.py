"""Generate additional directions using PARI, and certify them by reduction."""
from charts import *
from probe import run,rank

def points(pari,C):
    scale=math.lcm(*(int(x.denominator)for x in C.t))
    d=[int(x*scale*scale) for x in C.d]
    E=pari.ellinit([0,sum(d),0,sum(x*y for x,y in itertools.combinations(d,2)),math.prod(d)])
    rankdata=pari.ellrank(E,0)
    pts=[]
    for p in rankdata[3]:
        x=Q(str(p[0]))/(scale**2); y=Q(str(p[1]))/(scale**3)
        assert y*y==math.prod(x+d for d in C.d)
        pts.append((x,y))
    return pts

def new(C,pts,base,found):
    ps=run(C,pts+tuple(found),3,24)
    rows=[v for p,v in ps]
    cols=list(range(6))
    def size(cs):
        return rank([tuple(v[i] for i in cs) for v in rows])
    if size(cols)<base:return [],[]
    for i in range(len(found)):
        if size(cols+[6+i])>size(cols):cols.append(6+i)
    chosen=[found[i-6] for i in cols[6:]]
    return chosen,[p for p,v in ps]

def generate(folder):
    start=time.monotonic()
    pari=Pari()
    pari.default("nbthreads", 1)  # Keep the independent PARI enumeration single-threaded.
    pari.allocatemem(48*1024*1024,256*1024*1024,silent=True)
    bycase={(g['name'],g['triple']):g['rank'] for g in map(json.loads,open('relations.jsonl'))}
    H=Counter()
    with open('directions.jsonl','w') as f:
        for i,(name,ids,idx,C,pts) in enumerate(trials(folder)):
            pari.setrand(1+int(name[2:])*1000+int(ids))
            base=bycase[name,ids]
            more,ps=new(C,pts,base,points(pari,C))
            H[len(more)]+=1
            if more:
                print(json.dumps(dict(name=name,triple=ids,rank=base,primes=ps,extra=[strings(P) for P in more])),file=f,flush=True)
            if name=='AS086':print(name,ids,base,len(more),flush=True)
            if i%50==49:print(i+1,round(time.monotonic()-start,2),H,flush=True)
    print('total',H)

if __name__=='__main__':generate(Path(sys.argv[1]))
