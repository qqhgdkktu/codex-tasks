"""Run with SageMath Python. PARI intervals are separate from exact point checks."""
from sage.all import pari,EllipticCurve,QQ,set_random_seed
from sage.version import version
from factors import curves,dimension,Q
from pathlib import Path
import sys,json

set_random_seed(38081)
pari.setrand(38081)
pari.allocatemem(128*1024**2,silent=True)
out={}
print('SageMath',version,'PARI',pari.version(),flush=True)
for label,e,pts in curves():
    a,b,c=map(QQ,e)
    E=EllipticCurve(QQ,[0,-(a+b+c),0,a*b+b*c+c*a,-a*b*c])
    P=pari.ellinit(list(E.a_invariants()))
    mm=P.ellminimalmodel()
    v,r,s,t=mm[1]
    rank=mm[0].ellrank(3 if label=='-' else 0)
    extra=[]
    for p in rank[3]:
        x,y=p[0],p[1]
        pair=Q(str(v*v*x+r)),Q(str(v**3*y+s*v*v*x+t))
        E(*pair)
        extra.append(pair)
    # Add rational 4-torsion, which need not be visible on the three roots.
    for T in (a,b,c):
        for P4 in E(T,0).division_points(2):
            pair=tuple(Q(str(q)) for q in P4.xy())
            if pair[1]>0:extra.append(pair)
    lb=max(0,dimension(e,pts+extra)-2)
    if lb<int(rank[0]):
        for point in pts:
            for P2 in E(*point).division_points(2):
                if not P2.is_zero():
                    extra.append(tuple(Q(str(q)) for q in P2.xy()))
        lb=max(0,dimension(e,pts+extra)-2)
    result={'pari':[int(rank[0]),int(rank[1])],'lower':lb,
            'witnesses':[[str(x),str(y)] for x,y in extra]}
    out[label]=result
    print(label,lb,result['pari'],len(extra),flush=True)
    Path(sys.argv[1]).write_text(json.dumps(out,indent=2)+'\n')
