"""Reconstruct four-cycle candidates with two outstanding opposite pairs."""
from sage.all import QQ, EllipticCurve
from itertools import combinations
from pivots import check,params
from verify import r5
import sys,json
from pathlib import Path

def example(row,n):
    s,L,p,q,r=map(QQ,params(*row))
    E=EllipticCurve([0,s+1/s,0,1,0])
    A=E.lift_x(L)
    U=E.lift_x(QQ(1))
    check(U.order()==4)
    T=n*A
    if T.is_zero() or (T+U).is_zero():
        return None
    t=T[0]
    z=(T+U)[0]
    if t in (0,-1,1) or z in (0,-1,1):
        return None
    h=L-1
    K=(1+s)**2/s
    D=L/h
    check((t-1)**2*(z-1)**2==4*K*t*z)
    a=[p,q,r]+[(L*v-1)/p for v in (t,1/t,z,1/z)]
    if 0 in a or len(set(a))!=7:
        return None
    for v,u in zip((t,1/t,z,1/z),a[3:]):
        check(1+q*u==D*(L+1/s)*(1+s*v)/p**2)
        check(1+r*u==D*(L+s)*(1+v/s)/p**2)
    for i,j in [(3,5),(3,6),(4,5),(4,6)]:
        check(r5(a[:3]+[a[i],a[j]])==0)
    missing=[(i,j)for i,j in combinations(range(7),2) if not (1+a[i]*a[j]).is_square()]
    predicted=[(i,i+1)for i,v in [(3,t),(5,z)] if not (h*h+K-h*(v-1)**2/v).is_square()]
    check(missing==predicted)
    return dict(row=row,n=n,entries=list(map(str,a)),missing=missing)

if __name__=="__main__":
    data=json.loads(Path(sys.argv[1]).read_text())
    rows=[row for obs in data["obstructions"] if obs["prime"] is not None for row in [obs["row"]]]
    hist=[0,0,0]
    for row in rows:
        for n in range(3,14,2):
            record=example(row,n)
            if record:
                hist[len(record["missing"])]+=1
                if row==[8,15,13,17] and n==3:
                    print(json.dumps(record))
    print("Nondegenerate trials by number of failed pairs",hist)
