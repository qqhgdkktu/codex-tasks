"""Direct test of coordinate sections in the 84 next norm equations."""
from sage.all import ZZ, QuadraticField, vector, Qp, kronecker_symbol
from localpoints import d, e, alpha_at
from rational import row
from quartic import adjustlattice, getroot, num, base
from direct import oddhs
from pathlib import Path
import json

def cases():
    cert = json.load(open("quartic.json"))
    for chart in json.load(open("midnorm.json"))["charts"]:
        l, m = chart["l"], chart["m"]
        k = (d, e)[l]
        K = QuadraticField(k, "r")
        al = [v*t for v,t in zip(alpha_at(l, K.gen())[:4],row(m)[:4])]
        a = al[0]
        for j in range(4):
            x,y = getroot(K,m,j)
            B,L,*_ = adjustlattice(k,K,a,x,y)
            z = cert[str(m)][j]
            _,v,w,_ = map(ZZ,z["pre"])
            r = B.transpose()*vector(ZZ,[v,w])
            t = (r[0] + r[1]*K.gen())/L
            for line in z["terms"]:
                x0,y0,_,_ = map(ZZ,line)
                t *= x0+y0*K.gen()
            for i,b in enumerate(al[1:],1):
                p,q = getroot(K,m,j,i)
                assert p*p-b*q*q == x*x-a*y*y
                for sign in [1,-1]:
                    c=2*t*(x+sign*p)
                    assert c
                    yield [int(m), j, i, sign], k, a,b,c

def local(x,r):
    t = num(x,r)
    assert t and t.precision_relative()>5
    return t

def find(k,a,b,c):
    out = {}
    for p in base[1:]:
        if p==2 or kronecker_symbol(k,p)!=1:
            continue
        r = Qp(p,120)(k).sqrt()
        for w in [r,-r]:
            A,B,C = (local(z,w) for z in [a,b,c])
            for v,left,right in [('W',C,B), ('Z',-A*B*C,B), ('Y',C,A*B), ('X',-B*C,A*B)]:
                if v not in out and oddhs(left,right)==-1:
                    out[v] = [int(p), int(w.residue())]
            if len(out)==4:
                return out
    return out

if __name__ == "__main__":
    obs = []
    for key,k,a,b,c in cases():
        ob = find(k,a,b,c)
        if len(ob) != 4:
            print("No full local certificate from this prime list for", key)
            raise SystemExit(1)
        obs.append([key,ob])
    assert len(obs) == 168
    print("Found witnesses for 672 coordinate sections.")
    Path("sections.json").write_text(json.dumps(obs)+"\n")
