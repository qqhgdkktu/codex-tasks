"""Lie directions at 83 for the seven genus-two character quotients."""
from base.directions import Model, ExceptionalChart, times
from check import T,Q
from disks import red

if not __debug__: raise RuntimeError("Enable assertions")
p=83

def models():
    for i,t in enumerate(T):
        F=T[:i]+T[i+1:]
        yield i, F, Q(0)
        yield i, F, t
    yield 6, tuple(s-T[-1] for s in T[:-1]), Q(0)


def direction(ts,q):
    f=[1]
    for t in ts:
        f=times(f,[1,red(t/(1+q*t),p*p)])
    assert len({c%p for c in [red(t/(1+q*t),p) for t in ts]}|{0})==6
    n=Model(f,p,p).order()
    M=Model(f,p,p*p)
    for D in M.translations():
        try:
            E=M.shifted(D,n)
            l,j=M.direction(D,E)
        except ExceptionalChart:
            continue
        return n,(l,(j+red(q,p)*l)%p)
    raise ArithmeticError("No valid chart")


def run():
    data=list(models())
    outputs=[]
    for i,F,q in data:
        n,vec=direction(F,q)
        outputs.append((n,vec))
        print("model",i,"center","omitted" if q else "zero","order",n,"line vector",vec)
    det=[]
    for j in range(0,12,2):
        a,b=outputs[j][1]
        c,d=outputs[j+1][1]
        det.append((a*d-b*c)%p)
    assert det==[4,48,81,7,38,55] and outputs[-1]==(788,(74,73))
    print("Nonzero determinants at 83",det)
    print("Known logarithmic dimension at least",35+2*len(det)+1)


if __name__=="__main__":
    run()
