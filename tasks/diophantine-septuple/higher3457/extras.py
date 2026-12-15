from sage.all import ZZ,GF,matrix,prime_range,kronecker_symbol
import localpoints as loc
from precompute import one,small,d,e
import json

def goodreps(p,F):
    res=loc.W[:4]
    def rank():
        return matrix([loc.mask(F,loc.pointmask(p,i,x)) for i,x in enumerate(res)]).rank()
    if rank()==4:
        return res
    for j in range(1,1000):
        x=ZZ(j)
        if loc.fvalue(x)%p and F(loc.fvalue(x)).is_square():
            res.append(x)
            if rank()==4:
                return res
    raise AssertionError
loc.reps=goodreps
out={}
for p in prime_range(103,4700):
    if p in small or kronecker_symbol(d,p)!=1 or kronecker_symbol(e,p)!=1: continue
    try:
        out[str(p)]=one(p)[0]
    except (AssertionError,ValueError,ZeroDivisionError) as err:
        print("skip",p,type(err).__name__,flush=True)
        continue
    if len(out)==100: break
print(len(out),flush=True)
json.dump(out,open('extra.json','w'))
