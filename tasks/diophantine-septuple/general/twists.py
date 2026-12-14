"""Remaining small geometric ratios. A second family of elliptic quotients."""
from progressions import Q,support,primes,bound,Path,require,sys,json,gcd,square_set
from itertools import combinations
def Ds(q):
    # Every p dividing D divides num(q)-den(q), and p=2 or 1 mod 4.
    ds=[1]
    for p in support(q.numerator-q.denominator):
        if p%4!=3:ds+= [p*t for t in ds]
    return sorted(ds)

def triple(q,D):
    # Shifting all indices by 2 yields a second positive abscissa on the
    # same curve. Two different +/- pairs would need |2E(Q)| >=5.
    for h in range(2,9):
        for j in range(1,h):
            for i in [0,1]:
                if not any((n-i)%2==0 for n in range(-5,4-h)):continue
                e=tuple(-D*q**l for l in [i,i+j,i+h])
                try:r=bound(e,support)
                except ValueError as ex:
                    if 'local basis' in str(ex):continue
                    raise
                require(r>=0,'upper')
                if r==0:return [i,j,h]
    return None

def run(input,output):
    bank=json.loads(Path(input).read_text())
    out={}
    for s,record in bank.items():
        if record:continue
        q=Q(s)
        out[s]={str(D):triple(q,D) for D in Ds(q)}
        if len(out)%100==0:print(len(out),flush=True)
    Path(output).write_text(json.dumps(out,indent=2)+'\n')
    print('obligations',sum(len(v)for v in out.values()))
    print('pending',[(s,D)for s,v in out.items() for D,row in v.items() if not row][:50])
if __name__=='__main__':run(*sys.argv[1:])
