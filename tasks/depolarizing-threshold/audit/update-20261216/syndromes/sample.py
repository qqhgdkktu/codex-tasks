"""Diagnostic only. Probe four fixed directions and three generic complex directions per code."""
import numpy as np
from outer import block,syndromes
from orbits import orbits,rows
if not __debug__: raise SystemExit('enable assertions')
def weights(n,g,q):
    # Walsh characters, valid at arbitrary visibility.
    N=1<<n
    x=np.arange(N)
    a=np.zeros(N,dtype=np.int64)
    for i,r in enumerate(rows(n,g)):a^=((x>>i)&1)*r
    wt=np.array([i.bit_count() for i in range(N)])
    V=(1-4*q/3)**wt[x|(a^x[:,None])]
    T=1-2*(wt[x[:,None]&x]%2)
    return (V@T)/N
def run(level):
    rng=np.random.default_rng(2026121624)
    for n in (3,4,5,6):
        maxval=-1.; tests=0; gt=0; nextbest=-1.; count=0
        for g,_ in orbits(n):
            H=weights(n,g,level)
            assert np.max(abs(weights(n,g,3*(1-2**-.5)/4)-syndromes(n,g)))<2e-14
            for s in range(1,1<<n):
                vec=[(1,1,1),(1,0,1),(1,1,0),(0,1,1),*rng.random((3,3))]
                for i,r in enumerate(vec):
                    x,y,z=r/np.linalg.norm(r)
                    u=np.array([1+z,x+1j*y])/np.sqrt(2*(1+z))
                    pairs,F=block(H,s,u)
                    ev=np.linalg.eigvalsh(F[1:])[:,1]
                    j=ev.argmax()
                    if ev[j]>maxval:
                        maxval=ev[j];best=(g,s,i,int(pairs[j+1,0]),tuple(map(float,u.view(float))))
                    tests+=1
                    count+=len(ev)
                    gt+=int(np.sum(ev>.500000001))
                    if (ev<.499999999).any(): nextbest=max(nextbest,max(ev[ev<.499999999]))
        print('q',level,'n',n,'inputs',tests,'external blocks',count,'max',maxval,'above tolerance',gt,'largest below tolerance',nextbest,'best',best,flush=True)
if __name__=='__main__':
    run(3*(1-2**-.5)/4)
    run(.22139222157712458)
