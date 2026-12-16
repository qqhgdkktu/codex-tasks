"""Numerical comparison on complex logical qubits with independent direct channel mixing."""
from check_graph import channel, np, examples
from graph import coefficients
from itertools import combinations
if not __debug__:raise SystemExit('enable assertions')
q=3*(1-2**-.5)/4
rng=np.random.default_rng(20261216)
def reference(u,v,n):
    rho=channel(np.outer(u,u.conj()),q,n)
    C=channel(np.outer(v,u.conj()),q,n)
    l,V=np.linalg.eigh(rho)
    B=V.conj().T@C@V
    return np.sum(abs(B)**2/(l[:,None]+l[None,:]))
def predicted(P,H,s,cos,sin,phase):
    R=np.array([(2*cos*sin*phase.real)**2,(2*cos*sin*phase.imag)**2,(cos*cos-sin*sin)**2])
    assert abs(sum(R)-1)<1e-12
    ans=0.
    for j in range(len(P)):
        k=j^s
        if k<j: continue
        w=P[j]+P[k]
        d=(np.array([H[j]+H[k],H[j]-H[k],P[j]-P[k]])/w)**2
        ans+=w/2*(sum(d)-((d*(1-d))@R)/((1-d)@R))
    return ans
def main():
    cnt=0;worst=0.
    for n in (4,5,6,7,8):
        N=1<<n
        masks=[(1<<(n-1))-1,*[int(v) for v in rng.integers(1,1<<(n*(n-1)//2),size=3)]]
        for g in masks:
            z=np.arange(N)
            a=np.ones(N)/np.sqrt(N)
            for k,(i,j) in enumerate(combinations(range(n),2)):
                if g>>k&1:a*=1.-2*((z>>i)&(z>>j)&1)
            A,B,D=coefficients(n,g)
            T=(np.array(A)+np.sqrt(2)*np.array(B))/D
            for s in (2,int(rng.integers(1,N))):
                b=a*np.array([(-1)**((j&s).bit_count()) for j in range(N)])
                theta=rng.random()*np.pi/2
                phase=np.exp(2j*np.pi*rng.random())
                c,d=np.cos(theta),np.sin(theta)
                u=c*a+phase*d*b;v=-d*a+phase*c*b
                f=reference(u,v,n)
                M=predicted(T[0],T[s],s,c,d,phase)
                worst=max(worst,abs(f-M))
                assert worst<3e-11
                if g==34 and n==4 and s==2:
                    # Vertex 1 is isolated. The logical qubit is a single
                    # physical qubit, saturating the bound for all angles.
                    assert abs(f-.5)<2e-14 and abs(M-.5)<2e-14
                else:
                    assert max(f,M)<.5
                cnt+=1
    print('Complex logical orientations PASS',cnt,'max discrepancy',worst)
if __name__=='__main__':main()
