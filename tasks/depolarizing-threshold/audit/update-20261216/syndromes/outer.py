"""Two-dimensional transition blocks. Cross-check all entries at q1.
This script uses floating point. No claim about the full Bloch sphere follows from sampling.
"""
from check_graph import channel, np
from graph import coefficients
from itertools import combinations
if not __debug__: raise SystemExit('enable assertions')
q=3*(1-2**-.5)/4
def syndromes(n,g):
    A,B,D=coefficients(n,g)
    return (np.asarray(A)+np.sqrt(2.)*np.asarray(B))/D
def block(H,s,u):
    """F for input u0|G>+u1|s>. Returns label pairs, 2 by 2 blocks."""
    x=np.arange(len(H))
    r=x[x<(x^s)]
    # The representatives r have the leading bit of s clear, so r^t is a representative.
    assert not np.any(r&(1<<(int(s).bit_length()-1)))
    d=len(r)
    j=r[None,:]
    t=r[:,None]
    R=np.zeros((d,2,2),complex)
    C=np.empty((d,d,2,2,2),complex) # t,j,v-index,row,col
    for i,k in ((0,0),(0,1),(1,0),(1,1)):
        for y in (0,1):
            C[:,:,i^y,i,k]=H[t^((i^k)*s),j^(y*s)]*np.conj(u[k^y])
            R[:,i,k]+=H[(i^k)*s,r^(y*s)]*u[i^y]*np.conj(u[k^y])
    L,V=np.linalg.eigh(R)
    assert np.min(L)>0
    rank=np.full(len(x),-1)
    rank[r]=np.arange(d)
    m=rank[t^j]
    assert np.min(m)>=0
    Z=V[m].conj().swapaxes(-1,-2)[:,:,None]@C@V[None,:,None]
    Z/=np.sqrt(L[m][:,:,None,:,None]+L[None,:,None,None,:])
    F=np.einsum('tjaik,tjbik->tab',Z.conj(),Z)
    return np.stack((r,r^s),axis=1),F
def physical(n,g,s,u):
    # Independently build the channel on every input coordinate in the physical basis.
    N=1<<n
    x=np.arange(N)
    ket=np.ones(N)/np.sqrt(N)
    for k,(i,j) in enumerate(combinations(range(n),2)):
        if g>>k&1:ket*=1.-2*((x>>i)&(x>>j)&1)
    G=ket[:,None]*np.array([[(-1)**((i&j).bit_count()) for j in range(N)] for i in range(N)])
    psi=G[:,[0,s]]@u
    rho=channel(np.outer(psi,psi.conj()),q,n)
    C=channel(np.eye(N)[:,:,None]*psi.conj()[None,None,:],q,n)
    l,V=np.linalg.eigh(rho)
    B=(V.conj().T@C@V)/np.sqrt(l[None,:]+l[:,None])
    B=B.reshape(N,-1)
    return G.T@(B.conj()@B.T)@G
def cases():
    worst=0.; tested=0; control=0.
    rng=np.random.default_rng(2026121623)
    for n in (4,5,6):
        N=1<<n
        masks=[0,(1<<(n-1))-1,*map(int,rng.integers(1,1<<(n*(n-1)//2),size=4))]
        for g in masks:
            H=syndromes(n,g)
            for s in (2,int(rng.integers(1,N))):
                u=rng.normal(size=2)+1j*rng.normal(size=2)
                u/=np.linalg.norm(u)
                pairs,M=block(H,s,u)
                assert np.max(abs(M[0]@u-u*.5))<1e-12
                direct=physical(n,g,s,u)
                full=np.zeros_like(direct)
                for I,Y in zip(pairs,M):full[np.ix_(I,I)]=Y
                worst=max(worst,np.max(abs(direct-full)))
                control=max(control,np.max(abs(M[1:,0,1])))
                tested+=1
    assert worst<2.e-12 and control>1.e-3
    print('Outer blocks PASS inputs',tested,'max discrepancy',worst,'nonzero coupling',control)
if __name__=='__main__':cases()
