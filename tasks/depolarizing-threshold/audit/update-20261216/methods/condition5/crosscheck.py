"""Numerical controls for the analytic bounds. They are separate from verify.py."""
from condition import *
from parallel import calc2
from pathlib import Path
from itertools import permutations
rng=np.random.default_rng(20261216)
def rand(*s):return rng.normal(size=s)+1j*rng.normal(size=s)
n=0
for k in range(24):
    u=normalize(rand(32))
    W=normalize(rand(32,32))
    if k%2:
        # noncommuting Pauli directions and arbitrary local scalar coefficient
        z=rng.uniform(.25,1)
        V=normalize(rand(16,16))
        w=[normalize(rand(16,16)),.093*V,.081*V, V]
        W=sum(np.kron(a,t) for a,t in zip(p,w))
        assert calc(u,W,0)['weak']>0
    for j in range(5):
        h=calc(u,W,j);n+=1
    val,sep,c,G,stiff=calc2(u,W)
    assert val>=sep-1e-10
    assert val<=avg(u,D(W,W))+1e-10
print(n,"random-site checks and 24 comparisons PASS")
d=np.load(Path(__file__).with_name('joint1.npz'),allow_pickle=False)
u,W=d['u'],d['W']
val,sep,c,G,stiff=calc2(u,W)
p_xz=c-l*l*(np.sqrt(G[0,0]+G[2,2]+2*G[0,2])+np.sqrt(G[1,1]))**2
assert np.max(abs(np.array([val,sep,p_xz])-[.00026114069448,-.00012415033352,.00014670264115]))<1e-12
print("Dense solve on 256 variables agrees with the odd-sector interval signs PASS")
