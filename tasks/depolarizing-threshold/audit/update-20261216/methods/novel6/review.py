"""Diagnostic, not a proof: independently recalculate stored numerical scores and compare basins."""
from islands import *
from scipy.spatial.distance import cdist
import hashlib
if not __debug__:raise SystemExit('enable assertions')
A=np.load('islands.npz',allow_pickle=False)
Z=A['rows'];U=A['u'];T=A['desc']
assert Z.shape==(540,12) and U.shape==(540,64) and int(A['seed'])==163760
seen=set();err=0.;disc=0.
for k,(u,z) in enumerate(zip(U,Z)):
    assert (k//60,k%60//3,k%3)==tuple(z[:3])
    assert abs(np.linalg.norm(u)-1)<2.e-13
    seen.add(hashlib.sha256(u.astype('<c16').tobytes()).hexdigest())
    assert np.max(abs(signatures(u)-T[k]))<1.e-12
    gap,v,e=exact(u)
    assert abs(gap-z[3])<3.e-12 and abs(.5-e[-2]-z[10])<3.e-12
    assert abs(ent(u)[0].min()-z[4])<2.e-12
    loss,_=objective(np.stack([u,v]).ravel().view(float))
    err=max(err,abs(loss-gap))
    assert abs(loss-gap)<3.e-12
print('distinct binary inputs',len(seen),'of',len(Z),'max gap disagreement',err)
print('optimizer successes',int(Z[:,9].sum()),'min gap',Z[:,3].min(),'min gap with h>=.2',Z[Z[:,4]>=.2,3].min())
for stage in range(3):
    curr=T[stage::3]
    for tol in (1.e-3,1.e-5):
        uniq=[]
        for t in curr:
            if all(np.linalg.norm(t-s)>tol for s in uniq):uniq.append(t)
        print('stage',stage,'tolerance',tol,'greedy separated profile count',len(uniq))
B=np.load('cross.npz',allow_pickle=False)
Z,U=B['rows'],B['u']
assert Z.shape==(15,7)
for i,(u,v) in enumerate(U):
    assert (i//5,i%5)==tuple(Z[i,:2])
    assert abs(ent(u)[0].min()-Z[i,2])<2e-12
    assert abs(exact(u,1-4*Z[i,3]/3)[0])<2.e-12
    assert abs(exact(v)[0]-Z[i,4])<2.e-12
print('perturbed mixes',int((Z[:,1]>0).sum()),'q range',Z[Z[:,1]>0,3].min(), Z[Z[:,1]>0,3].max())
print('min released gap',Z[:,4].min(),'max released h',Z[:,5].max())
print('NUMERICAL RECORDS PASS')
