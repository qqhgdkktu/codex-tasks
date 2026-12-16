"""Diagnostic summaries and the provenance of the two irregular rounded examples."""
from search import np,ent,exact,unit
D=np.load('lift161951.npz',allow_pickle=False)
h=D['h'].min(axis=1)
assert len(h)==576 and len(set(D['id']))==192 and set(D['group'])==set(range(8))
print('starts',len(set(D['id'])),'rows',len(h),'flagged converged',D['ok'].sum())
print('threshold, rows, min deficit')
for t in [0,.001,.01,.1,.2,.3,.4,.45,.48,.499999999]:
    keep=h>=t
    print(t,keep.sum(),D['f'][keep].min(initial=1))
print('negative rows',np.sum(D['f']<0),'largest h among them',h[D['f']<0].max(initial=0))
v=np.round(D['u'][[432,254]]*2**36)/2**36
assert np.array_equal(v,np.load('candidates.npz',allow_pickle=False)['u'])
for j in [65,432,254,int(D['f'].argmin())]:
    assert abs(exact(D['u'][j])[0]-D['f'][j])<1.e-12
    assert np.max(abs(ent(D['u'][j])[0]-D['h'][j]))<1.e-12
print('provenance OK')
