"""Check the row support from the four-site certificate."""
from pathlib import Path
import sys
if not __debug__:raise SystemExit("Require assertions")
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"endpoint"))
import spans as h
import numpy as np
h.setup()
assert h.word(0)==(0,0,0)
active=[(j,k) for j,B in enumerate(h.ys[0]) for k,row in enumerate(B) if row.any()]
assert active==[(1,0)]
D=h.spins[1][0]
assert np.array_equal(D@h.swap(0,1),-D)
assert np.array_equal(D@h.S12,D) and np.array_equal(D@h.S23,D)
count=bad=0
for js in h.it.combinations_with_replacement(range(3),4):
    rows=h.rows4(js);block=h.pencil(js,0)
    out=np.array([not any(j==1 and k==0 for j,k in zip(js,row)) for row in rows])
    assert not np.any(block[:,out,:])
    count+=len(rows);bad+=int(out.sum())
print('Four sites, 15 types, row count',count,'excluded rows',bad,'spectator',active,'PASS')
