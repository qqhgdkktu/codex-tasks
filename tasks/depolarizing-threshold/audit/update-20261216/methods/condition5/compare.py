"""Optional comparison to the exact binary64 contents of the candidate file."""
from verify import *
from pathlib import Path
import numpy as np
from hashlib import sha256
f=Path(__file__).with_name('joint1.npz')
print('candidate SHA256',sha256(f.read_bytes()).hexdigest())
ref=np.load(f,allow_pickle=False)
for name,truth in [('u',u),('W',W)]:
    A=ref[name]
    assert np.isrealobj(A) and A.size==truth.ncols()*truth.nrows()
    entries=[b(m)/n for m,n in (float(z).as_integer_ratio() for z in A.ravel())]
    X=mat(truth.nrows(),truth.ncols(),entries)
    distance=sq(truth-X).sqrt()
    print(name,'Frobenius distance from true pair',distance)
    assert distance<b('1e-11')
print('Both distances < 1e-11 PASS')
