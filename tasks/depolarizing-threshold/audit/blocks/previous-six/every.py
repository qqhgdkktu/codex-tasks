"""Verify every saved six-site input at the entire q3 enclosure. Exactly the stored binary entries."""
from certify import np,sys,verify,q,time
if not __debug__:raise SystemExit('enable assertions')
from pathlib import Path
import hashlib
def states():
    A=np.load('branch.npz',allow_pickle=False)['u']
    B=np.load('refined.npz',allow_pickle=False)['u']
    assert A.shape==(480,64) and B.shape==(35,2,64)
    return np.concatenate([A,B.reshape(70,64)])
def fingerprint(x):
    return hashlib.sha256(x.astype('<c16').tobytes()).hexdigest()
def audit(a,b):
    st=time.time()
    print('q interval',q,flush=True)
    for i,x in enumerate(states()):
        if i%b!=a:continue
        print('BEGIN',i,flush=True)
        verify(x,'0.5')
        print('PASS',i,fingerprint(x),round(time.time()-st,1),flush=True)
def logs():
    found={}
    for path in sorted(Path('.').glob('all-*.log')):
        for line in path.read_text().splitlines():
            if line.startswith('PASS '):
                _,j,h,_=line.split()
                assert int(j) not in found
                found[int(j)]=h
    assert found=={i:fingerprint(x) for i,x in enumerate(states())}
    print('ALL 550 input hashes and recorded tests OK',flush=True)
if __name__=='__main__':
    if len(sys.argv)==2 and sys.argv[1]=='logs':logs()
    elif len(sys.argv)==3:audit(*map(int,sys.argv[1:]))
    else:audit(0,1)
