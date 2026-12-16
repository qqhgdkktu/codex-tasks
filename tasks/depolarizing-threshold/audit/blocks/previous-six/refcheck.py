"""Re-evaluate the released and constrained trials, and test a rational cyclic state."""
from fixed import *
from refine import root,merit
from fractions import Fraction
if not __debug__:raise SystemExit('enable assertions')
def extended():
    f=np.load('refined.npz')
    r,x=f['rows'],f['u']
    assert x.shape==(35,2,64) and r.shape==(35,6)
    y=x[0].copy().ravel().view(float)
    v=unit(np.random.default_rng(11623).normal(size=len(y)))
    p=(.22139,.25,np.full(31,.0001),.47)
    assert abs((merit(y+v*1e-6,*p)[0]-merit(y-v*1e-6,*p)[0])/2e-6-merit(y,*p)[1]@v)<1e-7
    for i,((u,v),row) in enumerate(zip(x,r,strict=True)):
        assert abs(np.linalg.norm(u)-1)+abs(np.linalg.norm(v)-1)<1e-12
        assert abs(ent(u)[0].min()-row[2])+abs(root(u)-row[3])+abs(exact(v)[0]-row[4])<1e-11
    print('35 pairs checked, minimum released gap',r[:,4].min(),flush=True)
    assert list(np.flatnonzero(r[:,4]<=0))==[2,34]
    for i in [2,34]:
        print('released',i,flush=True)
        ch.verify(x[i,1],'0.5')
    for i,level,lo,hi in [(1,'.01','.22136574118','.22136574120'),(9,'.10','.22109477317','.22109477320')]:
        u=np.rint(x[i,0].view(float)*2**36).view(complex)/2**36
        check(ch.mat(u[:,None]),level,lo,hi)
def cyclic():
    y=np.zeros(64,dtype=object)
    for j in range(6):
        for i,v in enumerate([66704,29007036,40626447],1):y[1<<j|1<<((j+i)%6)]=v
    n=y@y
    cuts=[Fraction(n*n-sum(t*t for t in (y[p]@y[p].T).flat),n*n) for p in perms]
    assert min(cuts)==Fraction(4,9) and cuts.count(Fraction(4,9))==6
    print('prism, exact minimum linear entropy 4/9, six cuts')
    check(M(64,1,y.tolist()),'.4444','.22056888543','.22056888544')
    ch.q=R('0.22139222')
    for i in (0,1):
        print('cyclic weight',i,flush=True)
        v=np.array([j.bit_count()==i for j in range(64)],complex)
        ch.verify(v,'0.5')
    print('cyclic controls PASS')
if __name__=='__main__':
    extended()
    cyclic()
