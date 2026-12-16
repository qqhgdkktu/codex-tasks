from chiral import *
from fixed import check
import certify as ch
old=np.load('old.npz',allow_pickle=False)['u'][0]
print('OLD',ent(unit(old))[0].min(), root(old),flush=True)
check(ch.mat(old[:,None]),'.2','.22072649816','.22072649817')
