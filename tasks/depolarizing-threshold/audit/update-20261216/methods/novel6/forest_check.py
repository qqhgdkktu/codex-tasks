"""Equal Schmidt spectra for all 31 cuts, different fixed-vector thresholds."""
from fixed import check
from flint import acb_mat
from search import parts,perms
def forest(s):
    v=[0]*64
    for i in [0,3,12,48]:v[i]=1
    v[63]=s
    return acb_mat(64,1,v)
if __name__=='__main__':
    check(forest(1),'.39999','.21605183948','.21605183949')
    check(forest(-1),'.39999','.21651174722','.21651174723')
    print('both forest rays PASS')
