"""Six-site fixed rays. Exact arithmetic in Q(omega), interval Acb proof."""
from fixed import check
from flint import acb,acb_mat,arb,ctx
from search import phi,exact,unit,ent,np,sys
def make(a,z,b,c,d):
    om=acb(-1,arb(3).sqrt())/2
    v=acb_mat(64,1)
    for k in range(8):
        if k.bit_count()==1:v[56+k,0]=z
        for i,j in enumerate([1,2,4]):
            v[8*j+k,0]=[c*(om.conjugate()**i),a,b*(om**i),d*(om.conjugate()**i)][k.bit_count()]
    return v
if __name__=='__main__':
    check(make(12,1,3,-5,1),'.20','.22074530111','.22074530112')
