"""Both endpoint checks on each independently specified, unnormalized algebraic vector."""
from certify_chiral import *
from fixed import check
import certify as ch
# I=(a,z,b,c,d) gives (a W+z |111>) W + b P D + bar(P)(c |000> + d |111>).
cases=[
 ((4,1,1,-2,1),'.25','.22037893313','.22037893314'),
 ((4,1,1,-2,-1),'.25','.22024664040','.22024664041'),
 ((35,4,8,-16,2),'.20','.22073700437','.22073700438'),
 ((35,4,8,-16,-2),'.20','.22069143886','.22069143887'),
 ((52,6,14,-20,3),'.20','.22075526904','.22075526905'),
 ((12,1,3,-5,1),'.20','.22074530111','.22074530112'),
 ((209,26,56,-81,12),'.20','.22075548704','.22075548705'),
]
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    for I,h,lo,hi in cases:
        print('I',I,flush=True)
        check(make(*I),h,lo,hi)
    print('all fixed and phase pairs PASS',flush=True)
