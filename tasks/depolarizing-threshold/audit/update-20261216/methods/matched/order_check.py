"""Interval test of selected phase signs for the n+2-word family."""
from pathlib import Path
import sys
n=int(sys.argv[1])
if not __debug__:raise SystemExit('enable assertions')
if n==5:
    from rays import check, np
    pairs=[(1,'.21675479757','.21675479760'),(-1,'.21673404579','.21673404583')]
    for s,lo,hi in pairs:
        x=np.zeros(32,complex)
        x[[0,1,2,4,8,16]]=1
        x[31]=s
        check(x,lo,hi)
elif n==6:
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'novel6'))
    from fixed import check,M
    for s,lo,hi in [(1,'.21653600431','.21653600434'),(-1,'.21653626268','.21653626271')]:
        u=M(64,1,[1 if i.bit_count()<=1 else s if i==63 else 0 for i in range(64)])
        check(u,'0.30',lo,hi)
else:raise ValueError(n)
print('threshold intervals PASS',n)
