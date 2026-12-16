"""Exact necessary combinatorics vs witnesses: ranks of the actual split matrices, all ten pairs."""
from flint import fmpz_mat
from census import *
def example(c,amps):
    delta=[]
    rs=[]
    for m in masks:
        rows=[i for i in range(32)if (i&m)==i]
        cols=[i for i in range(32)if (i&m)==0]
        vals=dict(zip(c,amps))
        A=fmpz_mat([[vals.get(i|j,0)for j in cols]for i in rows])
        rs.append(A.rank()); delta.append(int((A*A.transpose()).det()))
        assert rs[-1]<=best(c,m)
    return rs,delta
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    print('masks',masks)
    for i,c in enumerate(C):
        if not all_pairs(c) and sum(hist(c))<39:continue
        ones=example(c,[1]*6); distinct=example(c,range(1,7))
        expected=[best(c,m)for m in masks]
        print(i, c,'matching',expected,'ranks at ones',ones[0],'det',ones[1],'ranks 1..6',distinct[0])
        assert expected==distinct[0]
    assert example(C[420],[1]*6)[1]==[3,3,4,4,3,3,4,4,4,4]
    assert sum(x==0 for x in example(C[417],[1]*6)[1])==2
    print('PASS matching upper bounds and explicit ranks')
