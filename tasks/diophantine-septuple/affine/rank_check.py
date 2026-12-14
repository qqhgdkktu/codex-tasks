"""Recompute the Selmer bounds, torsion and, where needed, the pairing checks.
Run with SageMath's Python in the environment in ../unbounded/README.md.
"""
from verify import G2,HERE,EXTRA,inputs
import csv
from check import check_rank

if not __debug__:
    raise RuntimeError('Assertions required')


def main():
    rows,ts = inputs()
    with (G2/'manifest.csv').open(newline='') as f:
        data = {v['id']:v for v in csv.DictReader(f)}
    counts = {5:0,7:0}
    for r in rows:
        key = r['id']
        print('Checking',key,flush=True)
        a = ts[key]
        if key in EXTRA:
            m,path,sign = 5,HERE/'certificates'/(key+'.json'),'n/a'
        else:
            d = data[key]
            assert d['result']=='excluded' and sorted(d['sequence'])==list('123456')
            a = tuple(a[int(j)-1] for j in d['sequence'])
            m,path,sign = int(d['selmer_dimension']),G2/'certificates'/d['certificate'],d['pairing_sign']
        assert m in (5,7) and sign == ('-1' if m == 7 else 'n/a')
        assert check_rank(path,a,m)==(1,sign)
        counts[m]+=1
    assert counts=={5:15,7:56}
    print('Rechecked rank at most one and rational torsion of order 16 on 71 curves.',counts)


if __name__=='__main__':
    main()
