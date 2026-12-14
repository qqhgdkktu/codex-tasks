"""Build the index of the 67 inputs in Theorems 1, 2 and 5, in CSV form."""
import csv
import io
import json
from pathlib import Path
import sys
from fractions import Fraction as Q
from itertools import combinations
from elliptic.census_orbits import square, regular

HERE = Path(__file__).resolve().parent

def index():
    table = {w['id']:w['T'] for w in json.loads((HERE/'genus2/jets.json').read_text())}
    rows = {r['id']:r for r in csv.DictReader((HERE/'genus2/manifest.csv').open())}
    assert sorted(rows) == sorted(table) and 'S4133' not in table and len(table)==66
    table['S4133'] = next(csv.reader((HERE/'S4133.csv').open()))[1].split()
    out = io.StringIO()
    w = csv.writer(out,lineterminator='\n')
    w.writerow(['id','extension','theorem','factors','rank_lower','rank_upper',
                'local_prime','regular_five_subsets','a1','a2','a3','a4','a5','a6'])
    seen = set()
    for name in sorted(table):
        T = tuple(map(Q,table[name]))
        assert len(set(T)) == 6 and 0 not in T and all(square(1+x*y) for x,y in combinations(T,2))
        key = min(tuple(sorted(T)),tuple(sorted(-x for x in T)))
        assert key not in seen
        seen.add(key)
        k = sum(regular(*z) for z in combinations(T,5))
        if name=='S4133':
            mode = ['excluded',5,5,1,1,139]
        else:
            r = rows[name]
            is_open = name=='S3457'
            assert r['result'] == ('open' if is_open else 'excluded')
            mode = [r['result'],1 if is_open else 2,6,1,3 if is_open else 1,r['p']]
        w.writerow([name,*mode,k,*table[name]])
    return out.getvalue()

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    result = index()
    if sys.argv[1:] == ['--check']:
        assert result == (HERE / 'results.csv').read_text()
        print('Index verified: 67 distinct inputs up to sign, 66 excluded, S3457 open.')
    elif len(sys.argv)==1:
        sys.stdout.write(result)
    else:
        raise SystemExit('usage: index_results.py [--check]')
