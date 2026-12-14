"""Compare lower bounds on identical rows, not ranks of full Jacobians.
Run: python3 compare160.py /path/to/160-supplement.zip
The supplement is read as data only.
"""
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys
from zipfile import ZipFile

def main(path):
    with ZipFile(path) as z:
        assert sha256(z.read('catalogue.csv')).hexdigest()=='042b247765b5ac8fcd700e229efe419acd5bd25630eec10cb53f4dc3c9451adc'
        cubics_quartics=json.loads(z.read('elliptic.json'))['rows']
        fifths=json.loads(z.read('quintic.json'))['rows']
    assert len(cubics_quartics)==len(fifths)==92
    elliptic={r['tag']:r['lower'] for r in cubics_quartics}
    two={r['source']:r['rank_lower'] for r in fifths}
    with Path(__file__).with_name('rank-bounds.csv').open() as f:
        own={r['id']:int(r['lower_bound']) for r in csv.DictReader(f)}
    assert len(own)==92 and own.keys()==two.keys()==elliptic.keys()
    old={k:elliptic[k]+two[k] for k in own}
    change=[own[k]-old[k] for k in own]
    print('id,rstation160,common_triple,difference')
    for k in sorted(own):
        print(k,old[k],own[k],own[k]-old[k],sep=',')
    assert (min(old.values()),max(old.values()))==(61,72)
    assert (min(own.values()),max(own.values()))==(63,87)
    assert (min(change),max(change),change.count(0),sum(change))==(0,16,1,693)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled.')
    main(sys.argv[1] if len(sys.argv)>1 else '160-supplement.zip')
