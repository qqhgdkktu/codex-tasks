"""Restrict a previously audited signed-search table to the two new conditions."""
from collections import Counter
import csv
from pathlib import Path
import sys

def main(path):
    with open('marked.csv') as f:
        scores={(r['id'],r['triple']):(int(r['regular_quartets']),int(r['regular_quintuples'])) for r in csv.DictReader(f)}
    with path.open() as f:
        rows=list(csv.DictReader(f))
    seen=Counter((r['id'],''.join(sorted(r['order']))) for r in rows)
    assert len(rows)==len(set((r['id'],r['order']) for r in rows))==2760
    assert set(scores)==set(seen) and all(n==3 for n in seen.values())
    for allowed in (1,0):
        chosen=[r for r in rows if scores[r['id'],''.join(sorted(r['order']))] in [(0,n) for n in range(allowed+1)]]
        print('at most',allowed,'marked charts',len(chosen))
        for field in ('target','clean_representations','disjoint'):
            hits=[r for r in chosen if int(r[field])]
            print(field,'charts',len(hits),'rows',len(set(r['id'] for r in hits)))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    main(Path(sys.argv[1]))
