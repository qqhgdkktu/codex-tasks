"""Reconstruct the signed control bank from verified local or public files."""
import sys
from pathlib import Path
import json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'general'))
from data import load,obtain,canonical,Q,require,edges
from itertools import combinations
out=Path(sys.argv[1])
out.mkdir(exist_ok=True,parents=True)
obtain()
base,near=load()
q=canonical(list(map(Q,json.loads((Path(__file__).resolve().parents[1]/'general/38081.json').read_text()))))
require(len(base)==4485 and len(near)==92 and q not in base and not edges(q),'input comparison')
def lines(v):
    return ''.join(' '.join(map(str,r))+'\n'for r in sorted(v))
(out/'seeds.txt').write_text(lines(set(base)|{q}))
(out/'targets.txt').write_text(lines({canonical(t+(a,b))for _,t,a,b in near}))
(out/'training.txt').write_text(lines({x for x,ids in base.items() if any(i.startswith('S')for i in ids)}))
print('seeds',len(base)+1,'bank',len(near))
