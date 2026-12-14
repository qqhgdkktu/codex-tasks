from pathlib import Path
import re,sys,json
from fractions import Fraction as Q
logs=Path(sys.argv[1])
axioms={'propext','Classical.choice','Quot.sound'}
def check(file,name,ids):
    x=(logs/file).read_text()
    if 'error:' in x or 'sorry' in x:raise ValueError(file)
    a=re.findall("'"+name+r"\.(\w+)' depends on axioms: \[([^\]]*)\]",x)
    b=re.findall("'"+name+r"\.(\w+)' does not depend on any axioms",x)
    if {t for t,z in a}.union(b)!=ids:raise ValueError('missing theorem report')
    used={item.strip() for t,z in a for item in z.split(',')}
    if not used<=axioms:raise ValueError(used)
    print(name,len(ids),'theorems,',len(b),'axiom-free. Axioms used:',sorted(used))
rows=json.loads(Path('../genus2/jets.json').read_text())
df=Path('Disks.lean').read_text()
for w in rows:
    coords=','.join('(%s,%s)'%(q.numerator,q.denominator)for q in map(Q,w['T']))
    if f"theorem {w['id']} : check {w['p']} [{coords}] = true" not in df:raise ValueError(w['id'])
check('lean.log','Seventh',set('transfer twist denominator integralModel linearNorm quintic norm monomial inverse obstruction transverse'.split()))
check('disks.log','Disks',{w['id'] for w in rows})
check('antipodal-lean.log','Antipodal',set('data classes quintic norm monomial inverse obstruction orders'.split()))
