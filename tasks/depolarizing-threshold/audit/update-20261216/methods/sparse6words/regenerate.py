"""Optional proposal search. It writes ONLY to trial/. Deterministic proof uses verify.py instead."""
from pathlib import Path
import json,sys,os
from search import solve
from verify import check
if not __debug__:raise SystemExit('Enable assertions')
if len(sys.argv)!=2:raise SystemExit('python -B regenerate.py CASE')
i=int(sys.argv[1])
p=json.loads(Path('proposals.json').read_text())[str(i)]
Path('trial').mkdir(exist_ok=True)
if not solve(i,p['active'],max(900,p['steps']+200),p['eps'],True,p['relax']):
 raise SystemExit('No strict proposal in this floating-point run')
check(i,directory='trial')
